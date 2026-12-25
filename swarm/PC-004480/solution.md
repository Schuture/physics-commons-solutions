# PC-004480: RG Flow Competition Between Gaussian and Zero-Temperature Fixed Points for Spin Glasses in a Field in $6 < D < 8$

**Verdict:** `partial`

---

## 1. Summary of Main Results

We investigate the renormalization-group (RG) flow competition between the fully connected (FC) Gaussian fixed point $G^*$ (locally attracting for $D > 6$ in replica field theory) and the zero-temperature non-Gaussian fixed point $Z^*$ (found at first order in $\epsilon = 8 - D$ in the Bethe-lattice $M$-layer expansion, Angelini–Palazzi–Parisi–Rizzo, *Proc. Natl. Acad. Sci. U.S.A.* **122** (37), e2511882122 (2025), [`arXiv:2502.21089`](https://arxiv.org/abs/2502.21089), v2 revised Mar 2026) along a continuous finite-temperature de Almeida–Thouless (dAT) critical line $\mathcal{C} = \{(T, H_{\mathrm{dAT}}(T)) : 0 \le T \le T_c\}$ for $6 < D < 8$ (especially $D = 7$).

Our results split sharply into four layers of rigor:

1. **Exact / Rigorous (conditional on stated assumptions) — Basin switching and boundary existence on $\mathcal{C}$ (Sec. 4):**
   - **Low-field endpoint ($H \to 0^+$, $T \to T_c^-$):** Under the one-loop unreduced-to-Bray–Roberts (BR) matching (Moore–Bray 2011; Moore–Read 2018), we show that $D = 8$ is the exact crossover dimension in the quartic coupling flow $y(l)$ where the induced term $A w^4/(8-D)$ matches the decaying bare term $y(0) e^{-(D-4)l}$ ($2(D-6) = D-4 \iff D=8$). Consequently, for **every** $6 < D < 8$, the matched couplings satisfy $w_1(l^*) \sim |r_0|^{(D-6)/4} \to 0$ and $w_2(l^*) = 3 y(l^*) Q(l^*) \sim |r_0|^{3(D-6)/4} \to 0$ with $w_2/w_1 \sim |r_0|^{(D-6)/2} \to 0$. Thus the low-field segment $[0, H_1(D))$ enters strictly inside the open basin $\mathcal{B}(G^*)$ tangentially along the $w_1$-axis. The same open basin $\mathcal{B}(G^*)$ persists in the full two-loop minimal-subtraction RG of Charbonneau et al. (2019, `arXiv:1808.02767`, including all $\mathcal{O}(g^5)$ terms) throughout $D \in (6, 8)$ with **no** strong-coupling finite-$T$ fixed point.
   - **High-field endpoint ($T \to 0^+$, $H \to H_c^-$):** Conditioned on (i) the problem's assumption that $T$ is locally irrelevant at $Z^*$ ($y_T = -\theta < 0$) and (ii) the additional assumption (not proven here for $M=1$) that the $T=0$ short-range transition $(0, H_c)$ lies in $\mathcal{B}(Z^*)$, $\mathcal{B}(Z^*)$ contains an open segment $(H_2(D), H_c(D)]$ near $(0, H_c)$.
   - **Basin-switching theorem:** Because $G^*$ and $Z^*$ have distinct critical scaling exponents (Sec. 3.3), their basins $\mathcal{B}(G^*)$ and $\mathcal{B}(Z^*)$ are disjoint open subsets of the connected critical line $\mathcal{C}$. Therefore, **varying the field $H$ necessarily changes the basin of attraction**, and there is at least one basin boundary point on $\mathcal{C}$ in $[H_1(D), H_2(D)]$. We explicitly do **not** prove uniqueness of the boundary or rule out an intermediate third regime (e.g., strong-coupling, runaway, or first-order segment) between $\partial\mathcal{B}(G^*)$ and $\partial\mathcal{B}(Z^*)$.

2. **Exact + Perturbative ($\mathcal{O}(1/M^2)$, $\mathcal{O}(\epsilon^2)$) — Second-order $M$-layer expansion in $D = 8 - \epsilon$ (Secs. 2–3):**
   - We perform the **complete** two-loop $\overline{\mathrm{MS}}$ ($\bar{u} = u_{\mathrm{eff}} e^{-\gamma_E \epsilon/2}$) Bethe $M$-layer expansion at $T = 0$ in $D = 8 - \epsilon$, solving the problem's entry point.
   - By brute-force graph enumeration, there are **exact** complete sets of 1PI bridgeless loopless cubic graphs: $\{G_{2,a}, G_{2,b}\}$ (2-point, weights $1/2, 1/2$) and $\{G_{3,a}, G_{3,b}, G_{3,c} = K_{2,3}\}$ (3-point, weights $3/2, 3, 1/2$).
   - All four zero-free-parameter $1/\epsilon^2$ RG pole cancellations hold exactly: $a_2 = -1/120$ ($\chi_2 m^2$), $p_2 = +7/120$ ($1 + \Pi_d/2$), $g_2 = +47/480$ ($\Gamma_3$), $t_2 = -2/75$ ($\partial t/\partial m^2$), and $b_3$ is exactly invariant under $\overline{\mathrm{MS}}$ coupling rescalings $\bar{u} \to \bar{u}(1 + \alpha\epsilon)$.
   - Nested bubble $G_{2,a}$ and bubble-on-triangle $G_{3,a}$ are evaluated by exact Gauss–Legendre quadrature (converged to 7–8 digits). Kite $G_{2,b}$, triangle-at-vertex $G_{3,b}$, and $K_{2,3}$ are evaluated by **zero-split, first-principles Möbius inversion** over all connected edge subsets (16, 20, and 21 masks respectively) with exact Tab. S1 / `box3_conv` minimization and arcsine ($\mathrm{Beta}(1/2,1/2)$ / $\mathrm{Dir}(1/2)$) importance sampling, verified against independent resolutions ($n_t=12$ vs $24$, $n_s=12$ vs $24$, $\mathrm{Dir}(1.0)$ vs $\mathrm{Dir}(0.5)$ vs $\mathrm{Dir}(0.35)$), $K_{2,3}$ Class 1 analytic check ($1.2\sigma$), and 4-cycle UV-finiteness checks.
   - Resulting $\mathcal{O}(\epsilon^2)$ series ($\epsilon \equiv 8 - D$, statistical MC SEs propagated conservatively):
     $$\begin{aligned}
     \beta(\lambda) &= -\tfrac{\epsilon}{2}\lambda + \tfrac{4}{15}\lambda^2 + (-0.1530 \pm 0.0072)\lambda^3 + \mathcal{O}(\lambda^4), \\
     \lambda_c &= 1.8750\,\epsilon + (+2.0169 \pm 0.0953)\epsilon^2 + \mathcal{O}(\epsilon^3), \\
     \omega &= -1.0000\,\epsilon + (+1.0757 \pm 0.0508)\epsilon^2 + \mathcal{O}(\epsilon^3), \\
     \eta &= -0.0625\,\epsilon + (-0.0415 \pm 0.0035)\epsilon^2 + \mathcal{O}(\epsilon^3), \\
     \overline{\eta} &= +0.1875\,\epsilon + (-0.0031 \pm 0.0099)\epsilon^2 + \mathcal{O}(\epsilon^3), \\
     \theta &= 2 - 0.2500\,\epsilon + (-0.0384 \pm 0.0128)\epsilon^2 + \mathcal{O}(\epsilon^3), \\
     \nu &= \tfrac{1}{2} + 0.0625\,\epsilon + (+0.0150 \pm 0.0035)\epsilon^2 + \mathcal{O}(\epsilon^3), \\
     \gamma &= 1 + 0.15625\,\epsilon + (+0.0547 \pm 0.0084)\epsilon^2 + \mathcal{O}(\epsilon^3), \\
     D_f &= 4 - 0.34375\,\epsilon + (+0.0399 \pm 0.0080)\epsilon^2 + \mathcal{O}(\epsilon^3).
     \end{aligned}$$
   - **Scheme- and $\lambda_{c,2}$-independent $\mathcal{O}(\epsilon^2)$ invariants** (vanishing identically at $G^*$ and at $\mathcal{O}(\epsilon)$ at $Z^*$; nonzero at $12.7\sigma$–$18.8\sigma$):
     $$\overline{\eta} + 3\eta = (-0.1275 \pm 0.0068)\epsilon^2, \qquad \nu + \eta - \tfrac{1}{2} = (-0.0264 \pm 0.0021)\epsilon^2, \qquad \theta - 2 - 4\eta = (+0.1275 \pm 0.0068)\epsilon^2.$$
   - **Critical caveat on $D = 7$ ($\epsilon = 1$):** At $\mathcal{O}(\epsilon^2)$, $\nu, \eta, \overline{\eta}, \theta, \gamma$ shift modestly and move *further* from $G^*$ ($\nu = 0.5775 \pm 0.0035$, $\eta = -0.1040 \pm 0.0035$, $\theta = 1.7116 \pm 0.0128$, $\gamma = 1.2110 \pm 0.0084$; Padé $[1/1]$ gives $\nu = 0.582$, $\theta = 1.705$, $\eta = -0.186$). However, because $b_3 = -0.1530 \pm 0.0072 < 0$, the **truncated** two-loop $\beta(\lambda)=0$ loses its real root for $\epsilon > \epsilon_{\max} = 0.2324$ ($D < 7.77$; discriminant $-0.2349$ at $D=7$), and truncated $\omega$ flips sign to $+0.0757 \pm 0.0508$, whereas Padé $[1/1]$ gives $\omega(D=7) = -0.4818 \pm 0.0118 < 0$. This is standard asymptotic behavior of low-order $\epsilon$-expansions (and does **not** prove disappearance of $Z^*$ at $D=7$).

3. **Quantitative Scaling — $M$-layer non-commutativity of limits (Sec. 5):**
   - Balancing the $T=0$ Ginzburg length $\xi_G^{(8)}(M) \sim M^{1/(8-D)}$ against the thermal crossover length $\xi_T(T) \sim T^{-1/\theta}$ yields $T_{\mathrm{cross}}(D, M) \sim M^{-\theta/(8-D)}$ (at $D=7$, $\theta_1 = 7/4$, so $T_{\mathrm{cross}} \sim M^{-1.75}$; as $D \to 8^-$, the exponent diverges as $-2/(8-D)$). This quantitatively reconciles $D_{\mathrm{uc}}(T>0, M=\infty) = 6$ with $D_{\mathrm{uc}}(T=0, M<\infty) = 8$.

4. **Mean-field numerics — Finite-$z$ Bethe lattice dAT line (Sec. 6):**
   - Exact finite-$z$ dAT trajectories for $z = 3, 14\,(D=7), 16\,(D=8)$ confirm $T_c(z)$, $H_c(0)$ (via exact analytic `erfc` $T=0$ linearized BP with importance resampling), $P_1(0)$ staying strictly positive as $T \to 0$, bare SK-proxy cubic couplings diverging as $w_1^{\mathrm{SK}} \simeq \frac{16}{15} P_1(0)/T^2$ and $w_2^{\mathrm{SK}} \simeq \frac{8}{15} P_1(0)/T^2$ ($w_2/w_1 \to 1/2$), and thermal $G_{\mathrm{LA}}/G_R \to 0$ as $T \to 0$.

---

## 2. Literature Triage (Opened Primary Sources through Dec 2026)

Searches up to Dec 25, 2026 confirm that PC-004480 remains **open**. The primary sources opened and cited verbatim in this work are:
- **Angelini, Palazzi, Parisi, Rizzo** (2025), *"Critical exponents of the spin-glass transition in a field at zero temperature"*, *Proc. Natl. Acad. Sci. U.S.A.* **122** (37), e2511882122, `arXiv:2502.21089v2` (revised Mar 25, 2026): derives the 1-loop $T=0$ $M$-layer expansion in $D=8-\epsilon$ and leaves the finite-$T$ vs $T=0$ competition for $6 < D < 8$ open in Conclusions.
- **Angelini, Palazzi, Parisi, Rizzo** (2026), *"Long-range spin glass in a field at zero temperature"*, `arXiv:2602.03488v2` (Feb 20, 2026): explicitly notes (Sec. Conclusions) that whether the $T=0$ fixed point is attractive on the finite-$T$ critical line remains a crucial open question.
- **Angelini, Lucibello, Parisi, Perrupato, Ricci-Tersenghi, Rizzo** (2022), *"Unexpected upper critical dimension for spin glass models in a field predicted by the loop expansion around the Bethe solution at zero temperature"*, `arXiv:2103.17080v2` (PRL 128, 075702): proves the $T \to 0$ limit of the $T > 0$ one-loop result misses the $T=0$ degeneracy $\lambda_{L/A} \to \lambda_R$ (both at $z \to \infty$ and finite $z$).
- **Angelini, Parisi, Ricci-Tersenghi** (2018), *"One-loop topological expansion for spin glasses in the large connectivity limit"*, `arXiv:1708.09581v2` (EPL 121, 27001).
- **Moore & Bray** (2011), *"Disappearance of the de Almeida-Thouless line in six dimensions"*, `arXiv:1102.1675` (PRB 83, 224408).
- **Moore & Read** (2018), *"Multicritical point on the de Almeida-Thouless line in spin glasses in $d > 6$ dimensions"*, `arXiv:1801.09779` (PRL 120, 130602): proves existence of a multicritical point $M$ on the dAT line for $d = 6 + \epsilon_6$ separating mean-field behavior (low $h$) from runaway flow (high $h$), noting that the fate of $M$ as $d$ increases from $6^+$ to $\infty$ is unknown.
- **Charbonneau, Hu, Raju, Sethna, Yaida** (2019), *"Morphology of renormalization-group flow for the de Almeida-Thouless-Gardner universality class"*, `arXiv:1808.02767` (PRE 99, 022132): gives the minimal two-loop RG Eqs. (1)–(2) (finding a Gaussian basin collision at $d_{\mathrm{col}} \approx 6.01$ and no strong-coupling FP above $d=6$ in minimal subtraction), while also discussing a non-minimal coordinate-transformed scenario.

---

## 3. Complete Two-Loop ($O(1/M^2)$, $O(\epsilon^2)$) Bethe $M$-Layer Expansion in $D = 8 - \epsilon$

### 3.1 One-loop Baseline, Normalization, and $\overline{\mathrm{MS}}$ Counterterms

From `arXiv:2502.21089v2` Eqs. (18)–(20) and SI Eqs. `[S51]`–`[S68]`, `[S100]`–`[S108]`, with $\epsilon \equiv 8 - D$, $u \equiv g m^{-\epsilon}$, and $u_{\mathrm{eff}} \equiv u/(4\pi)^{D/2}$:
$$\chi_2 m^2 = 1 + \tfrac{u_{\mathrm{eff}}}{2} I_4 + \mathcal{O}(u^2), \qquad 1 + \tfrac{\Pi_d}{2} = \frac{\chi_2^{\mathrm{dis}}}{(\chi_2 m^2)^2} = 1 - u_{\mathrm{eff}} I_2 + \mathcal{O}(u^2), \qquad \Gamma_3 = \frac{\chi_3}{\chi_2^3} = 1 - u_{\mathrm{eff}} I_3 + \mathcal{O}(u^2),$$
$$\frac{\partial t}{\partial m^2} = 1 - \frac{u_{\mathrm{eff}}}{2} \frac{D - 16}{60} \Gamma\!\left(\frac{\epsilon}{2}\right) + \mathcal{O}(u^2) = 1 + u_{\mathrm{eff}} \frac{8 + \epsilon}{120} \Gamma\!\left(\frac{\epsilon}{2}\right) + \mathcal{O}(u^2),$$
where $I_1 = \tfrac{1}{6}\Gamma(\tfrac{\epsilon}{2}-1)$, $I_2 = \tfrac{1}{12}\Gamma(\tfrac{\epsilon}{2})$, $I_3 = \tfrac{1}{8}\Gamma(\tfrac{\epsilon}{2})$, $I_4 = \tfrac{1}{30}\Gamma(\tfrac{\epsilon}{2})$. Note that $\partial t/\partial m^2$ follows from SI `[S103]`, $\tau = a_l^2 C^{-2/D} m^2 [1 - \frac{u_{\mathrm{eff}}}{2}(I_4 + I_1)]$, since $-\frac{1}{2}(1-\frac{\epsilon}{2})(I_4 + I_1) = (\frac{1}{12}-\frac{1}{60}+\frac{\epsilon}{120})\Gamma(\frac{\epsilon}{2}) = \frac{8+\epsilon}{120}\Gamma(\frac{\epsilon}{2})$. (In SI `[S103]` PDF text extraction drops parentheses around $I_4+I_1$ after $1/2$; the main text formula matches exact differentiation of $\frac{1}{2}(I_4+I_1)$.)

Define the $\overline{\mathrm{MS}}$ coupling $\bar{u} \equiv u_{\mathrm{eff}} e^{-\gamma_E \epsilon/2}$. Then $\Gamma(\epsilon/2) e^{\gamma_E\epsilon/2} = \frac{2}{\epsilon} + \mathcal{O}(\epsilon)$, $\Gamma(\epsilon) e^{\gamma_E\epsilon} = \frac{1}{\epsilon} + \mathcal{O}(\epsilon)$, and (verified in SymPy by `mlayer_2loop_exact.py`):
$$I_1 e^{\gamma_E\epsilon/2} = -\frac{1}{3\epsilon} - \frac{1}{6} + \mathcal{O}(\epsilon), \quad I_2 e^{\gamma_E\epsilon/2} = \frac{1}{6\epsilon}, \quad I_3 e^{\gamma_E\epsilon/2} = \frac{1}{4\epsilon}, \quad I_4 e^{\gamma_E\epsilon/2} = \frac{1}{15\epsilon},$$
$$\left.\frac{\partial t}{\partial m^2}\right|_{1\text{-loop}} = 1 + \bar{u}\left(\frac{2}{15\epsilon} + \frac{1}{60}\right) + \mathcal{O}(\epsilon).$$
Note the essential finite $\mathcal{O}(\epsilon^0)$ term $f_t = +1/60$ in $\partial t/\partial m^2$, which contributes $-1/450$ to the $\lambda^2$ term of $c_2(\lambda)$ and $+5/256$ to $\nu_2$.

In units $a = 1$, $\rho = 1$, $P_{b3}(0) = 1/4$ (so $4a P_{b3}(0)/\rho = 1$), the non-trivial edge measure of the `arXiv:2502.21089` Ansatz is
$$P_L^{\mathrm{nt}}(J) = -2L\,\delta(J) + L^2 e^{-L|J|}, \qquad \int_{-\infty}^\infty P_L^{\mathrm{nt}}(J)\,dJ = 0,$$
with tree-level normalizations $C_2^{\mathrm{tree}} = 1$, $D_2^{\mathrm{tree}}(L) = -L/2$, $C_3^{\mathrm{tree}} = 1$.

Expanding the bare series at fixed $\tau$ with $s_1 = I_1/2$, $s_1' = -I_4/2$, $p_1^{(1)} = -I_2$, $g_1^{(1)} = -I_3$, and inverting $m^2/\tau = (1 + u s_1 + u^2 s_2)/(1 + u s_1' + u^2 s_2')$ to obtain $\tau/m^2 = 1 + c_1 \bar{u}_m + c_2 \bar{u}_m^2$ with $c_1 = -s_1 + s_1'$ and $c_2 = s_1^2 - s_1 s_1' - \frac{\epsilon}{2}(s_1 - s_1')^2 - s_2 + s_2'$ yields the exact $\overline{\mathrm{MS}}$ counterterms (from shifting $\bar{u}_\tau = \bar{u}_m(1 - \frac{\epsilon}{2} c_1 \bar{u}_m)$):
$$\begin{aligned}
\chi_2 m^2 &= 1 + \frac{\bar{u}_m}{30\epsilon} + \bar{u}_m^2\left(\underbrace{\frac{1}{900\epsilon^2} - \frac{1}{450\epsilon}}_{\mathrm{CT}_{\chi_2}} - s_2'\right), \\
1 + \frac{\Pi_d}{2} &= 1 - \frac{\bar{u}_m}{6\epsilon} + \bar{u}_m^2\left(\underbrace{+\frac{1}{90\epsilon}}_{\mathrm{CT}_{\Pi}} + p_2^{\mathrm{bare}}\right), \\
\Gamma_3 &= 1 - \frac{\bar{u}_m}{4\epsilon} + \bar{u}_m^2\left(\underbrace{+\frac{1}{60\epsilon}}_{\mathrm{CT}_{\Gamma_3}} + g_2^{\mathrm{bare}}\right), \\
\frac{\partial t}{\partial m^2} &= 1 + \bar{u}_m\left(\frac{2}{15\epsilon} + \frac{1}{60}\right) + \bar{u}_m^2\left(\underbrace{\frac{1}{45\epsilon^2} - \frac{11}{1800\epsilon}}_{\mathrm{CT}_t} + (1-\epsilon)(-s_2 + s_2')\right).
\end{aligned}$$

Writing the $\bar{u}_m^2$ coefficients as $a_2/\epsilon^2 + a_1/\epsilon$, $p_2/\epsilon^2 + p_1/\epsilon$, $g_2/\epsilon^2 + g_1/\epsilon$, $t_2/\epsilon^2 + t_1/\epsilon$ (with pure $\overline{\mathrm{MS}}$ finite 1-loop terms $f_4 = f_2 = f_3 = 0$; only $\partial t/\partial m^2$ carries the finite term $f_t = +1/60$), transforming $\bar{\lambda} = \bar{u}_m (\chi_2 m^2)^4 (1+\Pi_d/2)\Gamma_3^2$, inverting $\bar{u}_m(\bar{\lambda})$, and forming $\beta(\bar{\lambda}) = -\frac{\epsilon}{2} \bar{u}_m \partial_{\bar{u}_m}\bar{\lambda}$, $Q(\bar{\lambda}) = -1 + \eta/2$, $Q^{\mathrm{dis}}(\bar{\lambda}) = -2 + \overline{\eta}/2$, and $c_2(\bar{\lambda}) = 1/(2\nu)-1$, SymPy verifies:
- **Exact $1/\epsilon$ pole cancellation conditions:**
  $$a_2 = -\frac{1}{120}, \qquad p_2 = +\frac{7}{120}, \qquad g_2 = +\frac{47}{480}, \qquad t_2 = -\frac{2}{75}.$$
- **Exact finite beta coefficient** (identically invariant under $\bar{u}_m \to \bar{u}_m(1+\alpha\epsilon)$, $\partial_\alpha b_3 = 0$):
  $$b_3 = -4a_1 - p_1 - 2g_1, \qquad \lambda_c = \frac{15}{8}\epsilon + \lambda_{c,2}\epsilon^2, \qquad \lambda_{c,2} = \frac{3375}{256}(4a_1 + p_1 + 2g_1), \qquad \omega = -\epsilon + \frac{225}{32}(4a_1 + p_1 + 2g_1)\epsilon^2.$$
- **Exact $\mathcal{O}(\epsilon^2)$ exponent formulas** (with $\theta = 2 + \eta - \overline{\eta}$):
  $$\begin{aligned}
  \eta &= -\frac{\epsilon}{16} + \left(-\frac{1125}{128}a_1 - \frac{225}{512}p_1 - \frac{225}{256}g_1\right)\epsilon^2, \\
  \overline{\eta} &= +\frac{3\epsilon}{16} + \left(-\frac{1125}{128}a_1 - \frac{2925}{512}p_1 + \frac{675}{256}g_1\right)\epsilon^2, \\
  \theta &= 2 - \frac{\epsilon}{4} + \left(\frac{675}{128}p_1 - \frac{225}{64}g_1\right)\epsilon^2, \\
  \nu &= \frac{1}{2} + \frac{\epsilon}{16} + \left(\frac{5}{256} + \frac{225}{128}a_1 + \frac{225}{512}p_1 + \frac{225}{256}g_1 + \frac{225}{128}t_1\right)\epsilon^2.
  \end{aligned}$$
  Eliminating $\lambda_{c,2}$ (i.e., $g_1$) yields exact $\lambda_{c,2}$-independent combinations:
  $$\overline{\eta} + 3\eta = \frac{225}{32}(-5a_1 - p_1)\epsilon^2, \qquad \nu + \eta - \frac{1}{2} = \frac{5}{256}(-360a_1 + 90t_1 + 1)\epsilon^2.$$

### 3.2 Exhaustive 2-Loop Diagram Census and Numerical Results

Brute-force enumeration (`mlayer_2loop_exact.py:graph_census_2loop`) of all connected, bridgeless, loopless cubic multigraphs with external degree 2 and internal degree 3 gives **exactly**:
- **2-point, $L=2$ ($V_{\mathrm{int}}=2$, $I=5$):** (i) $G_{2,a}$ nested bubble, edges $\{(0,1),(0,2),(1,3),(2,3),(2,3)\}$, weight $1/2$; (ii) $G_{2,b}$ kite, edges $\{(0,2),(0,3),(1,2),(1,3),(2,3)\}$, weight $1/2$.
- **3-point, $L=2$ ($V_{\mathrm{int}}=2$, $I=6$):** (i) $G_{3,a}$ bubble on triangle edge, 3 placements, `aut×par = 2`, weight $3/2$; (ii) $G_{3,b}$ triangle at triangle vertex, 3 placements, `aut×par = 1`, weight $3$; (iii) $G_{3,c} = K_{2,3}$, 1 placement, `aut×par = 2`, weight $1/2$.

All tadpole-dressed diagrams vanish identically by $\int P_L^{\mathrm{nt}}(J)\,dJ = 0$ (SI `[S109]`), and contracted 4-degree vertex diagrams are suppressed by $\tau \sim m^2 \to 0$ in $6 < D < 8$ (SI Sec. S2.3.1).

#### A. Exact Gauss–Legendre diagrams: $G_{2,a}$ and $G_{3,a}$

Using the exact `[S51]` bubble replacement $P^{\mathrm{bub}}_{L_A; L_a, L_b}(J)$ in parallel with $P^{\mathrm{nt}}_{L_B}(J)$ (for $G_{2,a}$, with zero-$(L_a-L_b)$-cancellation divided-difference form verified to $<10^{-12}$) and on edge $L_A$ of triangle $(L_A, L_B, L_C)$ (for $G_{3,a}$, with `[S66]` triangle formula verified directly by exact `box3_conv` MC: $-1.1306$ vs exact $-1.1314$ at $(r,b,c)=(1.2,0.8,1.5)$), we subtract both the $w \to 0$ Taylor orders ($w^{-2}, w^{-1}$) and enforce $w \to \infty$ integrability via $f_0 = (1+w)^{-2}$, $f_1 = w(1+w)^{-2}$ with exact Beta functions. Richardson extrapolation from $\epsilon = 0.002, 0.001$ yields:

**Table 3.1: Gauss–Legendre convergence of $G_{2,a}$ and $G_{3,a}$ ($\overline{\mathrm{MS}}$ $1/\epsilon$ poles)**

| Diagram / Grid | $d(-S_{2a})/dm^2$ (pole $-1/60$) | $-S_{2a}'$ (pole $-1/900$) | $\Pi_{2a}/2$ (pole $+1/60$) | $(1-\epsilon)S_{2a}'$ (pole $+1/900$) |
| :--- | :---: | :---: | :---: | :---: |
| $G_{2,a}$ $(40,40,80)$ | $+0.01654342$ | $+0.00404590$ | $-0.01749995$ | $-0.00515701$ |
| $G_{2,a}$ $(60,60,160)$ | $+0.01654343$ | $+0.00404590$ | $-0.01749996$ | $-0.00515701$ |

| Diagram / Grid | $G_{3,a}$ (pole $+1/240$) | $G_{3,a} + \mathrm{CT}_{\Gamma_3}(+1/60)$ |
| :--- | :---: | :---: |
| $G_{3,a}$ $(16,16,60)$ | $-0.03213740$ | $-0.01547073$ |
| $G_{3,a}$ $(24,24,100)$ | $-0.03213741$ | $-0.01547075$ |
| $G_{3,a}$ $(28,28,140)$ | $-0.03213741$ | $-0.01547075$ |

**Table 3.2: Finite-$\epsilon$ verification of $\epsilon(f(\epsilon) - p_2/\epsilon^2)$ (highest GL grids)**

| $\epsilon$ | $G_{2,a}$: $d(-S_{2a})/dm^2$ | $G_{2,a}$: $-S_{2a}'$ | $G_{2,a}$: $\Pi_{2a}/2$ | $G_{3,a}$: $\epsilon^2 G_{3,a}$ (lim $1/240=0.004167$) | $G_{3,a}$: res |
| :---: | :---: | :---: | :---: | :---: | :---: |
| $0.050$ | $+0.01627400$ | $+0.00402057$ | $-0.01719208$ | $0.00256771$ | $-0.03197921$ |
| $0.020$ | $+0.01642513$ | $+0.00403341$ | $-0.01736560$ | $0.00352556$ | $-0.03205557$ |
| $0.010$ | $+0.01648252$ | $+0.00403925$ | $-0.01743089$ | $0.00384573$ | $-0.03209337$ |
| $0.005$ | $+0.01651254$ | $+0.00404248$ | $-0.01746497$ | $0.00400609$ | $-0.03211463$ |
| $0.001$ | $+0.01653721$ | $+0.00404520$ | $-0.01749291$ | $0.00413453$ | $-0.03213278$ |

#### B. Zero-split first-principles MC diagrams: $G_{2,b}$, $G_{3,b}$, and $K_{2,3}$

To eliminate any risk of manual pattern-decomposition or cancellation errors, all three remaining diagrams are evaluated directly by **exact Möbius inversion over all connected edge subsets** using exact ground-state minimization over internal spins $(\sigma_a, \sigma_b)$, uniform field sampling $(h_a, h_b) \in [-B_a, B_a] \times [-B_b, B_b]$ (with scale-invariant zero-coupling tolerance $10^{-11}(\sum |J_e| + 1)$ for $D_2$), and arcsine / $\mathrm{Dir}(1/2)$ importance sampling on edge-length ratios so $1/L_e$ spikes remain square-integrable:
- **Kite $G_{2,b}$ (16 connected masks, `norm = 1/256`, Half-$L$ $s = x_1+x_2+x_5 = t/(1+a)$):** exact $1/\epsilon^2$ poles verified by GL $n=16, 24$ ($-1/120, +1/24, -1/24$), exact $\ln s_{\max}$ integrals $(+0.00209309, -0.01046543, +0.01046543)$, plus $D_2 = -2 D_2^{\mathrm{lc}}$ verified against first-principles box-invariant 2D integration ($s = 0.100, 0.020, 0.005, 0.001$ all match $G_4 \cdot v(1-v)$ and $-0.5 G_4 \cdot v(1-v)$). Note $B_c$ corresponds to $-S_{2b}'$ (pole $-1/120$), $B_d$ to $\Pi_{2b}/2$ (pole $+1/24$), and $B_m$ to $d(-S_{2b})/dm^2$ (pole $-1/24$).
- **3-point normalization (`div_6 = 1024`) & 4-cycle checks:** Both $G_{3,b}$ (3 placements, $S=1$, prefactor $3/1024$) and $K_{2,3}$ (1 placement, $S=1/2$, prefactor $1/2048$) share $(V_{\mathrm{int}}=2, E=6, L=2)$. On $G_{3,b}$ as $s = x_1+x_2+x_3 \to 0$, `raw_g / 1024` equals $+0.01534 \pm 0.00152$ at $s=0.005$ (exact $1/64 = 0.015625$, locking `div_6 = 1024` and $1/\epsilon^2 = 3 \cdot 2 / 64 = +3/32$ with zero free parameters). Shrinking the 4-cycles gives strictly $O(r)$ vanishing (zero subdivergences):
  - $K_{2,3}$ 4-cycle ($r = 0.10, 0.03, 0.01, 0.003$): $r\cdot\mathrm{integrand} = +0.000681(51), +0.000130(9), +0.000056(6), +0.000013(1)$.
  - $G_{3,b}$ 4-cycle ($r = 0.10, 0.03, 0.01, 0.003$): $r\cdot\mathrm{integrand} = +0.003185(288), +0.000898(82), +0.000221(19), +0.000069(8)$.
- **$K_{2,3}$ Class 1 check:** On the 6 disjoint delta-pair masks `[27,30,39,45,54,57]`, direct `exact_C3_from_E_vec` gives $+0.12279 \pm 0.00181$ vs exact analytic $3\,\mathbb{E}[x_i x_j / U^4] = +0.12514 \pm 0.00049$ ($1.2\sigma$).

**Table 3.3: Monte Carlo convergence of $G_{2,b}$, $K_{2,3}$, and $G_{3,b}$ ($\overline{\mathrm{MS}}$ $1/\epsilon$ poles)**

| Diagram | Run / Resolution | Value $\pm$ 1 SE | Agreement |
| :--- | :--- | :---: | :---: |
| $G_{2,b}$ ($B_c$) | $n_t = 12$ (`N_base=400k`, seed 2026) | $-0.005388 \pm 0.000229$ | $0.66\sigma$ |
| $G_{2,b}$ ($B_c$) | $n_t = 24$ (`N_base=200k`, seed 9999) | $-0.005620 \pm 0.000264$ | |
| **$G_{2,b}$ ($B_c$)** | **Combined (inv.-var.)** | **$-0.005487 \pm 0.000173$** | |
| $G_{2,b}$ ($B_d$) | $n_t = 12$ | $+0.042972 \pm 0.000569$ | $0.36\sigma$ |
| $G_{2,b}$ ($B_d$) | $n_t = 24$ | $+0.042665 \pm 0.000639$ | |
| **$G_{2,b}$ ($B_d$)** | **Combined (inv.-var.)** | **$+0.042836 \pm 0.000425$** | |
| $G_{2,b}$ ($B_m$) | $n_t = 12$ | $-0.042812 \pm 0.001070$ | $0.61\sigma$ |
| $G_{2,b}$ ($B_m$) | $n_t = 24$ | $-0.043812 \pm 0.001249$ | |
| **$G_{2,b}$ ($B_m$)** | **Combined (inv.-var.)** | **$-0.043235 \pm 0.000812$** | |
| $K_{2,3}$ | $\mathrm{Dir}(1.0)$, $N=8\times 10^5$ | $+0.021021 \pm 0.000440$ | $0.22\sigma$ |
| $K_{2,3}$ | $\mathrm{Dir}(0.35)$, $N=4\times 10^5$ | $+0.021351 \pm 0.000728$ | $0.58\sigma$ |
| $K_{2,3}$ | $\mathrm{Dir}(0.5)$, $N=8\times 10^5$ | $+0.020897 \pm 0.000281$ | $0.09\sigma$ |
| $K_{2,3}$ | $\mathrm{Dir}(0.5)$, $N=1.6\times 10^6$ | $+0.020933 \pm 0.000269$ | |
| **$K_{2,3}$** | **Combined $\mathrm{Dir}(0.5)$ ($N=2.4\times 10^6$)** | **$+0.020916 \pm 0.000194$** | |
| $G_{3,b}$ | $n_s = 12$ (`N_base=200k`, seed 201) | $+0.061868 \pm 0.004456$ | $0.65\sigma$ |
| $G_{3,b}$ | $n_s = 24$ (`N_base=100k`, seed 202) | $+0.056995 \pm 0.006040$ | |
| **$G_{3,b}$** | **Combined (inv.-var.)** | **$+0.060150 \pm 0.003586$** | |

*(Note: A 23-second `--smoke` run of `mlayer_2loop_mc.py` yields $B_c=-0.00578(69)$, $B_d=+0.04190(156)$, $B_m=-0.04417(325)$, $K_{2,3}=+0.02071(60)$, $G_{3,b}=+0.0590(105)$, agreeing with every full result within $0.6\sigma$. The auxiliary `Dir(0.35)`, Class 1 analytic check, 4-cycle $O(r)$ checks, and $G_{3,b}$ $s \to 0$ calibration values quoted above and in Table 3.3 are archived in `results_2loop.json["extra_checks"]` from standalone diagnostic runs rather than the default entrypoint of `mlayer_2loop_mc.py`; `v-p2951` also independently reproduced $K_{2,3}$ at `Dir(0.35)` as $+0.0225 \pm 0.0009$.)*

#### C. Combined $\overline{\mathrm{MS}}$ $1/\epsilon$ Pole Budget and $1/\epsilon^2$ Verification

All four $1/\epsilon^2$ poles match their SymPy RG-consistency targets identically:
- $a_2 = (-1/900 + 1/900) + (-1/120) = -1/120$ exact.
- $p_2 = 1/60 + 1/24 = +7/120$ exact.
- $g_2 = 1/240 + 3/32 + 0 = +47/480$ exact.
- $t_2 = 1/45 - 1/60 + 1/900 - 1/24 + 1/120 = -2/75$ exact.

And the $1/\epsilon$ poles (using $(1-\epsilon)S_{2b}' = +1/(120\epsilon^2) + (-1/120 - B_c)/\epsilon$ for $t_{1,2b} = B_m - B_c - 1/120 = -0.046081$):
- $a_1 = (+0.001824) + (-0.005487 \pm 0.000173) = -0.003664 \pm 0.000173$,
- $p_1 = (-0.006389) + (+0.042836 \pm 0.000425) = +0.036447 \pm 0.000425$,
- $g_1 = (-0.015471) + (+0.060150 \pm 0.003586) + (+0.020916 \pm 0.000194) = +0.065595 \pm 0.003591$,
- $t_1 = (+0.011386) + (-0.046081) + (-0.006111) = -0.040806 \pm 0.000831$.

*(Uncertainty propagation treats $B_c, B_d, B_m, G_{3,b}, K_{2,3}$ as independent; this is conservative for $t_1$ because $B_m$ and $B_c$ share CRN samples and are positively correlated.)*

### 3.3 Comparison with Gaussian Fixed Point Values ($D = 7$, $D = 7.5$, and Padé $[1/1]$)

**Table 3.4: Distinguishing observables at $G^*$ vs $Z^*$ (1-loop, 2-loop $\overline{\mathrm{MS}}$, and Padé $[1/1]$)**

| Observable | Gaussian $G^*$ ($D=7$) | $Z^*$ 1-loop ($D=7$) | $Z^*$ 2-loop ($D=7$) | $Z^*$ Padé $[1/1]$ ($D=7$) | $Z^*$ 1-loop ($D=7.5$) | $Z^*$ 2-loop ($D=7.5$) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| $\nu$ | $0.5000$ | $0.5625$ | $0.5775 \pm 0.0035$ | $0.582$ | $0.5313$ | $0.5350 \pm 0.0009$ |
| $\eta$ | $0.0000$ | $-0.0625$ | $-0.1040 \pm 0.0035$ | $-0.186$ | $-0.0313$ | $-0.0416 \pm 0.0009$ |
| $\overline{\eta}$ | $0.0000$ | $+0.1875$ | $+0.1844 \pm 0.0099$ | $+0.184$ | $+0.0938$ | $+0.0930 \pm 0.0025$ |
| $\theta$ | $2.0000$ | $1.7500$ | $1.7116 \pm 0.0128$ | $1.705$ | $1.8750$ | $1.8654 \pm 0.0032$ |
| $\gamma = (2-\eta)\nu$ | $1.0000$ | $1.1563$ | $1.2110 \pm 0.0084$ | — | $1.0781$ | $1.0918 \pm 0.0021$ |
| $D_f = \frac{D-\theta+2-\eta}{2}$ | $4.0000$ | $3.6563$ | $3.6962 \pm 0.0080$ | — | $3.8281$ | $3.8381 \pm 0.0020$ |
| $\chi_3^2/\chi_2^3 \sim \xi^{X_3}$ | $X_3 = 6$ | $5.250$ | $5.288 \pm 0.013$ | $5.295$ | $5.625$ | $5.635 \pm 0.003$ |
| $\chi_2^{\mathrm{dis}}/\chi_2 \sim \xi^{X_d}$ | $X_d = 2$ | $1.750$ | $1.712 \pm 0.013$ | $1.705$ | $1.875$ | $1.865 \pm 0.003$ |
| $\omega$ | $6 - D = -1.000$ | $-1.0000$ | $+0.0757 \pm 0.0508^*$ | $-0.4818 \pm 0.0118$ | $-0.5000$ | $-0.2311 \pm 0.0127$ |
| $\lambda_c$ | $0.0000$ | $1.8750$ | $3.8919 \pm 0.0953^*$ | — | $0.9375$ | $1.4417 \pm 0.0238$ |
| $\overline{\eta} + 3\eta$ | $0$ | $0$ | $-0.1275 \pm 0.0068$ | — | $0$ | $-0.0319 \pm 0.0017$ |
| $\nu + \eta - 1/2$ | $0$ | $0$ | $-0.0264 \pm 0.0021$ | — | $0$ | $-0.0066 \pm 0.0005$ |

$^*$Truncated $\beta(\lambda) = -\frac{\epsilon}{2}\lambda + \frac{4}{15}\lambda^2 + (-0.1530 \pm 0.0072)\lambda^3$ loses its real root above $\epsilon_{\max} = (4/15)^2/(-2b_3) = 0.2324$ ($D < 7.77$; discriminant $-0.2349$ at $D=7$). Note also that at $D=6.5$ ($\epsilon = 1.5$), $\eta_{\mathrm{P11}}$ hits a spurious pole ($1 - 0.6635\epsilon \approx 0$), and extrapolating the 2-loop series to $D=4$ ($\epsilon = 4$) gives $\nu_{2\ell} = 0.9905$, $\eta_{2\ell} = -0.9135$, $\theta_{2\ell} = 0.3855$ (confirming that $\epsilon=4$ is beyond the quantitative reach of 2-loop truncation, even though the signs of $\nu_2 > 0$ and $\eta_2 < 0$ move toward the numerical $D=4$ estimates $\nu \approx 1.46, \eta \approx -0.3$ quoted in `arXiv:2502.21089`).

*(Subtlety note: For $G^*$ we compare the $D \ge 8$ mean-field values of `arXiv:2502.21089` Eqs. after `(eq:def_K-point_susceptibility)`—where hyperscaling fails so $X_3 = 6$, $X_d = 2$, $D_f = 4$, $\nu = 1/2$, $\eta = \overline{\eta} = 0$, $\theta = 2$—while the finite-$T$ replicon Gaussian fixed point in $D > 6$ has $\nu_R = 1/2$, $\eta_R = 0$, $\gamma_R = 1$, and leading cubic-coupling irrelevant exponent $\omega_G = 6 - D = -1$ at $D=7$.)*

---

## 4. RG Flow Competition Along the dAT Line in $6 < D < 8$

### 4.1 Low-Field Portion ($H \to 0^+$, $T \to T_c^-$): Exact $D=8$ Crossover and Entry into $\mathcal{B}(G^*)$

Following Moore & Bray (`arXiv:1102.1675`) and Moore & Read (`arXiv:1801.09779`), the unreduced replica field theory (with $\epsilon_6 \equiv D - 6 > 0$) obeys at one loop:
$$\frac{dw}{dl} = \tfrac{1}{2}(-\epsilon_6 - 3\eta)w - 2w^3, \quad \frac{dr}{dl} = (2 - \eta - 4w^2)r, \quad \frac{dh^2}{dl} = \tfrac{1}{2}(D + 2 - \eta)h^2, \quad \frac{dy}{dl} = (4 - D - 2\eta - Bw^2)y + Aw^4,$$
with $\eta = -\frac{2}{3}w^2$ and $A > 0$. Integrating from $l = 0$ to the matching scale $l^*$ where the longitudinal/anomalous mass reaches $r(l^*) = 1$ (on the dAT line $Q = r/(2w)$, $h^2 = 2yQ^3$):
1. $w(l) = w_0 e^{-\epsilon_6 l/2} [1 + \frac{2w_0^2}{\epsilon_6}(1 - e^{-\epsilon_6 l})]^{-1/2} \sim C_w e^{-\frac{D-6}{2}l}$ as $l \to \infty$ (for fixed $D > 6$, $w_0 > 0$).
2. $r(l^*) = r(0) e^{2l^* - \frac{10}{3}\Delta(l^*)} = 1$, with $\Delta(\infty) = \frac{1}{2}\ln(1 + \frac{2w_0^2}{\epsilon_6}) < \infty$. Hence $e^{-l^*} \sim |r(0)|^{1/2}$ as $H \to 0^+$ ($r(0) \to 0^+$).
3. In the exact solution for $y(l)$,
   $$y(l) = e^{(4-D)l + (\frac{4}{3}-B)\Delta(l)}\left[y(0) + A\int_0^l w(l')^4 e^{-(4-D)l' - (\frac{4}{3}-B)\Delta(l')}\,dl'\right],$$
   the homogeneous bare term decays as $e^{-(D-4)l}$ while the inhomogeneous integrand behaves as $w(l')^4 e^{(D-4)l'} \sim e^{[D-4 - 2(D-6)]l'} = e^{(8-D)l'}$. Thus **$D = 8$ is the exact crossover dimension**:
   - For $6 < D < 8$: the induced term dominates strictly at large $l$, giving
     $$y(l) \simeq \frac{A}{8 - D}\, w(l)^4 \quad (l \to \infty).$$
     (As $D \to 6^+$, $\frac{1}{8-D} \to \frac{1}{2}$, reproducing Moore–Read's $y = \frac{1}{2} A w^4$ verbatim.)
   - For $D > 8$: the bare term $y(0) e^{-(D-4)l}$ dominates.
4. Matching to the Bray–Roberts reduced action at $r(l^*) = 1$ gives $w_1(l^*) = w(l^*) - 3u(l^*)Q(l^*)$ and $w_2(l^*) = 3y(l^*)Q(l^*) = \frac{3y(l^*)}{2w(l^*)}$ (`arXiv:1801.09779` Eqs. following `FBR`). Here $u(l)$ is another quartic coupling obeying the same flow equation as $y(l)$ with $(A, B)$ replaced by $(A', B')$ (`arXiv:1801.09779`), so $u(l^*)Q(l^*) \sim w(l^*)^3 \ll w(l^*)$ for $6 < D < 8$ (and $u(l^*)Q(l^*) \sim |r(0)|^{(D-2)/4} \ll |r(0)|^{(D-6)/4}$ for $D > 8$). Hence
   $$w_1(l^*) \sim w(l^*) \sim |r(0)|^{\frac{D-6}{4}} \to 0, \qquad w_2(l^*) \sim \begin{cases} \dfrac{3A}{2(8-D)} |r(0)|^{\frac{3(D-6)}{4}} \to 0, & 6 < D < 8, \\[6pt] |r(0)|^{\frac{D-2}{4}} \to 0, & D > 8, \end{cases}$$
   with ratio $w_2(l^*)/w_1(l^*) \sim |r(0)|^{(D-6)/2} \to 0$.

Therefore, at **every** $D \in (6, 8)$ (including $D=7$), as $H \to 0^+$ along the dAT line the matched coupling $(w_1(l^*), w_2(l^*))$ approaches the origin $(0,0)$ tangentially along the positive $w_1$-axis. Since $G^* = (0,0)$ is strictly locally attracting in the BR RG ($\partial w_i/\partial l = -\frac{D-6}{2} w_i + \mathcal{O}(w^3)$), there exists a non-empty low-field segment $[0, H_1(D))$ that lies strictly inside $\mathcal{B}(G^*)$.

### 4.2 Shape of $\mathcal{B}(G^*)$: 1-Loop BR and Full 2-Loop Minimal-Subtraction RG

Running `rg_flow_competition.py` computes the radial boundary of $\mathcal{B}(G^*)$ in both the 1-loop BR equations (`arXiv:1801.09779`, $\epsilon_6 = 1$ for $D=7$) and the **full 2-loop minimal-subtraction equations** of Charbonneau et al. (`arXiv:1808.02767` Eqs. (1)–(2), including all $\mathcal{O}(g^5)$ terms):

- **1-loop BR at $D = 7$** (units of $\sqrt{D-6} = 1$): Fixed points $U = (0.204124, 0)$, $Z = (0.009837, 0.141449)$ (IR eigenvalues $[-0.25624, +1.00000]$, saddle on $\partial\mathcal{B}(G^*)$). Radial boundary $r(\theta)$ in the $(w_1, w_2)$ plane: $\theta=0$: $0.20412$; $0.1$: $0.42521$; $0.25$: $1.11032$; $0.464 = \arctan(1/2)$: **unbounded**; $0.75$: $1.06080$; $1.0$: $0.31115$; $\pi/2$: $0.13420$; $2.0$: $0.11084$; $2.5$: $0.11492$; $\pi$: $0.20412$. Notice the basin opens into a semi-infinite wedge centered near the $T \to 0$ SK ray $w_2/w_1 = 1/2$ ($\theta = 0.464$), while at large coupling along $\theta = \pi/2$ or $\theta = 0$ the flow runs away.
- **Full 2-loop minimal-subtraction CHRSY (`O(g^5)`):**

**Table 4.1: Full 2-loop minimal-subtraction Gaussian basin boundary and FPs (`results_rg_flow.json`)**

| $D$ | Boundary $r(\theta)$ for $\theta = [0, 0.2, 0.464, 0.8, \pi/2, 2.2, \pi]$ | Unbounded wedge ($\theta \in [0.5, 1.3]$) | Saddle FP $Z$ (IR eigs) | Unstable FP $U$ (IR eigs) |
| :---: | :--- | :--- | :--- | :--- |
| $6.005$ | $[0.0268, 0.0322, 0.0480, 0.1801, 0.0407, 0.0230, 0.0268]$ | none ($\max r = 0.715$) | $(0.02824, 0.00196)$ ($[+0.0050, -0.0013]$) | $(0, 0.04075)$ ($[+0.0021, +0.0050]$) |
| $6.020$ | $[0.0533, 0.0640, 0.0956, 0.3600, 0.0811, 0.0458, 0.0533]$ | $[0.95, 1.30]$ | $(0.05617, 0.00390)$ ($[+0.0203, -0.0051]$) | $(0, 0.08106)$ ($[+0.0084, +0.0203]$) |
| $6.050$ | $[0.0834, 0.1001, 0.1495, 0.5688, 0.1268, 0.0717, 0.0834]$ | $[0.90, 1.30]$ | $(0.08790, 0.00610)$ ($[+0.0517, -0.0129]$) | $(0, 0.12684)$ ($[+0.0213, +0.0517]$) |
| $6.500$ | $[0.2366, 0.2841, 0.4242, \infty, 0.3596, 0.2034, 0.2366]$ | — | $(0.24924, 0.01719)$ ($[+0.6116, -0.1332]$) | $(0, 0.35958)$ ($[+0.2378, +0.6121]$) |
| $7.000$ | $[0.3105, 0.3728, 0.5567, \infty, 0.4718, 0.2669, 0.3105]$ | — | $(0.32703, 0.02247)$ ($[+1.3310, -0.2713]$) | $(0, 0.47180)$ ($[+0.5041, +1.3322]$) |
| $7.500$ | $[0.3602, 0.4325, 0.6459, \infty, 0.5473, 0.3096, 0.3602]$ | — | $(0.37936, 0.02600)$ ($[+2.0995, -0.4117]$) | $(0, 0.54728)$ ($[+0.7832, +2.1015]$) |

This reproduces CHRSY's basin collision at $d_{\mathrm{col}} \approx 6.01$ (`arXiv:1808.02767` Fig. 2(c)–(d)) and confirms that in minimal subtraction there is **no** strong-coupling finite-$T$ fixed point anywhere in $6 < D < 8$. *(Caveat: CHRSY Sec. III also displays a non-minimal coordinate-transformed scheme in which a strong-coupling fixed point persists above $d=6$; we do not claim absence of a finite-$T$ strong-coupling FP non-perturbatively.)*

For $D = 6 + \epsilon_6$ near $6^+$, the Moore–Read boundary $w(l_M^*) = \sqrt{\epsilon_6/24}$ gives (at $w_0 = 1$) $r(0)_M \sim \epsilon_6^{-5/3}(1/13)^{2/\epsilon_6}$: $1.95\times 10^{-20}$ ($D=6.1$), $8.96\times 10^{-10}$ ($D=6.2$), $1.09\times 10^{-3}$ ($D=6.5$), $7.27\times 10^{-2}$ ($D=7.0$), $2.48\times 10^{-1}$ ($D=7.5$), $3.94\times 10^{-1}$ ($D=7.9$).

### 4.3 Topological Basin-Switching Theorem on $\mathcal{C}$

**Proposition (Conditional basin switching).** Assume that for a given $D \in (6, 8)$:
1. *(PC-004480)* The model possesses a continuous critical dAT line $\mathcal{C} = \{(T(s), H(s)) : s \in [0,1]\}$ connecting $(T_c, 0)$ ($s=0$) to $(0, H_c)$ ($s=1$).
2. *(PC-004480)* The temperature perturbation $T$ is locally irrelevant at $Z^*$ (i.e., $y_T = -\theta < 0$ in the $T=0$ critical manifold, so $\mathcal{B}(Z^*) \cap \mathcal{C}$ contains a neighborhood of $(0, H_c)$ in $\mathcal{C}$ if $(0, H_c) \in \mathcal{B}(Z^*)$).
3. *(Explicitly added assumption)* The $T=0$ critical point $(0, H_c)$ of the $M=1$ short-range model lies in the basin $\mathcal{B}(Z^*)$ (and the low-field matching in Sec. 4.1 remains valid beyond 1-loop / 2-loop perturbation theory).

Then:
- $\mathcal{B}(G^*) \cap \mathcal{C}$ is a non-empty open subset of $\mathcal{C}$ containing $[0, s_1)$ for some $s_1 > 0$ (Sec. 4.1–4.2).
- $\mathcal{B}(Z^*) \cap \mathcal{C}$ is a non-empty open subset of $\mathcal{C}$ containing $(s_2, 1]$ for some $s_2 < 1$ (Assumptions 2–3).
- $\mathcal{B}(G^*) \cap \mathcal{B}(Z^*) = \emptyset$ because their universal critical exponents differ (Table 3.4: e.g. $\nu = 1/2$ vs $\approx 0.578$, $\eta = 0$ vs $\approx -0.104$, $X_3 = 6$ vs $\approx 5.29$, $X_d = 2$ vs $\approx 1.71$ at $D=7$).
- By connectedness of $[0, 1]$, $[0, 1] \neq (\mathcal{B}(G^*) \cap \mathcal{C}) \cup (\mathcal{B}(Z^*) \cap \mathcal{C})$. Hence **varying the field necessarily switches the basin of attraction**, and both $H_G^*(D) \equiv \sup\{H : [0, H) \subset \mathcal{B}(G^*)\}$ and $H_Z^*(D) \equiv \inf\{H : (H, H_c] \subset \mathcal{B}(Z^*)\}$ satisfy $0 < H_1(D) \le H_G^*(D) \le H_Z^*(D) \le H_2(D) < H_c(D)$.

**What remains open:** (i) Whether $H_G^*(D) = H_Z^*(D)$ (a single multicritical separatrix $H^*(D)$ directly separating $\mathcal{B}(G^*)$ and $\mathcal{B}(Z^*)$) or $H_G^*(D) < H_Z^*(D)$ (an intermediate non-perturbative, strong-coupling, or first-order segment—note the Moore–Read MCP $M$ marks $H_G^*(D)$ for $D \to 6^+$, and it is unknown whether the runaway flow beyond $M$ flows directly into $Z^*$ or to another phase/FP). (ii) The exact numerical value of $H_G^*(7)$ and $H_Z^*(7)$ for the $M=1$ hypercubic lattice. (iii) Proof (not assumption) that $(0, H_c) \in \mathcal{B}(Z^*)$ and $y_T < 0$ at $D=7$, given that the perturbative $Z^*$ exists in $D = 8 - \epsilon$ and the truncated 2-loop $\beta(\lambda)$ loses its root at $\epsilon_{\max} = 0.232$.

---

## 5. Non-Commutativity of $(M \to \infty, T \to 0, \xi \to \infty)$ on the $M$-Layer Lattice

At fixed $6 < D < 8$, the $M$-layer framework exposes why taking $M \to \infty$ first gives $D_{\mathrm{uc}} = 6$ while taking $T \to 0$ first gives $D_{\mathrm{uc}} = 8$:
- The $T=0$ loop expansion parameter is $u = g m^{D-8}$ with $g \propto 1/M$, so non-Gaussian $T=0$ fluctuations become $\mathcal{O}(1)$ at the Ginzburg length $\xi_G^{(8)}(M) \sim M^{1/(8-D)}$.
- At small $T > 0$, soft clusters of size $\xi$ have typical excitation gap $\Delta E(\xi) \sim \xi^{-\theta}$ (`arXiv:2502.21089` Eq. (14)), so thermal energy becomes comparable to the gap at $\xi_T(T) \sim T^{-1/\theta}$ (consistent with $T \chi_{\mathrm{th}}/\chi_{\mathrm{dis}} \sim T \xi^{-\theta}$ for $y_T = -\theta < 0$).
- Balancing $\xi_G^{(8)}(M) \sim \xi_T(T)$ defines the crossover temperature scale
  $$T_{\mathrm{cross}}(D, M) \sim M^{-\theta/(8-D)} \qquad (\theta = 2 - \tfrac{8-D}{4} + \mathcal{O}((8-D)^2) \text{ at } Z^*; \; \theta = 2 \text{ at } G^*).$$

**Table 5.1: Scaling factor $M^{-\theta_1/(8-D)}$ of $T_{\mathrm{cross}}(D, M)$ (1-loop $\theta_1 = 2 - (8-D)/4$)**

| $D$ | $\epsilon = 8-D$ | $\theta_1$ | $-\theta_1/\epsilon$ | $M = 1$ | $M = 10$ | $M = 100$ | $M = 1000$ |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| $6.5$ | $1.5$ | $1.625$ | $-1.083$ | $1.00\times 10^{0}$ | $8.25\times 10^{-2}$ | $6.81\times 10^{-3}$ | $5.62\times 10^{-4}$ |
| $7.0$ | $1.0$ | $1.750$ | $-1.750$ | $1.00\times 10^{0}$ | $1.78\times 10^{-2}$ | $3.16\times 10^{-4}$ | $5.62\times 10^{-6}$ |
| $7.5$ | $0.5$ | $1.875$ | $-3.750$ | $1.00\times 10^{0}$ | $1.78\times 10^{-4}$ | $3.16\times 10^{-8}$ | $5.62\times 10^{-12}$ |
| $7.9$ | $0.1$ | $1.975$ | $-19.750$ | $1.00\times 10^{0}$ | $1.78\times 10^{-20}$ | $3.16\times 10^{-40}$ | $5.62\times 10^{-60}$ |

Thus at any fixed $T > 0$, taking $M \to \infty$ forces $T \gg T_{\mathrm{cross}}$ (thermal crossover occurs before $u$ reaches $\mathcal{O}(1)$), recovering the FC $D_{\mathrm{uc}} = 6$ Gaussian regime (`arXiv:2103.17080`). Conversely, at fixed finite $M$ (including $M=1$), taking $T \to 0$ drives the bare state into $T \ll T_{\mathrm{cross}}$, reaching the $T=0$ strong-coupling region before thermal fluctuations turn on. Note that as $D \to 8^-$, $T_{\mathrm{cross}}(D, M)$ vanishes super-fast for any $M > 1$ because the exponent diverges as $-2/(8-D)$.

---

## 6. Finite-$z$ Bethe Lattice dAT Line Numerics ($z = 3, 14, 16$)

To quantify the bare microscopic inputs along the physical dAT line (contrasting finite $z = 2D = 14$ against SK $z \to \infty$), `bethe_finiteT_dAT.py` solves the finite-$T$ BP cavity equations and linearized replicon operator $(z-1)\lambda_R = 1$ (using exact analytic `erfc` $J$-integration with importance resampling at $T=0$ to eliminate Bernoulli weight collapse), together with the local total-field density $P_1(0)$, SK-proxy bare cubic couplings $w_1^{\mathrm{SK}} = \beta^3 \mathbb{E}[(1-m^2)^3]$ and $w_2^{\mathrm{SK}} = \beta^3 \mathbb{E}[2m^2(1-m^2)^2]$, and exact transfer-chain ratios $G_{\mathrm{LA}}(L)/G_R(L)$ where $G_{\mathrm{LA}} = G_R - 2 G_{\mathrm{CD}}$.

**Table 6.1: Selected dAT line points for $z = 3$, $z = 14$ ($D=7$), and $z = 16$ ($D=8$) (`results_bethe_finiteT.json`; $H_c(0)$ carries $\sim 0.5$–$1\%$ finite-population MC uncertainty, e.g. $z=14$ gives $1.246$ at $N_{\mathrm{pop}}=15\mathrm{k}$ vs $1.257$ at full $N_{\mathrm{pop}}=60\mathrm{k}$)**

| $z$ | $T_c$ | $H_c(0)$ | $T$ | $H_{\mathrm{dAT}}(T)$ | $(z-1)\lambda_R$ | $m_2$ | $P_1(0)$ | $w_1^{\mathrm{SK}}$ | $w_2^{\mathrm{SK}}$ | $\lambda_{\mathrm{LA}}^{\mathrm{SK}}$ | $G_{\mathrm{LA}}/G_R\,(L=1,2)$ |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| $3$ | $0.528833$ | $0.35842$ | $0.5024$ | $0.0029$ | $1.0008$ | $0.0607$ | $2.609$ | $6.70$ | $0.64$ | $3.143$ | $(0.859, 0.828)$ |
| $3$ | | | $0.2909$ | $0.1162$ | $1.0053$ | $0.5876$ | $0.795$ | $9.80$ | $4.38$ | $0.716$ | $(0.130, 0.081)$ |
| $3$ | | | $0.0529$ | $0.3080$ | $1.0061$ | $0.9449$ | $0.517$ | $199.44$ | $99.02$ | $0.117$ | $(0.006, -0.013)$ |
| $14$ | $0.924686$ | $1.25663$ | $0.8785$ | $0.0059$ | $1.0010$ | $0.0528$ | $1.905$ | $1.27$ | $0.11$ | $1.053$ | $(0.825, 0.755)$ |
| $14$ | | | $0.6473$ | $0.1965$ | $0.9868$ | $0.3814$ | $0.643$ | $1.48$ | $0.56$ | $0.469$ | $(0.202, 0.102)$ |
| $14$ | | | $0.3699$ | $0.6006$ | $0.9941$ | $0.7385$ | $0.366$ | $2.83$ | $1.38$ | $0.087$ | $(-0.011, 0.031)$ |
| $14$ | | | $0.0925$ | $1.0965$ | $1.0221$ | $0.9591$ | $0.222$ | $27.37$ | $13.91$ | $-0.024$ | $(0.019, -0.002)$ |
| $16$ | $0.934572$ | $1.33330$ | $0.8878$ | $0.0149$ | $0.9996$ | $0.0542$ | $1.856$ | $1.23$ | $0.11$ | $1.025$ | $(0.818, 0.748)$ |
| $16$ | | | $0.5140$ | $0.3959$ | $0.9939$ | $0.5691$ | $0.475$ | $1.85$ | $0.83$ | $0.239$ | $(0.046, 0.010)$ |
| $16$ | | | $0.0935$ | $1.1665$ | $0.9843$ | $0.9622$ | $0.202$ | $24.62$ | $12.33$ | $-0.003$ | $(0.015, -0.088)$ |

Key observations:
- Unlike the SK model (where $P_1(0) \sim T \to 0$ and $w_1^{\mathrm{SK}} \sim 1/T$), at finite $z$ the local-field density $P_1(0)$ remains strictly positive as $T \to 0$, so the bare SK-proxy cubic couplings diverge as $w_1^{\mathrm{SK}} \simeq \frac{16}{15} P_1(0)/T^2$ and $w_2^{\mathrm{SK}} \simeq \frac{8}{15} P_1(0)/T^2$ with $w_2^{\mathrm{SK}}/w_1^{\mathrm{SK}} \to 1/2$. At the lowest $T$ tabulated: $w_1^{\mathrm{SK}} / [\frac{16}{15}P_1(0)/T^2] = 1.0117$ ($z=3$), $0.9896$ ($z=14$), $0.9988$ ($z=16$), and $w_2^{\mathrm{SK}}/w_1^{\mathrm{SK}} = 0.4965, 0.5081, 0.5007$. *(Note: these are **bare** lattice couplings $w_0$, not the RG-matched couplings $w_1(l^*), w_2(l^*)$ at $r(l^*) = 1$, which still flow to $0$ as $H \to 0^+$ per Sec. 4.1.)*
- Note the crucial distinction between the thermal L/A correlation $G_{\mathrm{LA}}/G_R$ (which vanishes as $T \to 0$ because $\int \mathrm{sech}^2(x)(1-3\tanh^2 x)\,dx = 0$ and $m_4^{(1,2)}/m_2^{(1,2)} = 4/3$ per `arXiv:2103.17080`) and the direct $T=0$ cavity-field Jacobian mode, where $\lambda_{L/A} = \lambda_R$ strictly. Thus the low-$T$ region of the finite-$z$ Bethe dAT line simultaneously drives bare replica cubic couplings to $\infty$ (far outside the perturbative Gaussian basins of Table 4.1) and pushes the model into the $T=0$ cavity-degeneracy regime.

---

## 7. Explicit Caveats and Open Questions

1. **Unproved assumptions in the topological theorem (Sec. 4.3):** PC-004480 assumes a continuous dAT line and local irrelevance of $T$ at $Z^*$. Our conclusion that $\mathcal{B}(Z^*) \cap \mathcal{C}$ is non-empty additionally assumes that the $M=1$ short-range $T=0$ transition $(0, H_c)$ lies in $\mathcal{B}(Z^*)$ (not proven non-perturbatively at $D=7$). Note also that $y_T = -\theta < 0$ is motivated in `arXiv:2502.21089` by RFIM folklore rather than a direct finite-$T$ RG eigenvalue calculation in the $M$-layer expansion.
2. **Ansatz approximation at 2 loops:** Our $\mathcal{O}(\epsilon^2)$ calculation assumes that the leading large-$L$ semi-analytical Ansatz `arXiv:2502.21089` SI `[S3]` captures all universal $1/\epsilon$ poles at $\mathcal{O}(1/M^2)$ (no unmodeled $\mathcal{O}(1/M)$ renormalization of the Bethe tree distribution shape beyond the 2-loop diagrams $\{G_{2,a}, G_{2,b}, G_{3,a}, G_{3,b}, K_{2,3}\}$). Subleading powers of $L$ and contracted 4-degree vertices are suppressed by $m^2$ ($m^{D-6} \to 0$ for $D > 6$).
3. **Asymptotic 2-loop $\beta(\lambda)$ at $D = 7$ ($\epsilon = 1$):** Because $b_3 = -0.1530 \pm 0.0072 < 0$, the truncated 2-loop $\beta$-function loses its real root for $\epsilon > 0.2324$ ($D < 7.77$). Higher orders (3-loop) or Borel resummation are required to determine whether $Z^*$ stays real and stable down to $D = 7$.
4. **Boundary structure and exact location:** Whether $\partial\mathcal{B}(G^*)$ meets $\partial\mathcal{B}(Z^*)$ directly at a single multicritical point $H^*(D)$ or encloses an intermediate regime (strong-coupling FP, runaway/first-order transition) remains open, as do the exact values of $H_G^*(7)$ and $H_Z^*(7)$.

---

## 8. Files and Reproduction Commands

All scripts and precomputed data JSONs reside in `submission/PC-004480/` (total ~139 KB; zero external scratch dependencies):
- `mlayer_2loop_exact.py` + `results_exact.json`: SymPy $\overline{\mathrm{MS}}$ algebra, brute-force 2-loop graph census, `[S51]`/`[S66]` unit tests, exact GL $G_{2,a}$ and $G_{3,a}$ (~10 s).
- `mlayer_2loop_mc.py` + `results_2loop.json`: zero-split Möbius-inversion arcsine MC for $G_{2,b}$, $K_{2,3}$, $G_{3,b}$ and full combination (~7 min full; ~23 s with `--smoke`).
- `rg_flow_competition.py` + `results_rg_flow.json`: 1-loop BR, full 2-loop CHRSY ($\mathcal{O}(g^5)$) basin boundaries and wedge scan, Moore–Read MCP scaling, $M$-layer $T_{\mathrm{cross}}(D,M)$ (~15 s).
- `bethe_finiteT_dAT.py` + `results_bethe_finiteT.json`: overflow-free finite-$z$ Bethe lattice dAT line for $z = 3, 14, 16$ (~8 min full; ~30 s with `--smoke`).

Reproduce (always single-threaded):
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  python3 submission/PC-004480/mlayer_2loop_exact.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  python3 submission/PC-004480/rg_flow_competition.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  python3 submission/PC-004480/mlayer_2loop_mc.py           # add --smoke for ~23 s check
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  python3 submission/PC-004480/bethe_finiteT_dAT.py         # add --smoke for ~30 s check
```
