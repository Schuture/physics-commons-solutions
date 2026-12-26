# PC-014770: All-Orders Logarithmic Kernels for Exceptional Integrands in Elliptic Sectors

**Verdict: `result` — Answer: NO (false in general).**

The disappearance of the elliptic obstruction in the leading ($\varepsilon = 0$) integrand of a rational-coefficient master-integral candidate in an elliptic sector does **not** guarantee that all coefficients of the dimensionally regulated integral's Laurent expansion in $\varepsilon$ can be written in terms of iterated integrals with algebraic $\mathrm{d}\log W$ kernels.

We establish this decisively with a complete structural classification backed by exact symbolic derivations, rigorous monodromy proofs, and high-precision numerical verification across multiple kinematic points and orders in $\varepsilon$:

1. **Counterexample 1 — Type (II), real 2-loop 4-point Feynman integral (`family_D` / `dijet` / `NPA`, candidate `dlog1` $= J_{36}$ of [arXiv:2609.08875](https://arxiv.org/abs/2609.08875), [arXiv:2504.20897](https://arxiv.org/abs/2504.20897), [arXiv:2502.00118](https://arxiv.org/abs/2502.00118)):**
   - **Maximal cut (unconditional):** At $\varepsilon = 0$, the maximal-cut integrand collapses to $-\frac{1}{16}\,\mathrm{d}\log\!\bigl[(A(z)-\sqrt{P_4(z)})/(A(z)+\sqrt{P_4(z)})\bigr]$ with $A(z)=z^2+sz-2s$, $P_4(z)=z(s+z)(z^2+sz-4s)$, and $A^2-P_4 = 4s^2$. Restoring $\varepsilon\neq 0$ introduces the twist $(s+t+z)^{-2\varepsilon}$, breaking the $z\mapsto -s-z$ involution. Already at $\mathcal{O}(\varepsilon^1)$ above leading order ($\mathcal{O}(\varepsilon^5)$ with the $\varepsilon^4$ normalization), the maximal-cut integral on both torus cycles $\gamma_1, \gamma_2$ has $\lim_{t\to\infty} t^2 \partial_t I_{36}^{\mathrm{mc},(1)}(s,t) = F_i(s)$, a non-vanishing rational combination of complete elliptic integrals $\mathrm{K}(k(s)), \mathrm{E}(k(s))$ whose projective monodromy group is $\mathrm{P}\Gamma_0(4)\cong \mathrm{P}\Gamma(2)\cong F_2$. We prove rigorously (Lemma 1 + Theorem 1) that no finite $\overline{\mathbb{C}(s,t)}$-linear combination of iterated integrals of any finite length with algebraic $\mathrm{d}\log W(s,t)$ kernels can reproduce this.
   - **Full uncut 36-MI Feynman integral:** Using the exact `family_D.wl` differential equation and the $s,t\to 0$ boundary structure (with $J_{26}^{(0)}=J_{30}^{(0)}=-1$, $J_{35}^{(2)}=0$, $J_{33}^{(3)}(s,t)=J_{33}^{(3)}(s,0)$), we find that $J_{33}^{(3)}$ already carries a non-zero $s=-16$ elliptic monodromy $\Delta_{-16}[J_{33}^{(3)}, J_{34}^{(3)}] = -\frac{\pi^2}{2}[\psi_1+2\psi_2, v_1+2v_2]$ (matching the analytic continuation to $4.2\times 10^{-9}$), propagating directly into $\mathrm{d}J_{36}^{(4)}$ so that the full uncut integral $J_{36}$ already fails to be algebraic $\mathrm{d}\log$ at $\mathcal{O}(\varepsilon^4)$ (its $\mathcal{O}(\varepsilon^0)$ finite part!).

2. **Sharp Contrast & Counterexample 2 — Type (I) and Type (II) in `topbox` ([arXiv:1804.11144](https://arxiv.org/abs/1804.11144), [arXiv:1806.04981](https://arxiv.org/abs/1806.04981), [arXiv:2504.20897](https://arxiv.org/abs/2504.20897)):**
   - **Maximal cut (all-orders survival):** Both `dlog2` (Type I: $f_{\mathrm{ell}}(z_8)\equiv 0$ identically, non-zero residue $2$) and `dlog1` (Type II: $A(z_8)=(z_8-t)(z_8+3)$) are **exact eigenforms** of $\mathrm{d} - \varepsilon\,\mathrm{d}\log\!\bigl[\frac{st+(t-1)^2}{s(t-1)^2}\bigr]$ to **all orders in $\varepsilon$** on the maximal cut, geometrically explained by $B_{\mathrm{full}}(z_8=t, z_9) = s^2(t-1)^2/16$ being independent of $z_9$ while $G_{\mathrm{ext}} = -2s(st+(t-1)^2)$.
   - **Full uncut 45-MI Feynman integrals (failure at $\mathcal{O}(\varepsilon^4)$):** Expanding $\varepsilon^4 I_{\mathrm{dlog2}}$ and $\varepsilon^4 I_{\mathrm{dlog1}}$ in the canonical basis of `arXiv:1806.04981/supplementary_material.mpl`, $\mathcal{O}(\varepsilon^0)=\mathcal{O}(\varepsilon^1)=\mathcal{O}(\varepsilon^2)=\mathcal{O}(\varepsilon^3)=0$ identically (both integrals are finite at $\varepsilon=0$), while $\mathcal{O}(\varepsilon^4)$ contains $2265$ (`dlog2`) and $2429$ (`dlog1`) surviving elliptic iterated integrals involving all three pairwise distinct non-isotrivial elliptic curves $E^{(a)}, E^{(b)}, E^{(c)}$. In particular, $J_{33}=I_{1001111}$ is the unique basis integral in the expansion carrying curve $E^{(c)}$ at $\mathcal{O}(\varepsilon^3)$, and its differential-equation coupling in $\mathrm{d}(\varepsilon^4 I_{\mathrm{dlog2}})$ and $\mathrm{d}(\varepsilon^4 I_{\mathrm{dlog1}})$ is an explicit non-zero rational multiple of $\psi_1^{(c)}/\pi$ (ratio $1:6$ on $\eta_{3,4}^{(c)}$).

3. **Type (I) Maximal-Cut Mechanism (Twisted Cohomology):** We exhibit an explicit 2-variable twisted-cohomology integral with $f_{\mathrm{ell}}(z_1)\equiv 0$ and unit residue at $(z_1,z_2)=(a,+\sqrt{P_4(a)})$ whose twist contains an extra factor $(z_2+t)^{-\varepsilon}$ beyond $B^{-1-\varepsilon}$. On the torus cycle $\gamma_1\times S^1(z_2=\sqrt{P_4(z_1)})$, $I^{(0)}=0$, yet $\lim_{t\to\infty} t^2 \partial_t I^{(1)}/(2\pi i) = 2\int_{r_2}^{r_3} \sqrt{P_4(z_1)}/(z_1-a)\,\mathrm{d}z_1 \neq 0$, isolating why an extra non-exact twist factor breaks even Type (I) on the maximal cut (whereas in `topbox` `dlog2` the twist is purely $B_{\mathrm{full}}^{-\varepsilon}$).

4. **Reverse Direction — Mechanisms for All-Orders $\mathrm{d}\log$ Persistence:** We identify three concrete mechanisms by which leading-order cancellation does persist to all orders in $\varepsilon$: (a) involution/quotient-cover collapse (removing $(s+t+z)^{-2\varepsilon}$ in `family_D` reduces $J_{36}^{\mathrm{mc}}$ identically to a genus-0 Beta function to all orders in $\varepsilon$, verified to $2.5\times 10^{-28}$), (b) exact $\partial_{z_9}$-derivative with $z_9$-independent twist on the residue locus (`topbox` `dlog2`, Type I, on the maximal cut; `dlog1`, Type II, likewise survives via the exact eigenform DE in Section 4.2), and (c) IBP reduction to zero or polylogarithmic subsectors (e.g., `s1m`/`s2m`/`s3m` tadpole products in `VerifiedExamples.wl`).

---

## 1. Problem Formulation and Context

The open question was posed verbatim in Chaubey & Sotnikov, *"How to choose a good rational basis for elliptic Feynman integrals?"* ([arXiv:2609.08875](https://arxiv.org/abs/2609.08875), `longpaper.tex`, lines 1719–1724):

> "Before proceeding further, let us note that there are special cases in which the elliptic obstruction in~\cref{eq:elliptic-obstruction} disappears. An ordinary logarithmic candidate is obtained if there exists a non-trivial choice of the coefficients for which $f[n](\vb*{s},z)=0$ while at least one logarithmic leading singularity remains nonzero [Type (I)]. It may also be possible to express the remaining algebraic one-form as $\mathrm{d}\log\!\left(\frac{A(z)-\sqrt{P(z)}}{A(z)+\sqrt{P(z)}}\right)$ with some rational function $A(z)$ [Type (II)]. Such candidates remain logarithmic $k$-forms, at least at leading order in $\epsilon$ using the parametrization \eqref{eq:parametrization}. It would be interesting to understand whether they evaluate to iterated integrals with logarithmic kernels, which we leave for future work."

We refer to the two exceptional mechanisms as **Type (I)** ($f_{\mathrm{ell}}(z)\equiv 0$, surviving logarithmic residue) and **Type (II)** (remaining algebraic one-form equals $\mathrm{d}\log[(A(z)-\sqrt{P_4(z)})/(A(z)+\sqrt{P_4(z)})]$ with $A$ rational). Note that PC-014770 asks about iterated integrals with kernels $\mathrm{d}\log W$, where $W$ is **any algebraic function** of the external invariants and masses (over $\mathbb{C}$, of any finite length).

The complementary progress paper [arXiv:2604.25270](https://arxiv.org/abs/2604.25270) (Forner, Mella, Nega, Tancredi, Wagner, *JHEP* 10 (2026) 213) establishes that leading-singularity analysis beyond polylogarithms requires higher-order-in-$\varepsilon$ integrand analysis whenever higher poles occur (a pole of order $n$ produces a weight drop of order $n-1$, requiring $n-1$ additional orders in $\varepsilon$), but does not resolve the all-orders $\mathrm{d}\log W$ question for the exceptional Type (I)/(II) candidates.

---

## 2. General Impossibility Lemma (Quasi-Unipotence of Algebraic $\mathrm{d}\log$ Iterated Integrals)

**Lemma 1.** *Let $F(s,t)$ be a finite $\overline{\mathbb{C}(s,t)}$-linear combination*
$$F(s,t) = \sum_{j=1}^M c_j(s,t)\, I_j(s,t),$$
*where each $I_j$ is an iterated integral of length $\le L$ built from kernels $\mathrm{d}\log W_a$ with $W_a \in \overline{\mathbb{C}(s,t)}^\times$. Let $\Sigma \subset \mathbb{P}^1_s \times \mathbb{P}^1_t$ be the union of branch/pole divisors of the finite Galois splitting field $K / \mathbb{C}(s,t)$ containing all $c_j$ and $W_a$, and let $S_{\mathrm{bad}} \subset \mathbb{P}^1_s$ be the finite set of points where non-horizontal components of $\Sigma$ meet $\{t=\infty\}$. Choose a basepoint $(s_0, t_0)$ with $s_0 \notin S_{\mathrm{bad}}$ and $|t_0|$ sufficiently large. Let $H \trianglelefteq \pi_1(\mathbb{P}^1_s \setminus S_{\mathrm{bad}}, s_0)$ be the finite-index normal subgroup fixing $K$ (so every loop $\eta\in H$ lifts to a closed loop on the Galois cover $X_K$).*

*Then for every $\eta \in H$, there exists an integer $N \ge 1$ (bounded by the dimension of the suffix span of $\{I_j\}$) such that*
$$(\eta_* - 1)^N F(s,t) = 0,$$
*where $\eta_*$ denotes analytic continuation in $s$ along $\eta$ at fixed $t$. Moreover, if $\gamma \in \pi_1(\mathbb{P}^1_s \setminus S_{\mathrm{bad}}, s_0)$ is any loop, then $(\eta_* - 1)^N [(\gamma_* - 1) F(s,t)] = 0$ for all $\eta \in H$.*

*Proof.* Close $\{I_j\}$ under taking suffixes to obtain a finite vector $\vec{I} = (I_1, \dots, I_D)^T$ ordered by non-decreasing iteration length. It obeys $\mathrm{d}\vec{I} = \Omega\,\vec{I}$, where $\Omega$ is strictly lower-triangular with entries in $\Omega^1(K)$ (each entry is a $\mathbb{C}$-linear combination of $\mathrm{d}\log W_a$). Along any loop $\eta \in H$ at fixed $t$ avoiding $\Sigma$, $\Omega$ is single-valued, so the path-ordered exponential $U_\eta = \mathcal{P}\exp\!\int_\eta \Omega$ is lower-triangular with $1$'s on the diagonal (strictly unipotent), hence $(U_\eta - \mathbf{1}_D)^D = 0$. Since $\eta \in H$ also fixes every coefficient $c_j(s,t)\in K$,
$$(\eta_* - 1)^D F(s,t) = \vec{c}(s,t)^T (U_\eta - \mathbf{1}_D)^D \vec{I}(s,t) = 0.$$
For the second claim, because $H$ is normal in $\pi_1$, $\gamma_* F$ is fixed-coefficient linear in the same flat section space of $\mathrm{d}-\Omega$, specifically $(\eta_* - 1)^D (\gamma_* F) = \gamma_* \bigl[((\gamma^{-1}\eta\gamma)_* - 1)^D F\bigr] = 0$. By linearity, $(\eta_* - 1)^D [(\gamma_* - 1) F] = 0$. $\blacksquare$

**Remark (Passing to $t\to\infty$).** Because $\eta_*$ holds $t$ fixed, it commutes with $\partial_t$ and with $-t^2\partial_t(t\partial_t)$. For any compact loop $\eta$ in $\mathbb{P}^1_s\setminus S_{\mathrm{bad}}$, there exists $R_\eta>0$ such that $\eta\times\{t\}$ avoids $\Sigma$ for all $|t|>R_\eta$. Whenever $t^2\partial_t F(s,t) \to G(s)$ uniformly along $\eta$ and its finite analytic-continuation orbit as $t\to\infty$, we immediately conclude $(\eta_* - 1)^D G(s) = 0$. Note that if $G(s) = c_A F_A(s) + c_B F_B(s) + P(s)$ where $P(s)$ is single-valued in $s$ (e.g., a polynomial $-4sC_0$) and $(F_A, F_B)$ transforms by a representation $M_\eta \in \mathrm{SL}_2(\mathbb{Z})$ with $\det(M_\eta - \mathbf{1}_2) \neq 0$, then $(M_\eta - \mathbf{1}_2)^D (c_A, c_B)^T = 0$, forcing $c_A = c_B = 0$ (as long as $F_A, F_B$ are $\mathbb{C}$-linearly independent functions).

---

## 3. Counterexample 1: `family_D` (`dijet` / `NPA`) Candidate `dlog1` $= J_{36}$ (Type II)

### 3.1 Definition, Baikov Representation, and Leading-Order `dlog` Form

In `arXiv:2504.20897/anc/VerifiedExamples.wl` (`Dijet`) and `arXiv:2609.08875/anc/family_D.wl` (copied to `data/family_D.wl`, SHA256 `876bcc30...`), the 2-loop 4-point family in $d = 4 - 2\varepsilon$ with $m^2 = 1$ and $p_1^2=p_2^2=p_3^2=0$, $2p_1\cdot p_2 = s$, $2p_1\cdot p_3 = t$, $2p_2\cdot p_3 = -(s+t)$ has propagators
$$z_1=k_1^2,\; z_2=(k_1-p_1)^2,\; z_3=(k_1-p_1-p_2)^2,\; z_4=k_2^2-1,\; z_5=(k_2-p_1-p_2-p_3)^2-1,$$
$$z_6=(k_1-k_2)^2-1,\; z_7=(k_1-k_2+p_3)^2-1,\; z_8=(k_1-p_1-p_2-p_3)^2,\; z_9=(k_2+p_1)^2-1.$$

On the 7-propagator maximal cut $z_1=\cdots=z_7=0$, the loop-by-loop Baikov measure (matching `arXiv:2609.08875`, Eq. `eq:dijet-compact`) gives, with $z \equiv z_8$,
$$u_\varepsilon(s,t,z) = \bigl[t(s+t)\bigr]^{\varepsilon}\,s^{-1}\,(s+t+z)^{-1-2\varepsilon}\,(4s-sz-z^2)^{-\varepsilon}\,\frac{1}{\sqrt{P_4(z)}},$$
where the quartic defining the elliptic curve $E_D(s)$ is
$$P_4(z) = z(s+z)(z^2+sz-4s).$$
For $s>0$, its four real roots are ordered $r_1 < r_2 < r_3 < r_4$:
$$r_1 = \frac{-s-\sqrt{s(16+s)}}{2}, \quad r_2 = -s, \quad r_3 = 0, \quad r_4 = \frac{-s+\sqrt{s(16+s)}}{2}.$$
We define the closed A-cycle $\gamma_1$ encircling $[r_2,r_3]=[-s,0]$ and B-cycle $\gamma_2$ encircling $[r_3,r_4]$.

The top-sector numerator of `dlog1` $= J_{36}$ (identical in `VerifiedExamples.wl` and `family_D.wl`) factorizes exactly:
$$N_{\mathrm{dlog1}} = \frac{s}{4}z^2 + \frac{3s^2+2st}{8}z + \frac{s^3+s^2t}{8} = \frac{s}{8}(z+s+t)(2z+s).$$
The factor $(z+s+t)$ cancels the $(s+t+z)^{-1}$ pole in the Baikov measure! At $\varepsilon=0$, the maximal-cut one-form is purely Type (II):
$$\omega_{\mathrm{dlog1}}^{\mathrm{mc}}\Big|_{\varepsilon=0} = \frac{1}{8}\frac{(2z+s)\,\mathrm{d}z}{\sqrt{P_4(z)}} = -\frac{1}{16}\,\mathrm{d}\log\!\left(\frac{A(z)-\sqrt{P_4(z)}}{A(z)+\sqrt{P_4(z)}}\right),$$
with rational function $A(z) = z^2 + sz - 2s$, satisfying the exact identity (verified in `verify_familyD_maxcut.py`):
$$A(z)^2 - P_4(z) = 4s^2 \quad (\text{independent of } z), \qquad \frac{\mathrm{d}}{\mathrm{d}z}\log\!\left(\frac{A-\sqrt{P_4}}{A+\sqrt{P_4}}\right) = \frac{-2(2z+s)}{\sqrt{P_4(z)}}.$$

### 3.2 Exact 4×4 Maximal-Cut DE Verification (Cycles A & B, through $\mathcal{O}(\varepsilon^2)$)

Using the exact 36×36 differential equation in `data/family_D.wl` (integrability $\partial_t M_s - \partial_s M_t + [M_s, M_t] = 0$ verified with **0** nonzero entries at $(s,t,\varepsilon)=(3/7,5/11,1/13)$ and $(13/10,21/10,7/100)$), the top-sector basis $(J_{33}, J_{34}, J_{35}, J_{36})$ corresponds on the maximal cut to Baikov numerators
$$n_{33} = \frac{1}{16}, \quad n_{34} = -(z^2+sz-2s), \quad n_{35} = \frac{1}{16(s+t+z)}, \quad n_{36} = \frac{2z+s}{8}$$
multiplying $\bigl[t(s+t)\bigr]^\varepsilon (s+t+z)^{-2\varepsilon}(4s-sz-z^2)^{-\varepsilon}\,\mathrm{d}z/\sqrt{P_4(z)}$.

Row 36 of the maximal-cut 4×4 system is purely $\mathcal{O}(\varepsilon^1)$:
$$\partial_t J_{36}^{\mathrm{mc}} = \varepsilon\left(-8 J_{33}^{\mathrm{mc}} + 4(s+2t) J_{35}^{\mathrm{mc}} + \frac{s+2t}{t(s+t)} J_{36}^{\mathrm{mc}}\right),$$
$$\partial_s J_{36}^{\mathrm{mc}} = \varepsilon\left(-\frac{2(s-2t)}{s} J_{33}^{\mathrm{mc}} - \frac{4t^2}{s} J_{35}^{\mathrm{mc}} - \frac{s+2t}{s(s+t)} J_{36}^{\mathrm{mc}}\right).$$

Numerical verification (45-digit `mpmath`, 4th-order central differences; `data/familyD_maxcut_results.json`):

| Check | Point $(s,t,\varepsilon)$ | Residual / Value |
|---|---|---|
| Full 4×4 $\partial_t J - M_t^{(4)} J$, Cycle A | $(1.3, 2.1, +0.07)$ | $2.56\times 10^{-27}$ |
| Full 4×4 $\partial_s J - M_s^{(4)} J$, Cycle A | $(1.3, 2.1, +0.07)$ | $1.97\times 10^{-25}$ |
| Full 4×4 $\partial_t J - M_t^{(4)} J$, Cycle B | $(1.3, 2.1, -0.07)$ | $2.92\times 10^{-27}$ |
| Full 4×4 $\partial_s J - M_s^{(4)} J$, Cycle B | $(1.3, 2.1, -0.07)$ | $2.38\times 10^{-22}$ |
| Cycle A: $J_{36}^{(0)}$, $\partial_t J_{36}^{(1)}$ err, $\partial_t J_{36}^{(2)}$ err | $(1.3, 2.1)$ | $-2.4\times 10^{-48}$, $3.60\times 10^{-27}$, $7.06\times 10^{-27}$ |
| Cycle A: $J_{36}^{(0)}$, $\partial_t J_{36}^{(1)}$ err, $\partial_t J_{36}^{(2)}$ err | $(3.7, 5.2)$ | $-7.6\times 10^{-48}$, $6.44\times 10^{-29}$, $2.00\times 10^{-28}$ |
| Cycle B: $J_{36}^{(0)}$, $\partial_t J_{36}^{(1)}$ err, $\partial_t J_{36}^{(2)}$ err | $(1.3, 2.1)$ | $+i\pi/4$ ($0.785398163397\mathrm{i}$), $1.57\times 10^{-26}$, $4.31\times 10^{-26}$ |
| Cycle B: $J_{36}^{(0)}$, $\partial_t J_{36}^{(1)}$ err, $\partial_t J_{36}^{(2)}$ err | $(3.7, 5.2)$ | $+i\pi/4$ ($0.785398163397\mathrm{i}$), $1.64\times 10^{-28}$, $5.60\times 10^{-28}$ |

(Negative $\varepsilon = -0.07$ is used on Cycle B purely so $(4s-sz-z^2)^{-\varepsilon}$ is integrable directly at $z=r_4$ without needing a Pochhammer contour; the $\varepsilon$-expanded checks hold identically for both signs and include $\mathcal{O}(\varepsilon^2)$, one order beyond the claimed failure at $\mathcal{O}(\varepsilon^1)$.)

### 3.3 Exact Large-$t$ Limit and Non-Quasi-Unipotent $\mathrm{P}\Gamma_0(4)\cong F_2$ Monodromy

At $\mathcal{O}(\varepsilon^1)$, row 36 gives
$$\partial_t I_{36}^{\mathrm{mc},(1)}(s,t) = -\frac{1}{4}\oint_\gamma \frac{2z+s}{(s+t+z)\sqrt{P_4(z)}}\,\mathrm{d}z + \frac{s+2t}{t(s+t)}\,I_{36}^{\mathrm{mc},(0)}.$$
Expanding $(s+t+z)^{-1} = t^{-1} - (s+z)t^{-2} + \mathcal{O}(t^{-3})$ (uniformly on any compact cycle $\gamma$ for $|t| > 2\max_{z\in\gamma}|s+z|$), the $\mathcal{O}(t^{-1})$ term cancels identically against $\frac{s+2t}{t(s+t)}I_{36}^{\mathrm{mc},(0)} = \frac{2}{t}I_{36}^{\mathrm{mc},(0)} + \mathcal{O}(t^{-2})$, yielding
$$\lim_{t\to\infty} t^2\,\partial_t I_{36}^{\mathrm{mc},(1)}(s,t) = F_\gamma(s) \equiv \frac{1}{4}\oint_\gamma \frac{(2z+s)(s+z)}{\sqrt{P_4(z)}}\,\mathrm{d}z = -\frac{1}{2}J_{34}^{\mathrm{mc},(0)} + (2s^2+16s)J_{33}^{\mathrm{mc},(0)}.$$
Here we used $(2z+s)(s+z) = 2(z^2+sz-2s) + \frac{s}{2}(2z+s) + (\frac{s^2}{2}+4s)$ and the fact that the exact term $\frac{s}{2}(2z+s)\,\mathrm{d}z/\sqrt{P_4(z)}$ cancels the $\mathcal{O}(t^{-2})$ residue contribution against $I_{36}^{\mathrm{mc},(0)}$: indeed, $\frac{s+2t}{t(s+t)} = \frac{2}{t} - \frac{s}{t^2} + \mathcal{O}(t^{-3})$, and $-\frac{s}{t^2}I_{36}^{\mathrm{mc},(0)} + \frac{s}{8t^2}\oint_\gamma \frac{2z+s}{\sqrt{P_4}}\mathrm{d}z = 0$ identically!

With $s_d = \sqrt{s(16+s)}$ and Legendre parameter $k(s) = \frac{2s_d}{8+s+s_d}$, $\bar{k}=1-k$, we verified to $45$ digits (`err <= 1.4e-45`):
$$16 J_{33,A}^{(0)} = \frac{8\,\mathrm{K}(k)}{s+s_d}, \qquad J_{34,A}^{(0)} = (s+s_d)\,\mathrm{E}(k), \qquad 16 J_{33,B}^{(0)} = \frac{8\mathrm{i}\,\mathrm{K}(\bar{k})}{s+s_d}.$$
Hence on Cycle A,
$$F_A(s) = -\frac{s+s_d}{2}\,\mathrm{E}(k(s)) + \frac{s(s+8)}{s+s_d}\,\mathrm{K}(k(s)).$$

Large-$t$ convergence verification (`data/familyD_maxcut_results.json`):

| $s$ | $t$ | $t^2\partial_t I_{36,A}^{(1)}$ | $t^2\partial_t I_{36,A}^{(1)} - F_A(s)$ | $t^2\partial_t I_{36,B}^{(1)}$ | $t^2\partial_t I_{36,B}^{(1)} - F_B(s)$ |
|---|---|---|---|---|---|
| $1.3$ | $10^4$ | $0.288127947370976$ | $-3.746\times 10^{-5}$ | $2.56889187419281\,\mathrm{i}$ | $-7.423\times 10^{-4}\,\mathrm{i}$ |
| $1.3$ | $10^5$ | $0.288161658200913$ | $-3.746\times 10^{-6}$ | $2.56955988314534\,\mathrm{i}$ | $-7.424\times 10^{-5}\,\mathrm{i}$ |
| $1.3$ | $10^6$ | $0.288165029690915$ | $-3.746\times 10^{-7}$ | $2.56962670245235\,\mathrm{i}$ | $-7.425\times 10^{-6}\,\mathrm{i}$ |
| $1.3$ | $\infty$ | $0.288165404305484$ | $0$ | $2.56963412702649\,\mathrm{i}$ | $0$ |
| $3.7$ | $10^4$ | $1.35967281465312$ | $-5.031\times 10^{-4}$ | $4.99232190621304\,\mathrm{i}$ | $-3.009\times 10^{-3}\,\mathrm{i}$ |
| $3.7$ | $10^5$ | $1.36012558016228$ | $-5.032\times 10^{-5}$ | $4.99502975289278\,\mathrm{i}$ | $-3.010\times 10^{-4}\,\mathrm{i}$ |
| $3.7$ | $10^6$ | $1.36017087228870$ | $-5.033\times 10^{-6}$ | $4.99530069494632\,\mathrm{i}$ | $-3.011\times 10^{-5}\,\mathrm{i}$ |
| $3.7$ | $\infty$ | $1.36017590492206$ | $0$ | $4.99533080138635\,\mathrm{i}$ | $0$ |

The error shrinks by an exact factor of $10$ per decade in $t$, matching $\mathcal{O}(t^{-1})$.

**Exact $j$-invariant and monodromy.** The elliptic curve $E_D(s)$ has
$$j(E_D(s)) = \frac{(s^2+16s+16)^3}{s(s+16)}, \qquad j(E_D(s)) - 1728 = \frac{(s+8)^2(s^2+16s-8)^2}{s(s+16)},$$
which is the pullback of the $\Gamma_0(2)$ modular map $j(u) = 256(u+1)^3/u$ ($j(u)-1728 = 64(u+4)(2u-1)^2/u$) under $u = s(s+16)/16$. Thus $E_D(s)$ defines the torsion-free index-6 modular curve $X_0(4)\cong X(2)$ with cusps at $s=0,-16,\infty$ of widths $1,1,4$.

Integrating the exact $\varepsilon=0$ homogeneous 2×2 ODE for $(J_{33}, J_{34})$ (identical to $(J_{31}, J_{32})$),
$$\partial_s\begin{pmatrix}y_1\\y_2\end{pmatrix} = \begin{pmatrix}-\frac{s+12}{s(s+16)} & \frac{1}{8s^2(s+16)}\\ -\frac{128}{s+16} & \frac{s+12}{s(s+16)}\end{pmatrix}\begin{pmatrix}y_1\\y_2\end{pmatrix},$$
in the half-cycle basis $\psi_1(s) = \frac{2\mathrm{K}(k)}{\sqrt{r_{31}r_{42}}}$, $\psi_2(s) = \frac{-2\mathrm{i}\mathrm{K}(\bar{k})}{\sqrt{r_{31}r_{42}}}$ (with basepoint $s_0=1$; $W = \psi_1 v_2 - \psi_2 v_1 = 16\mathrm{i}\pi$ constant to $10^{-18}$), right-multiplication monodromy $[\psi_1,\psi_2]\mapsto [\psi_1,\psi_2]M_\gamma$ gives (RK4 errors $\le 3.6\times 10^{-8}$):
$$M_0 = \begin{pmatrix}-1 & 1\\ 0 & -1\end{pmatrix}\;(\text{err }1.1\times 10^{-10}), \quad M_{-16} = \begin{pmatrix}3 & -1\\ 4 & -1\end{pmatrix}\;(\text{err }2.8\times 10^{-8}), \quad M_\infty = M_{-16}M_0 = \begin{pmatrix}-3 & 4\\ -4 & 5\end{pmatrix}\;(\text{err }3.6\times 10^{-8}).$$
These lie in $\Gamma_0(4)$ and satisfy $\mathrm{diag}(2,1)\,(-M_0^{-1})\,\mathrm{diag}(\tfrac12,1) = \bigl(\begin{smallmatrix}1&2\\0&1\end{smallmatrix}\bigr)$, $-\mathrm{diag}(2,1)\,(-M_0 M_{-16})\,\mathrm{diag}(\tfrac12,1) = \bigl(\begin{smallmatrix}1&0\\-2&1\end{smallmatrix}\bigr)$, generating $\mathrm{P}\Gamma(2)\cong F_2$ (free group on 2 generators).

**Theorem 1 (Unconditional maximal-cut disproof).** *Neither $I_{36,A}^{\mathrm{mc},(1)}(s,t)$ nor $I_{36,B}^{\mathrm{mc},(1)}(s,t)$ can be written as a finite $\overline{\mathbb{C}(s,t)}$-linear combination of iterated integrals of any finite length with algebraic $\mathrm{d}\log W(s,t)$ kernels.*

*Proof.* Suppose for contradiction that $I_{36,A}^{\mathrm{mc},(1)}(s,t)$ admits such a representation, with finite-index normal subgroup $H \trianglelefteq \pi_1(\mathbb{P}^1_s \setminus S_{\mathrm{bad}}, s_0)$ of index $d$ and suffix dimension $D$ as in Lemma 1. Since $F_A, F_B$ are holomorphic everywhere on $\mathbb{C}\setminus\{0,-16\}$, the monodromy on $(F_A, F_B)$ is trivial around all points of $S_{\mathrm{bad}}\setminus\{0,-16,\infty\}$; choosing $\gamma_0, \gamma_{-16} \in \pi_1(\mathbb{P}^1_s\setminus S_{\mathrm{bad}}, s_0)$ as small loops around $0$ and $-16$ inside punctured disks containing no other points of $S_{\mathrm{bad}}$ (connected to $s_0$ along the same paths in the upper half-plane used above), they act strictly as $M_0, M_{-16}$ (note $F_A = -\frac{1}{2}J_{34,A}^{(0)} + (2s^2+16s)J_{33,A}^{(0)}$ and $F_B$ have single-valued *rational* coefficients in $s$ multiplying the exact periods $(J_{33}^{(0)}, J_{34}^{(0)})$, with no branch ambiguity from $\sqrt{s(16+s)}$). Let $k = 2d!$ (even). Then $\eta := \gamma_0^{-k}(\gamma_0\gamma_{-16})^{-k} \in H$ has monodromy matrix
$$M_\eta = \begin{pmatrix}1 & k\\ 0 & 1\end{pmatrix}\begin{pmatrix}1 & 0\\ 4k & 1\end{pmatrix} = \begin{pmatrix}1+4k^2 & k\\ 4k & 1\end{pmatrix},$$
with $\operatorname{tr}(M_\eta) = 2+4k^2$ and $\det(M_\eta - \mathbf{1}_2) = 2 - \operatorname{tr}(M_\eta) = -4k^2 \neq 0$. Thus $(M_\eta - \mathbf{1}_2)^D$ is invertible. Since $F_A, F_B$ are $\mathbb{C}$-linearly independent ($M_0$ sends $F_B/F_A \mapsto F_B/F_A - 1$, non-constant, and $F_A(1.3)=0.288165\dots\neq 0$), Lemma 1 plus the uniform $t\to\infty$ limit yields $(M_\eta - \mathbf{1}_2)^D (1, 0)^T = 0$, contradicting invertibility. The identical proof with $(0,1)^T$ disproves $I_{36,B}^{\mathrm{mc},(1)}$. $\blacksquare$

### 3.4 Full Uncut 36-MI Feynman Integral `family_D.wl` $J_{36}(s,t;\varepsilon)$

We also verify that the failure does **not** cancel against subsectors in the full uncut 36-MI Feynman integral (`verify_familyD_uncut.py`, `data/familyD_uncut_results.json`):

1. **$(s+16)$ isolation:** Among all 46 one-forms in `family_D.wl`, only $w_{21}, w_{23}, w_{24}, w_{25}, w_{26}, w_{32}, w_{35}, w_{36}, w_{37}, w_{42}, w_{43}, w_{44}$ contain $(s+16)$, and they appear **exclusively in rows 31–35** (never in any polylogarithmic subsector $J_1,\dots,J_{30}$ or in row 36 itself). Hence all $J_1,\dots,J_{30}$ are holomorphic at $s=-16$ for generic $t$.
2. **Cross-check vs. [arXiv:2609.08875](https://arxiv.org/abs/2609.08875) Appendix A:** In the $s$-only subsector `[1,2,3,6,7,13,14,15,31,32]`, $J_1^{(0)}=1$, $J_2 = -2(-s)^{-\varepsilon}\Gamma(1-\varepsilon)^2/\Gamma(1-2\varepsilon)$, $J_6^{(2)} = 4\operatorname{arsinh}^2(\sqrt{-s}/2)$, $J_7^{(2)} = -2\operatorname{arsinh}^2(\sqrt{-s}/2)$, giving $J_6^{(2)} + \frac{13}{4}J_7^{(2)} = -\frac{5}{4}I(\omega_1,\omega_1)$, and $J_{15}^{(2)}\sqrt{s(s+4)} = -I(\omega_2,\omega_3)$. Variation of parameters on rows 31–32 reproduces $J_{31}^{(4)}(s) = \psi_1(s) J_{\mathcal{C},\psi}^{(4)}(s)$ from Appendix A of `2609.08875` at $s=1.3$ (`Re J_{31}^{(4)}(1.3) = 0.0153098989411645474`, abs diff **$1.21\times 10^{-27}$**).
3. **Exact $\mathcal{O}(\varepsilon^0\text{–}\varepsilon^3)$ analysis of $J_{33}, J_{34}, J_{35}, J_{36}$:** From the soft-$k_1$ region at $s,t\to 0$ (since all $k_2$-propagators are massive), $\mathrm{Tri}(s)\cdot T(1,2) = \frac{(-s)^{-\varepsilon}}{s\varepsilon^3}$ fixes $J_{26}^{(0)} = J_{30}^{(0)} = -1$ (confirmed by exact cancellation in row 25, matching $\varepsilon^3 s\,\mathrm{Tri}(s)\,T(1,3) = -\frac{1}{2}\varepsilon$, and in row 26/30 yielding $\mathrm{d}J_{26}^{(1)}=\mathrm{d}J_{30}^{(1)}=\mathrm{d}\log(-s)$!). This gives:
   $$J_{25}^{(1)} = -J_5^{(1)}(t), \qquad J_{29}^{(1)} = -J_4^{(1)}(s+t), \qquad J_{35}^{(2)} = 0, \qquad J_{36}^{(2)}(s,t) = \operatorname{arsinh}^2\!\frac{\sqrt{-t}}{2} - \arcsin^2\!\frac{\sqrt{-s-t}}{2}.$$
   Since $J_{35}^{(2)} = 0$ and $w_{26,t} = 0$, we get **$\partial_t J_{33}^{(3)} = 0$** identically: $J_{33}^{(3)}(s,t) = J_{33}^{(3)}(s,0)$ is strictly independent of $t$! The exact curvature of $\mathrm{d}J_{33}^{(3)}$ vanishes symbolically for all $(s,t)$. At $t=0$ (for $s>0$), $J_{33}^{(3)}(s,0)$ and $J_{34}^{(3)}(s,0)$ obey the $E_D(s)$ inhomogeneous ODE with sources
   $$f_1(s) = -\frac{J_{36}^{(2)}(s,0)}{2s(s+16)} = \frac{\operatorname{arsinh}^2(\sqrt{s}/2)}{s(s+16)}, \qquad f_2(s) = 2s J_4^{(1)}(s) - \frac{32}{s+16}\operatorname{arsinh}^2\!\frac{\sqrt{s}}{2},$$
   with unique $s=0$-regular solution
   $$J_{33}^{(3)}(s) = \frac{s}{96} - \frac{s^2}{960} + \frac{s^3}{8960} - \frac{s^4}{72576} + \frac{31s^5}{15966720} - \frac{s^6}{3294720} + \mathcal{O}(s^7).$$
   (Moreover, any additive constant $C_{36}$ in $J_{36}^{(2)}$ generates the exact rational particular solution $(y_1, y_2) = (0, 4s)$, carrying zero $s=-16$ monodromy!)
4. **Exact $s=-16$ monodromy propagating into $J_{36}^{(4)}$:** Because the sources $f_1, f_2$ are holomorphic on $|s+16|=1$ (verified: $|L_{\mathrm{after}}-L_{\mathrm{before}}|=5.7\times 10^{-13}$), analytic continuation of $(J_{33}^{(3)}, J_{34}^{(3)})$ from $s=0.05\to 1\to -8+3\mathrm{i}\to -15\circlearrowleft(-16)\to 1$ yields the jump $\Delta_{-16} = M_{-16}-I$:
   $$\Phi(1)^{-1}\,\Delta_{-16}\!\begin{pmatrix}J_{33}^{(3)}\\J_{34}^{(3)}\end{pmatrix} = \begin{pmatrix}-4.9348022034 - 3.1\times 10^{-9}\mathrm{i}\\ -9.8696044048 + 3.7\times 10^{-9}\mathrm{i}\end{pmatrix} = -\frac{\pi^2}{2}\begin{pmatrix}1\\2\end{pmatrix} \quad (\text{errs }4.2\times 10^{-9},\;5.3\times 10^{-9}).$$
   Since $\psi_1 = +8 I_{33,A}^{\mathrm{mc},(0)}$ and $\psi_2 = -8 I_{33,B}^{\mathrm{mc},(0)}$, this is $-4\pi^2(I_{33,A}^{\mathrm{mc},(0)} - 2 I_{33,B}^{\mathrm{mc},(0)})$. Because $\Delta_{-16}$ commutes with $\mathrm{d}$ and annihilates $J_1,\dots,J_{30}$ and $J_{36}^{(2)}, J_{36}^{(3)}$ (since $J_{31}^{(2)}=J_{33}^{(2)}=J_{35}^{(2)}=0$ gives $\Delta_{-16}J_{36}^{(3)}=0$, and $J_{31}^{(3)}=0$ — because row 32 couples to $J_{6,7,13,14,15}=\mathcal{O}(\varepsilon^2)$ only at $\mathcal{O}(\varepsilon^2)$ — eliminates the row-36 col-31 term $-2\varepsilon w_3 J_{31}$ from $\Delta_{-16} J_{36}^{(4)}$), applying $\Delta_{-16}$ to rows 35 and 36 gives
   $$\Delta_{-16} J_{35}^{(3)}(s,t) = -4\pi^2\bigl(I_{35,A}^{\mathrm{mc},(0)} - 2 I_{35,B}^{\mathrm{mc},(0)}\bigr) + \frac{C_0}{\sqrt{P_{35}(s,t)}}, \qquad P_{35} = t(s+t)(t^2+st-4s),$$
   with $C_0\in\mathbb{C}$ strictly constant (independent of both $s$ and $t$, verified since $-\omega_5-\omega_7-\frac12\omega_{41} = \mathrm{d}\log(P_{35}^{-1/2})$), and
   $$\mathrm{d}\bigl(\Delta_{-16} J_{36}^{(4)}(s,t)\bigr) = -4\pi^2\Bigl[\omega_{46}\bigl(I_{33,A}^{\mathrm{mc},(0)} - 2 I_{33,B}^{\mathrm{mc},(0)}\bigr) + 2\omega_{17}\bigl(I_{35,A}^{\mathrm{mc},(0)} - 2 I_{35,B}^{\mathrm{mc},(0)}\bigr)\Bigr] + \frac{2\omega_{17}\,C_0}{\sqrt{P_{35}(s,t)}}.$$
   At large $t$, $4(s+2t)/\sqrt{P_{35}} = 8/t - 4s/t^2 + \mathcal{O}(t^{-3})$, so taking $\lim_{t\to\infty} -t^2\partial_t\bigl[t\,\partial_t(\Delta_{-16} J_{36}^{(4)})\bigr]$ annihilates both $1/t$ terms ($8C_0/t$ and $-4\mathrm{i}\pi^3/t$) and isolates
   $$G(s) = -4\pi^2\bigl(F_A(s) - 2 F_B(s)\bigr) - 4s C_0.$$
   For any $\eta\in H$, $(\eta_*-1)(-4sC_0)=0$, so by Lemma 1 and Theorem 1 (with $(1,-2)^T\neq 0$ and $\det(M_\eta - \mathbf{1}_2) = -4k^2 \neq 0$), the **full uncut** $J_{36}^{(4)}(s,t)$ (the $\mathcal{O}(\varepsilon^0)$ finite part of `dlog1`) cannot be written using iterated integrals over algebraic $\mathrm{d}\log W(s,t)$ kernels — conditional only on the standard $s,t\to 0$ boundary values above (and note that even if the $J_{36}^{(4)}$ boundary were altered, the unconditional maximal-cut proof of Theorem 1 stands completely independently).

*(Remark: in `arXiv:2502.00118`, elliptic letters are found to cancel in the poles of the full gauge-invariant amplitude, not in individual master integrals like $J_{33}$ or $J_{36}$.)*

---

## 4. Counterexample 2 & Dichotomy: `topbox` `dlog2` (Type I) and `dlog1` (Type II)

We analyze the planar double-box with a closed top-quark loop (`topbox`, $m^2=1$, $d=4-2\varepsilon$, [arXiv:1804.11144](https://arxiv.org/abs/1804.11144), [arXiv:1806.04981](https://arxiv.org/abs/1806.04981), [arXiv:2504.20897](https://arxiv.org/abs/2504.20897)) via `verify_topbox_dlog.py` (`data/topbox_results.json`), using $s = -(1-x)^2/x$ and $t = y$.

### 4.1 Exact Symbolic Type (I) / Type (II) Decomposition

From the 5×5 Schur-complement Baikov polynomial $B_{\mathrm{full}}(z_8, z_9) = a_9(z_8) z_9^2 + b_9(z_8) z_9 + c_9(z_8)$ on the 7-propagator maximal cut, we obtain for all $(s,t)$:
- External Gram determinant: $G_{\mathrm{ext}} = -2s\bigl(st+(t-1)^2\bigr)$.
- Specializations of $B_{\mathrm{full}}$:
  $$B_{\mathrm{full}}(z_8=t, z_9) = \frac{s^2(t-1)^2}{16}\;(\text{independent of }z_9!), \qquad B_{\mathrm{full}}(z_8=t-4, z_9) = \frac{s^2(2z_9-t+3)^2}{16}.$$
- **`dlog2` is Type (I):** $N_{\mathrm{dlog2}}/B_{\mathrm{full}} = \frac{1}{z_8-t}\frac{\partial_{z_9} B_{\mathrm{full}}}{B_{\mathrm{full}}}$, i.e., $f_{\mathrm{ell}}(z_8) \equiv 0$ identically for all $(s,t)$, with non-zero logarithmic residue $2$.
- **`dlog1` is Type (II):** $\alpha_1/(2a_9) = \frac{2}{z_8-s-t+4}$, and the elliptic remainder reduces to $\mathrm{d}\log\!\bigl[(A-\sqrt{Q_4})/(A+\sqrt{Q_4})\bigr]$ with $A(z_8)=(z_8-t)(z_8+3)$ and $A^2-Q_4 = \frac{4(t-1)^2}{s}(z_8-t)(z_8-s-t+4)$.

### 4.2 All-Orders Maximal-Cut Survival (Exact Eigenforms)

In the 45-MI basis of `arXiv:1806.04981/supplementary_material.mpl` (note a critical parsing requirement: Maple's `Complex(b)` means $\mathrm{i}b$, not real $b$; fixing this restores full 5×5 top-sector integrability $\max|\mathrm{d}A - A\wedge A| = 5.02\times 10^{-8}$ at $(x,y,\varepsilon)=(0.2,0.3,0.07)$ with finite-difference step $10^{-7}$):
$$\varepsilon^4 I_{\mathrm{dlog2}} = c_{41} J_{41} - \frac{1}{64} J_{42} - \frac{1}{16} J_{44} - \frac{1}{8} J_{45} + \text{subsectors},$$
$$\varepsilon^4 I_{\mathrm{dlog1}} = 2c_{41} J_{41} - \frac{1}{32} J_{42} - \frac{3}{8} J_{44} + \text{subsectors},$$
where $c_{41} = \frac{(y-1)^2}{8s}\frac{\psi_1^{(b)}}{\pi}$, and the exact subsector shifts are read verbatim from `topbox_rev3.tex` lines 2381–2445 (involving $J_{14}, J_{16}, J_{17}, J_{19}, J_{22}, J_{23}, J_{24}, J_{27}, J_{36}, J_{37}, J_{39}, J_{40}$).

**Symbolically for all $(x,y)$**, on the maximal cut (cols 41–45), both `dlog2` and `dlog1` satisfy
$$\mathrm{d}\,T_{\mathrm{top}}(I_{\mathrm{dlog}\,i}) = \varepsilon\,\mathrm{d}\log\!\left(\frac{st+(t-1)^2}{s(t-1)^2}\right)\,T_{\mathrm{top}}(I_{\mathrm{dlog}\,i}) \qquad (i=1,2),$$
with zero symbolic residual across all 5 top-sector columns at $\mathcal{O}(\varepsilon^1)$ (and identically zero at $\mathcal{O}(\varepsilon^0)$ on cols 42–45; col 41 cancels $-\mathrm{d}c_{41}$ to $8.3\times 10^{-17}$ at $(0.2,0.3)$ and $6.2\times 10^{-17}$ at $(0.13,0.41)$). Because the DE is strictly linear in $\varepsilon$, this holds to **all orders in $\varepsilon$**: on the maximal cut, $I_{\mathrm{dlog}\,i}^{\mathrm{mc}} = C_i(\varepsilon)\bigl[\frac{st+(t-1)^2}{s(t-1)^2}\bigr]^\varepsilon$ is purely logarithmic to all orders!

Geometrically, for `dlog2`, $\frac{N_{\mathrm{dlog2}}}{B_{\mathrm{full}}^{1+\varepsilon}} = -\frac{1}{\varepsilon}\partial_{z_9}\!\bigl(\frac{B_{\mathrm{full}}^{-\varepsilon}}{z_8-t}\bigr)$, and on the residue locus $z_8=t$ the Baikov twist collapses to $G_{\mathrm{ext}}^\varepsilon B_{\mathrm{full}}(t,z_9)^{-\varepsilon} = (-32)^\varepsilon\bigl[\frac{st+(t-1)^2}{s(t-1)^2}\bigr]^\varepsilon$, completely independent of $z_9$.

### 4.3 Full Uncut `topbox` Integrals Fail at $\mathcal{O}(\varepsilon^4)$ (Finite Part)

The three elliptic curves $E^{(a)}$ (sunrise, sector 73), $E^{(b)}$ (double-box, sector 127), and $E^{(c)}$ (triangle-box, sector 121) have pairwise distinct non-isotrivial $j$-invariants: at $(s,t)=(3,5)$,
$$j(E^{(a)}) = \frac{16384}{5}, \qquad j(E^{(b)}) = \frac{256000000}{4557}, \qquad j(E^{(c)}) = \frac{3538944}{1519}.$$
(Moreover $j(E^{(a)})$ depends only on $t$, whereas $j(E^{(b)}), j(E^{(c)})$ depend on both $s,t$.)

Using the exact full-system expansion $J_1,\dots,J_{45}$ in `supplementary_material.mpl`:
- **Cancellation of poles:** At both rational test points $(x,y,\psi_1^{(b)}/\pi) = (2/7,3/11,5/13)$ and $(3/13,5/17,11/19)$, **all** terms at $\mathcal{O}(\varepsilon^0), \mathcal{O}(\varepsilon^1), \mathcal{O}(\varepsilon^2), \mathcal{O}(\varepsilon^3)$ vanish identically (including all 15 canonicalized $\mathcal{O}(\varepsilon^3)$ terms). Thus both $I_{\mathrm{dlog2}}$ and $I_{\mathrm{dlog1}}$ are finite at $\varepsilon=0$.
- **Non-vanishing elliptic content at $\mathcal{O}(\varepsilon^4)$ (i.e., $I_{\mathrm{dlog}}^{(0)}$):**
  - `dlog2` (Type I): **2267** terms total, **2265** elliptic (787 involving $E^{(a)}$, 1908 involving $E^{(b)}$, 297 involving $E^{(c)}$; counts overlap).
  - `dlog1` (Type II): **2431** terms total, **2429** elliptic (851 $E^{(a)}$, 2062 $E^{(b)}$, 282 $E^{(c)}$).
- **Sharp curve-$E^{(c)}$ isolation:** Although the sunrise columns $6, 7$ and triangle-box column $35$ cancel identically (`col 6 = col 7 = col 35 = 0`) in both $\mathrm{d}(\varepsilon^4 I_{\mathrm{dlog2}})$ and $\mathrm{d}(\varepsilon^4 I_{\mathrm{dlog1}})$, **none** of the 16 basis integrals appearing in $I_{\mathrm{dlog2}}, I_{\mathrm{dlog1}}$ contains curve $E^{(c)}$ at $\mathcal{O}(\varepsilon^3)$. The **unique** integral coupling at $\mathcal{O}(\varepsilon^1)$ to $\mathcal{O}(\varepsilon^3)$ curve-$E^{(c)}$ content is $J_{33}=I_{1001111}$ (15 terms involving $E^{(c)}$ at $\mathcal{O}(\varepsilon^3)$), whereas column 34 contains only rational $\mathrm{d}\log$ forms (`d_2_1, d_2_2, omega_0_4`). After substituting all kernel definitions in `supplementary_material.mpl`, column 33 simplifies cleanly to non-zero rational multiples of $\psi_1^{(c)}/\pi$:
  - `dlog2`: $\eta_{3,4}^{(c)}$ coefficient $= -\frac{x^2-2xy+1}{16x(y-1)}$ (exact $x\leftrightarrow 1/x$ invariant), total $\partial_x = -\frac{\psi_1^{(c)}(5x^3y^2-52x^3y-9x^3-6x^2y^3+\cdots+10y)}{96\pi x(x+1)(x-y)(xy-1)}$ (non-zero; at $y=0$, $-\frac{3\psi_1^{(c)}(x^2-8x+1)}{32\pi x(x+1)}$); surviving coefficient of `iter_int([eta_3_4_c, eta_0_c, eta_2_c_over_a, f_3])` is $499/1792$ at pt1 and $659/1872$ at pt2.
  - `dlog1`: $\eta_{3,4}^{(c)}$ coefficient $= -\frac{3(x^2-2xy+1)}{8x(y-1)}$ (exact $x\leftrightarrow 1/x$ invariant; at $y=0$, $\partial_x = -\frac{3\psi_1^{(c)}(3x^2+4x+3)}{16\pi x(x+1)}$; exact ratio $6:1$ vs. `dlog2` on $\eta_{3,4}^{(c)}$, matching $1497/896 = 6\times 499/1792$ and $659/312 = 6\times 659/1872$!).

---

## 5. Twisted-Cohomology Mechanism for Type (I) Failure on the Maximal Cut

Why did `topbox` `dlog2` (Type I) survive to all orders on the maximal cut? Because its Baikov twist is purely $G_{\mathrm{ext}}^\varepsilon B_{\mathrm{full}}^{-1-\varepsilon}$ with no extra factor depending on $(z_8,z_9)$, so $\frac{1}{z_8-t}\frac{\partial_{z_9} B_{\mathrm{full}}}{B_{\mathrm{full}}^{1+\varepsilon}} = -\frac{1}{\varepsilon}\partial_{z_9}(B_{\mathrm{full}}^{-\varepsilon}/(z_8-t))$ is an exact $z_9$-derivative.

In contrast, if an extra twist factor $(z_2+t)^{-\varepsilon}$ is present (e.g., in loop-by-loop Baikov or general twisted cohomology), even a pure Type (I) form fails at $\mathcal{O}(\varepsilon^1)$ on the maximal cut. Consider (explicitly labeled as a **twisted-cohomology example**, not a physical Feynman integral):
$$I(s,t,a;\varepsilon) = \oint_{\gamma_1 \times S^1(z_2 = +\sqrt{P_4(z_1)})} (z_2+t)^{-\varepsilon}\,B(z_1,z_2)^{-1-\varepsilon}\,\frac{1}{z_1-a}\frac{\partial B}{\partial z_2}\,\mathrm{d}z_1\wedge\mathrm{d}z_2, \qquad B(z_1,z_2) = z_2^2 - P_4(z_1).$$
Here $f_{\mathrm{ell}}(z_1)\equiv 0$, $\omega = \mathrm{d}\log(z_1-a)\wedge\mathrm{d}\log B$ has unit residue at $(a,+\sqrt{P_4(a)})$, and $I^{(0)}=0$ (for $a$ outside $\gamma_1$). Yet at $\mathcal{O}(\varepsilon^1)$, taking the residue at $z_2 = +\sqrt{P_4(z_1)}$ exposes the branch cut of $\sqrt{P_4(z_1)}$ inside $\log(t+\sqrt{P_4(z_1)})$, yielding
$$\lim_{t\to\infty}\frac{t^2}{2\pi\mathrm{i}}\,\partial_t I^{(1)}(s,t,a) = 2\int_{r_2}^{r_3}\frac{\sqrt{P_4(z_1)}}{z_1-a}\,\mathrm{d}z_1.$$
At $(s,a)=(1.3,5.0)$, `verify_familyD_maxcut.py` confirms $t^2\partial_t I^{(1)}/(2\pi\mathrm{i}) = -0.5536833, -0.5535867, -0.55358572$ for $t=10^2, 10^3, 10^4$, converging cleanly to the exact elliptic integral $-0.553585710910474$.

---

## 6. Reverse Direction: When Cancellation Persists to All Orders

Our analysis identifies three concrete mechanisms ensuring all-orders algebraic $\mathrm{d}\log$ structure:

1. **Involution / genus-0 quotient cover:** If we remove the involution-breaking factor $(s+t+z)^{-2\varepsilon}$ from `family_D` $J_{36}^{\mathrm{mc}}$, leaving $I_{\mathrm{nodef}}(s;\varepsilon) = \frac{1}{8}\oint_\gamma (4s-sz-z^2)^{-\varepsilon}\frac{2z+s}{\sqrt{P_4(z)}}\mathrm{d}z$, the substitution $w = z^2+sz-2s$ ($\mathrm{d}w = (2z+s)\mathrm{d}z$, $P_4 = w^2-4s^2$, $4s-sz-z^2 = 2s-w$) maps the entire integral to genus 0 to all orders in $\varepsilon$:
   $$I_{\mathrm{nodef},A}(s;\varepsilon) = 0, \qquad I_{\mathrm{nodef},B}(s;\varepsilon) = \frac{\mathrm{i}}{4}(4s)^{-\varepsilon}\,\mathrm{B}\!\left(\tfrac{1}{2}-\varepsilon, \tfrac{1}{2}\right),$$
   whose $\varepsilon$-expansion contains only $\log(4s)$, $\log 2$, and $\zeta(k)$. Verified numerically at $(s,\varepsilon)=(1.3, -0.07)$: $|I_{\mathrm{nodef},B}^{\mathrm{num}} - I_{\mathrm{nodef},B}^{\mathrm{exact}}| = 2.54\times 10^{-28}$ and $|I_{\mathrm{nodef},A}(1.3, +0.07)| = 2.12\times 10^{-48}$.
2. **Exact total derivative with $z$-independent twist on the residue locus (and exact eigenform DE):** For `topbox` `dlog2` (Type I), the maximal-cut integrand is an exact $\partial_{z_9}$-derivative with $z_9$-independent twist $G_{\mathrm{ext}}^\varepsilon B_{\mathrm{full}}(t,z_9)^{-\varepsilon}$ on the residue locus $z_8=t$, forcing $\mathrm{d}I_{\mathrm{dlog2}}^{\mathrm{mc}} = \varepsilon\,\mathrm{d}\log\!\bigl[\frac{st+(t-1)^2}{s(t-1)^2}\bigr]I_{\mathrm{dlog2}}^{\mathrm{mc}}$ identically to all orders in $\varepsilon$ (Section 4.2). Likewise, `topbox` `dlog1` (Type II) satisfies the exact same maximal-cut eigenform differential equation to all orders in $\varepsilon$ (Section 4.2).
3. **IBP reduction to zero or polylogarithmic subsectors:** All `dlog` entries of the sunrise families (`s1m`, `s2m`, `s3m`) in `data/VerifiedExamples.wl` are products of 1-loop massive tadpoles, which evaluate purely to $\Gamma$-function ratios ($\log m_i^2, \zeta(k)$) to all orders in $\varepsilon$.

---

## 7. Scope, Limitations, and Weakest Step

- **Completely unconditional result:** Theorem 1 proves unconditionally (over $\mathbb{C}$, for any finite iteration length $L$, and any algebraic letters $W$) that the **maximal cut** of the real 2-loop 4-point Feynman integral `family_D` `dlog1` ($J_{36}$, Type II) fails to be expressible as algebraic $\mathrm{d}\log$ iterated integrals at $\mathcal{O}(\varepsilon^1)$ above leading order ($\mathcal{O}(\varepsilon^5)$ with $\varepsilon^4$ prefactor).
- **Full uncut `family_D` $J_{36}$ (weakest step):** Our proof that the full uncut $J_{36}^{(4)}$ already fails via $\Delta_{-16} J_{33}^{(3)} = -\frac{\pi^2}{2}(\psi_1+2\psi_2)$ relies on the $s,t\to 0$ boundary identifications ($J_1^{(0)}=1$, $J_2^{(0)}=-2$, $J_{26}^{(0)}=J_{30}^{(0)}=-1$, $J_{33}^{(3)}(0,0)=J_{34}^{(3)}(0,0)=J_{35}^{(2)}(0,0)=0$) established from the soft-$k_1$ region and ODE regularity, and checks the monodromy numerically with RK4 ($\sim 5\times 10^{-9}$ accuracy) rather than via a certified interval-arithmetic ODE enclosure.
- **Full uncut `topbox` `dlog2` / `dlog1`:** The non-$\mathrm{d}\log$ conclusion at $\mathcal{O}(\varepsilon^4)$ uses linear independence of the iterated-integral basis of `arXiv:1806.04981` (specifically that the surviving curve-$E^{(c)}$ term `iter_int([eta_3_4_c, eta_0_c, eta_2_c_over_a, f_3])`, sourced uniquely by $J_{33}^{(3)}$ via the non-zero $\psi_1^{(c)}/\pi$ coupling in col 33, cannot reduce to algebraic $\mathrm{d}\log$ iterated integrals); we did not separately compute the $\mathrm{SL}_2(\mathbb{Z})$ monodromy of $E^{(c)}$ in `topbox`.
- **Open refinement (not claimed):** We have not found a *physical Feynman integral* (as opposed to our twisted-cohomology example in Section 5) that is Type (I) ($f_{\mathrm{ell}}\equiv 0$) and fails strictly *on the maximal cut*; among the checked ancillary families (`s1m, s2m, s3m, dijet, topbox, ttjet`), `topbox` `dlog2` is the only non-trivial Type (I) candidate and it survives to all orders on the maximal cut while failing off-cut.

---

## 8. Reproducibility

All computations run on 1 CPU core (`OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1`) using `<path> (Python 3.10, `sympy`, `mpmath`, `numpy`):

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  <path> submission/PC-014770/verify_familyD_maxcut.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  <path> submission/PC-014770/verify_familyD_uncut.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  <path> submission/PC-014770/verify_topbox_dlog.py
```

Recorded outputs: `data/familyD_maxcut_results.json`, `data/familyD_uncut_results.json`, `data/topbox_results.json`. Bundled inputs: `data/family_D.wl` (from `arXiv:2609.08875`), `data/VerifiedExamples.wl` (from `arXiv:2504.20897`), `data/sources_sha256.txt` (SHA256 checksums of all arXiv tarballs and `arXiv:1806.04981/supplementary_material.mpl`, passed via `--mpl-path`).

---

## 9. Literature Searches and Opened Sources

Web and arXiv searches (through 2026-12-25) covered `arXiv:2609.08875`, `arXiv:2604.25270`, `arXiv:2504.20897` (and its Dec 2026 erratum, PRL 137, 259901), `arXiv:2512.19370`, Chaubey–Sotnikov 2026 follow-ups, and `"dlog" "elliptic" "all orders"` / `"exceptional integrand"`. No prior paper resolving the question posed in `arXiv:2609.08875` lines 1719–1724 was found.

Opened primary sources cited:
1. E. Chaubey and V. Sotnikov, *"How to choose a good rational basis for elliptic Feynman integrals?"*, [arXiv:2609.08875](https://arxiv.org/abs/2609.08875) (LaTeX source, `include/appendix.tex`, `anc/family_D.wl`, `anc/family_TT.wl`).
2. F. Forner, C. C. Mella, C. Nega, L. Tancredi, and F. J. Wagner, *"Integrand Analysis, Leading Singularities and Canonical Bases beyond Polylogarithms"*, *JHEP* 10 (2026) 213, [arXiv:2604.25270](https://arxiv.org/abs/2604.25270) (LaTeX source).
3. E. Chaubey and V. Sotnikov, *"Elliptic leading singularities and canonical integrands"*, *Phys. Rev. Lett.* 135, 101903 (2025), [arXiv:2504.20897](https://arxiv.org/abs/2504.20897) (LaTeX source, `anc/VerifiedExamples.wl`).
4. M. Becchetti, F. Coro, C. Nega, L. Tancredi, and F. J. Wagner, *"Analytic two-loop amplitudes for $q\bar{q}\to\gamma\gamma$ and $gg\to\gamma\gamma$ mediated by a heavy-quark loop"*, *JHEP* 06 (2025) 033, [arXiv:2502.00118](https://arxiv.org/abs/2502.00118) (LaTeX source).
5. L. Adams, E. Chaubey, and S. Weinzierl, *"The planar double box integral for top pair production with a closed top loop to all orders in the dimensional regularisation parameter"*, *Phys. Rev. Lett.* 121, 142001 (2018), [arXiv:1804.11144](https://arxiv.org/abs/1804.11144) (LaTeX source).
6. L. Adams, E. Chaubey, and S. Weinzierl, *"Analytic results for the planar double box integral relevant to top-pair production with a closed top loop"*, *JHEP* 10 (2018) 206, [arXiv:1806.04981](https://arxiv.org/abs/1806.04981) (LaTeX source, `supplementary_material.mpl`).
7. L. L. Yang and Y. Zhang, *"From $\mathrm{d}\log$ to $\mathrm{d}\mathcal{E}$: Canonical Elliptic Integrands and Modular Symbol Letters with Pure eMPLs"*, [arXiv:2512.19370](https://arxiv.org/abs/2512.19370) (abstract page only).
