# PC-007747: Dimensionally Regulated Pure Prescriptive Basis for Planar Two-Loop MHV Amplitudes

## 1. Summary and Main Claim (Exact Scope)

We construct and rigorously verify a **dimensionally regulated ($D = 4 - 2\epsilon$) pure prescriptive basis**, complete with **explicit dual twisted-cohomology cocycles** (and corresponding regularized twisted cycles), **exact canonical $\epsilon$-form differential equations**, **exact extra-dimensional $\mu_{ab}$-insertion identities**, and a **sharp structural obstruction theorem** on local multi-variable residue contours, for the maximal-cut sectors of massless planar two-loop scattering at:

1. **Four points** (`L=2, E=3`, planar double-box `[3,1,3]`, 2 masters),
2. **Five points** (`L=2, E=4`, planar pentabox `[4,1,3]`, 3 masters matching $I_{59}, I_{60}, I_{61}$ of Gehrmann–Henn–Lo Presti [1807.09812]), and
3. **Key five-point subsectors**: pentagon-bubble `(1,1,1,1,0,0,1,1)` ($I_{37}, I_{38}$), one-mass double-box `(1,1,0,1,1,1,1,1)` ($I_{52}, I_{53}$; symmetric partner $I_{54}, I_{55}$), and one-mass double-box `(1,1,1,0,1,1,1,1)` ($I_{56}, I_{57}, I_{58}$; symmetric partner $I_{49}, I_{50}, I_{51}$).

**Main structural result (resolution of local residues vs twisted cycles):**
Purely local multi-variable Cauchy residue contours around 4D maximal-cut points $\mu_{ab} = 0$ (or around any smooth point of the Baikov discriminant $\{\det\mu = 0\}$) **cannot** prescriptively isolate extra-dimensional $\mu$-insertions in $D = 4 - 2\epsilon$:
- First, the Baikov twist $u(\mu) = (\mu_{11}\mu_{22} - \mu_{12}^2)^{-3/2-\epsilon}$ has monodromy $-e^{-2\pi i \epsilon} \neq 1$ around $\{\det\mu = 0\}$ (and still $-1$ at $\epsilon = 0$), so local 3-tori encircling $\{\det\mu = 0\}$ are not closed cycles in twisted homology.
- Second, even after stripping the twist, every local 4D residue at $\mu_{ab} = 0$ annihilates the entire ideal $(\mu_{11}, \mu_{22}, \mu_{12})$ and in particular $\det\mu = \mu_{11}\mu_{22} - \mu_{12}^2$; in our exact 1D reduction of the 5-pt pentabox, $I_{\text{pb}}[\det\mu]$ has **identically zero** residue at all three 4D-cut punctures $\{0, r_+, r_-\}$ and is supported exclusively at the extra-dimensional puncture $z_9 = v_4$ (plus $\infty$).
- **Positive construction:** Non-zero-dimensional **twisted cycles** $\Gamma_J \in H_r^{\text{lf}}(X, \mathcal{L}_\omega^\vee)$ — equivalently explicit $d\log$ **dual twisted cocycles** $\Omega_J \in H^r(X, \nabla_{-\omega})$ under the twisted intersection pairing $\langle \mathcal{I}_K | \Omega_J \rangle_\omega = \delta_{KJ}$ — **do** isolate all 4-pt and 5-pt masters (including $\mu_{11}, \mu_{12}, \det\mu$, and the $D = 6 - 2\epsilon$ scalar pentabox $I_{\text{pb}}^{6-2\epsilon}[1]$) diagonally for all $\epsilon$, yield exact canonical $\epsilon$-form differential equations matching [1807.09812] verbatim, and recover the 4D maximal-cut structure upon restricting cut momenta to 4D.

**Status honesty (`verdict = partial`):** This solves the **maximal-cut (modulo lower-propagator subsectors)** problem at $n=4$ (double-box) and $n=5$ (pentabox + the specified key subsectors, which cover the parity-odd and $\mu$-dependent top topologies of 5-pt planar 2-loop MHV). It does **not** solve all-$n$ planar 2-loop MHV (in particular $n \ge 6$ double-pentagon/hexa-box sectors remain open), nor the full off-shell $61\times 61$ relative twisted cohomology of [1807.09812], nor the full $\mathcal{O}(\epsilon)$-exact amplitude projection.

---

## 2. Reproducibility

All scripts and small public reference extracts (`ref_data/`: `Atilde_W.txt` from `arXiv:1807.09812v1`, extracted top-sector coefficients `ghlp_pentabox_top.json` and `ghlp_subsectors_top.json`, and `two_loop_masters.m` from `arXiv:2610.10672v1`) live inside `submission/PC-007747/` with **zero external `.tmp/` dependencies**.

**Exact reproduction command** (runs in ~3m25s, max 2 CPU cores, <1 GB RAM, Python 3.10 + `sympy` + `mpmath`):
```bash
bash submission/PC-007747/run_all.sh
```

| File | Purpose | Output JSON |
|---|---|---|
| `baikov_intersection.py` | Univariate & recursive multivariate twisted intersection engine + critical-point localization; self-tests on 1D Beta, 2D/3D Dirichlet | (stdout PASS) |
| `01_baikov_derivation.py` | Exact $L$-loop Baikov derivation, Wishart/Gaussian check ($<5.2\times 10^{-51}$), Minkowski Gram factorization, 4-pt split, Tarasov shift | `out_01_baikov.json` |
| `02_four_point_double_box.py` | 4-pt double-box Baikov, $\dim H^2=2$, $d\log$ basis, $C_{2\times 2}$, duals $\Omega_{1,2}$, $\epsilon$-form DE, $\tilde{\mu}_{ab}$ decomp, 4D limit | `out_02_4pt_doublebox.json` |
| `03_five_point_pentabox.py` | 5-pt pentabox Schur-complement 1D reduction, $C_{3\times 3}$, duals, $\mu$-identities, **135/135** exact DE checks vs [1807.09812], obstruction & 4D cut check | `out_03_5pt_pentabox.json` |
| `04_subsectors_and_4d_limit.py` | 5-pt pentagon-bubble `[37,38]` (**5/5** DE), 1-mass double-box `[52,53]` (**5/5** DE), and `[56,57,58]` 4-line arrangement | `out_04_5pt_subsectors.json` |
| `05_symbolic_proofs_and_4d.py` | Fully symbolic proofs for pentabox universal $C$, $\Omega_J$, pure $\mu$-basis $(\mathcal{M}_1,\mathcal{M}_2,\mathcal{M}_3)$, projector, `[37,38]`, and 4-pt = `[52,53]|_{M^2\to 0}` | `out_05_symbolic_proofs.json` |
| `06_1m_dbox_56_57_58.py` | 5-pt `[56,57,58]` exact Matsumoto 4-line $C_{3\times 3}$ (with exact $K_{\rm true}$), dual $d\log$ 2-forms, 50-digit localization cross-check & **5/5** DE vs [1807.09812] at Seeds 3 & 4 | `out_06_1m_dbox_56_58.json` |
| `07_independent_checks.py` | Independent 45-digit Euler period quadrature DE check at finite $\epsilon=1/7$ (5-pt & 4-pt), TRBR check, and `two_loop_masters.m` audit | `out_07_independent_checks.json` |

---

## 3. $L = 2$ Baikov Representation in $D = 4 - 2\epsilon$ and Gaussian Verification

Split loop momenta $\ell_a = \ell_a^\parallel + \ell_a^\perp$ ($a = 1, \dots, L$) into the $d_\parallel = E$-dimensional span of independent external momenta $\{p_1, \dots, p_E\}$ and its orthogonal complement of dimension $d_\perp = D - E$. In Minkowski $(+,-,-,-)$ signature with Euclideanized extra-dimensional inner product $\mu_{ab} = -\ell_a^\perp \cdot \ell_b^\perp$ (positive-definite $\mu \succ 0$), Schur complement factorization gives:
$$G(p_1,\dots,p_E,\ell_1,\dots,\ell_L) = G(p_1,\dots,p_E)\,\det(-\mu_{ab}) \stackrel{L=2}{=} G(p_1,\dots,p_E)\,(\mu_{11}\mu_{22} - \mu_{12}^2).$$

Integrating the angular directions of $\mathbb{R}^{d_\perp}\times \mathbb{R}^{d_\perp}$ yields the Wishart/Baikov measure:
$$d^{d_\perp}\ell_1^\perp\,d^{d_\perp}\ell_2^\perp = \mathcal{C}_{2,d_\perp}\,(\mu_{11}\mu_{22}-\mu_{12}^2)^{\alpha(d_\perp)}\,d\mu_{11}\,d\mu_{22}\,d\mu_{12},$$
$$\alpha(d_\perp) = \frac{d_\perp - 3}{2}, \qquad \mathcal{C}_{2,d_\perp} = \frac{\pi^{d_\perp - 1/2}}{\Gamma(d_\perp/2)\,\Gamma((d_\perp-1)/2)} = \frac{\Omega_{d_\perp-1}\Omega_{d_\perp-2}}{4}.$$
Combining with $d^{E}\ell_a^\parallel = |G(p)|^{-1/2}\prod_i d(\ell_a\cdot p_i)$ gives the general $L$-loop Baikov exponents:
$$\gamma(D, L, E) = \frac{D - L - E - 1}{2}, \qquad \text{ext.\ Gram power} = -\frac{D - E - 1}{2}.$$

| Topology | $L$ | $E$ | $d_\perp$ | $\gamma_{\text{Baikov}}$ | External $G(p)$ power |
|---|---:|---:|---|---|---|
| 1-loop 4-pt box | 1 | 3 | $1 - 2\epsilon$ | $-\frac{1}{2} - \epsilon$ | $+\epsilon$ |
| 1-loop 5-pt pentagon | 1 | 4 | $-2\epsilon$ | $-1 - \epsilon$ | $+\frac{1}{2} + \epsilon$ |
| **2-loop 4-pt double-box** | **2** | **3** | **$1 - 2\epsilon$** | **$-1 - \epsilon$** | **$+\epsilon$** |
| **2-loop 5-pt pentabox** | **2** | **4** | **$-2\epsilon$** | **$-\frac{3}{2} - \epsilon$** | **$+\frac{1}{2} + \epsilon$** |
| 2-loop 6-pt double-pentagon | 2 | 5 | $-1 - 2\epsilon$ | $-2 - \epsilon$ | $+1 + \epsilon$ |

**Gaussian verification (`01_baikov_derivation.py`):**
Using the Schur-complement substitution $\mu_{11} = u > 0$, $\mu_{12} = t \in \mathbb{R}$, $\mu_{22} = v + t^2/u$ ($v > 0$, Jacobian $1$, $\det\mu = uv$), we verify analytically that
$$\mathcal{C}_{2,d_\perp}\int_{\mu\succ 0} d\mu_{11}\,d\mu_{22}\,d\mu_{12}\,(\mu_{11}\mu_{22}-\mu_{12}^2)^{\frac{d_\perp-3}{2}} e^{-a\mu_{11}-b\mu_{22}-2c\mu_{12}} = \frac{\pi^{d_\perp}}{(ab-c^2)^{d_\perp/2}},$$
and confirm the moments $\langle\mu_{11}\rangle = \frac{d_\perp b}{2(ab-c^2)}$, $\langle\mu_{12}\rangle = -\frac{d_\perp c}{2(ab-c^2)}$, $\langle\det\mu\rangle = \frac{d_\perp(d_\perp-1)}{4(ab-c^2)}$ both symbolically and by 50-digit `mpmath` quadrature (relative errors $\le 5.12\times 10^{-51}$ across $d_\perp \in \{2, 3, 3.5, 4, 5\}$). Setting $d_\perp = -2\epsilon$ gives $\alpha(\epsilon) = -\frac{3}{2} - \epsilon$.

**4-point split:** For $E=3$, $p_1, p_2, p_3$ span 3D, so $d_\perp = 1 + (-2\epsilon)$ with $\tilde{\mu}_{ab} = y_a y_b + \mu_{ab}$ ($y_a$ is the 4th 4D component). Hence
$$\det\tilde{\mu} = y_1^2\mu_{22} + y_2^2\mu_{11} - 2y_1y_2\mu_{12} + (\mu_{11}\mu_{22} - \mu_{12}^2),$$
which vanishes identically as $\mu_{ab}\to 0$ (rank $\le 1$).

**Exact Tarasov dimension-shift identity:** Shifting $D \to D + 2$ ($d_\perp \to d_\perp + 2$, $\epsilon \to \epsilon - 1$), all factors of $\pi$ and $|G(p)|$ cancel, giving
$$I^{D}[\det\mu] = \frac{(D-E)(D-E-1)}{4}\,I^{D+2}[1],$$
which specializes to:
- **5-pt ($E=4, D=4-2\epsilon$):** $I_5^{4-2\epsilon}[\mu_{11}\mu_{22}-\mu_{12}^2] = \frac{\epsilon(2\epsilon+1)}{2}\,I_5^{6-2\epsilon}[1]$,
- **4-pt ($E=3, D=4-2\epsilon$):** $I_4^{4-2\epsilon}[\tilde{\mu}_{11}\tilde{\mu}_{22}-\tilde{\mu}_{12}^2] = \frac{\epsilon(2\epsilon-1)}{2}\,I_4^{6-2\epsilon}[1]$.

---

## 4. Four-Point Planar Two-Loop Massless Double-Box (`02_four_point_double_box.py`)

Using $s = (p_1+p_2)^2$, $t = (p_2+p_3)^2$, $z_1 = -k_1^2$, $z_2 = -(k_1+p_1)^2$, $z_3 = -(k_1+p_{12})^2$, $z_4 = -k_2^2$, $z_5 = -(k_2+p_{12})^2$, $z_6 = -(k_2+p_{123})^2$, $z_7 = -(k_1-k_2)^2$, and ISPs $z_8 = -(k_1-p_4)^2$, $z_9 = -(k_2+p_1)^2$ (Jacobian determinant $-1/128$):
$$G_3 = -\frac{st(s+t)}{4}, \qquad B_{\text{db}}(z_8, z_9) = \frac{s}{16}\,z_8 z_9\,Q(z_8, z_9), \qquad Q(z_8, z_9) = z_8 z_9 - s z_8 - s z_9 - st,$$
$$\tilde{\mu}_{11} = \frac{s(t+z_8)^2}{4t(s+t)}, \qquad \tilde{\mu}_{22} = \frac{s(t+z_9)^2}{4t(s+t)}, \qquad \tilde{\mu}_{12} = \frac{st^2 + st(z_8+z_9) - (s+2t)z_8 z_9}{4t(s+t)}, \qquad \det\tilde{\mu} = -\frac{z_8 z_9 Q}{4t(s+t)}.$$

**Cohomology dimension and pure $d\log$ basis:**
The twist $\omega_{\text{red}} = -\epsilon\,d\log(z_8 z_9 Q)$ on $X_{\text{db}} = \mathbb{C}^2 \setminus \{z_8 z_9 Q = 0\}$ has exactly **2** interior non-degenerate critical points $z_8 = z_9 = \frac{3s \pm \sqrt{9s^2+8st}}{4}$, confirming $\dim H^2(X_{\text{db}}, \nabla_\omega) = 2$. Absorbing $(z_8 z_9 Q)^{-1}$ into the forms, the two canonical pure masters (matching Henn [1304.1806] up to basis shear) are manifestly $d\log$:
$$\begin{aligned}
f_1 &= \epsilon^4 s^2 t\,I_{\text{db}}[1] &\longleftrightarrow&\quad \psi_1 = \frac{st}{z_8 z_9 Q}\,dz_8\wedge dz_9 = -d\log\!\left(\frac{z_8}{Q}\right)\wedge d\log\!\left(\frac{z_9}{z_9+t}\right), \\
f_2 &= \epsilon^4 s^2\,I_{\text{db}}[z_8] &\longleftrightarrow&\quad \psi_2 = \frac{s}{z_9 Q}\,dz_8\wedge dz_9 = -d\log Q \wedge d\log\!\left(\frac{z_9-s}{z_9}\right).
\end{aligned}$$
Left–right symmetry $\langle \psi(s z_9) - \psi_2 | \psi_{1,2} \rangle = (0,0)$ holds identically.

**Exact intersection matrix and explicit dual $D$-dim cocycles:**
By exact recursive 2D fibration (and independently cross-checked against Mizera's 2-critical-point localization at $(s,t,\epsilon) = (1,2,1/5), (1,5,3/7), (1,9,2/9)$ with exact zero difference):
$$C_{JK} = \langle \psi_J | \psi_K \rangle_{\omega_{\text{red}}} = \frac{1}{\epsilon^2}\begin{pmatrix} 3 & -1 \\ -1 & 0 \end{pmatrix},$$
giving the explicit dual $D$-dimensional $d\log$ cocycles satisfying $\langle \psi_K | \Omega_J \rangle_{\omega_{\text{red}}} = \delta_{KJ}$ **identically in $s, t, \epsilon$**:
$$\Omega_1 = -\epsilon^2\,\psi_2 = -\frac{\epsilon^2 s}{z_9 Q}\,dz_8\wedge dz_9, \qquad \Omega_2 = -\epsilon^2(\psi_1 + 3\psi_2) = -\frac{\epsilon^2 s(t + 3z_8)}{z_8 z_9 Q}\,dz_8\wedge dz_9.$$

**Canonical $\epsilon$-form differential equation (purely from Baikov intersection numbers):**
Including the full kinematic prefactor $[t(s+t)]^\epsilon$, $\partial_s\vec{f} = A_s\vec{f}$ and $\partial_t\vec{f} = A_t\vec{f}$ satisfy $d\vec{f} = \epsilon(a_s\,d\log s + a_t\,d\log t + a_u\,d\log(s+t))\vec{f}$ with:
$$a_s = \begin{pmatrix}-2 & -2 \\ 0 & -2\end{pmatrix}, \qquad a_t = \begin{pmatrix}-2 & 0 \\ 1 & 1\end{pmatrix}, \qquad a_u = \begin{pmatrix}2 & 2 \\ -1 & -1\end{pmatrix}.$$
Checks: (i) $a_s + a_t + a_u = -2I_2$ (exact $(-s)^{-2\epsilon}$ scaling); (ii) zero-curvature $\partial_t A_s - \partial_s A_t + [A_s, A_t] = 0$ holds symbolically; (iii) **exact entry-by-entry match** to the $M^2 = v_2 \to 0$ limit of the 5-pt 1-mass double-box rows `[52,53]` in `arXiv:1807.09812` `Atilde_W.txt`; (iv) independent 45-digit numerical quadrature of the exact 2D Euler-period integral (reduced via Gauss Beta integral in $z_8$ to a single convergent $[0,1]$ integral in $u=s/z_9$) at finite $\epsilon = 1/7$, $(s,t)=(2.3, 3.7)$ gives relative errors $7.16\times 10^{-26}$ ($s$) and $1.22\times 10^{-27}$ ($t$) (`07_independent_checks.py`).

**Extra-dimensional $\tilde{\mu}_{ab}$ reductions on the 7-cut (proving 4-pt $\tilde{\mu}$ insertions are reducible):**
$$\begin{aligned}
s^2 I_{\text{db}}[\tilde{\mu}_{11}] = s^2 I_{\text{db}}[\tilde{\mu}_{22}] &= \frac{s(\epsilon s + 2\epsilon t - t)}{4t(2\epsilon-1)(s+t)}\,s^2 t I_{\text{db}}[1] + \frac{s(3\epsilon s + 4\epsilon t - t)}{4t(2\epsilon-1)(s+t)}\,s^2 I_{\text{db}}[z_8], \\
s^2 I_{\text{db}}[\tilde{\mu}_{12}] &= -\frac{s^2}{8t(s+t)}\,s^2 t I_{\text{db}}[1] - \frac{s(3s+2t)}{8t(s+t)}\,s^2 I_{\text{db}}[z_8], \\
s\,I_{\text{db}}[\det\tilde{\mu}] &= \frac{\epsilon s\big((3\epsilon-1)s + (2\epsilon-1)t\big)}{8t(2\epsilon-1)^2(s+t)}\,s^2 t I_{\text{db}}[1] + \frac{\epsilon s\big((9\epsilon-3)s + (8\epsilon-3)t\big)}{8t(2\epsilon-1)^2(s+t)}\,s^2 I_{\text{db}}[z_8].
\end{aligned}$$
Thus the 4-pt double-box top sector has no independent $\mu$-master (unlike 5-pt); $\det\tilde{\mu}$ carries an explicit factor of $\epsilon$ and vanishes on all 4D maximal-cut residues (`LS1` at $(z_8,z_9)=(0,0)$ gives $[-1,0,0]$, `LS2` at $(\infty,s)$ gives $[0,-1,0]$, `LS3` at $(-t,0)$ gives $[1,-1,0]$, `LS4` at $(0,-t)$ gives $[1,0,0]$ for $[\psi_1,\psi_2,\psi_{\det\tilde{\mu}}]$).

---

## 5. Five-Point Planar Two-Loop Massless Pentabox (`03`, `05`, `07`)

Following Gehrmann–Henn–Lo Presti [1807.09812] Eq. (8), set $v_i = s_{i,i+1}$, propagators $z_1=-k_1^2$, $z_2=-(k_1+p_1)^2$, $z_3=-(k_1+p_{12})^2$, $z_4=-(k_1+p_{123})^2$, $z_5=-k_2^2$, $z_6=-(k_2+p_{123})^2$, $z_7=-(k_2+p_{1234})^2$, $z_8=-(k_1-k_2)^2$, and ISPs $z_9=-(k_1+p_{1234})^2$, $z_{10}=-(k_2+p_1)^2$, $z_{11}=-(k_2+p_{12})^2$ (Jacobian determinant $+1/512$, and $\Delta_5 = 16 G(p_1,\dots,p_4)$ matches [1807.09812] identically).

### 5.1 Theorem: Exact Schur-Complement 1D Reduction of $H^3(X_{\text{pb}}, \nabla_\omega)$

On the 8-propagator maximal cut $z_1 = \dots = z_8 = 0$:
1. $\mu_{11}$ depends only on $z_9$ and is quadratic with exact discriminant $\Delta_5$:
   $$\mu_{11}(z_9) = \frac{v_1 v_2}{\Delta_5}\big[(v_1+v_2-v_4)z_9^2 + (-v_1v_2 + v_1v_5 + v_2v_3 - v_3v_4 - v_4v_5)z_9 - v_3v_4v_5\big] = \frac{v_1 v_2 (v_1+v_2-v_4)}{\Delta_5}(z_9 - r_+)(z_9 - r_-).$$
2. $\mu_{22}(z_{10}, z_{11})$ factors over $\mathbb{Q}(v_1,\dots,v_5, \sqrt{\Delta_5})$ into two linear factors $b\,x_1 x_2$ (the two conjugate 4D triangle-cut branches of $k_2$), and $\mu_{12}(z_9, x_1, x_2) = \alpha(z_9)x_1 + \beta(z_9)x_2 + \frac{1}{2}z_9$ is bilinear.
3. Hence, at fixed $z_9$, $\det\mu = \mu_{11}\mu_{22} - \mu_{12}^2 = \Delta_{\text{in}}(z_9) + (x - x^*(z_9))^T A_{\text{in}}(z_9)(x - x^*(z_9))$ is a **non-degenerate 2D quadratic** with unique critical point $x^*(z_9)$ ($\dim H^2(F_{z_9}, \nabla_{\omega_{\text{in}}}) = 1$), satisfying:
   $$-\det A_{\text{in}}(z_9) = \frac{1}{4}\,b\mu_{11}(z_9)\,D_q(z_9), \qquad \Delta_{\text{in}}(z_9) = -\frac{z_9^2\,b\mu_{11}(z_9)}{4\,D_q(z_9)}, \qquad D_q(z_9) \equiv b\mu_{11}-4\alpha\beta = c_{dq}\,z_9(z_9 - v_4).$$
4. Integrating out the quadratic 2D fiber $(x_1, x_2)$ with twist $\gamma = -\frac{3}{2} - \epsilon$ yields $(-\det A_{\text{in}})^{-1/2}\,\Delta_{\text{in}}^{-1/2-\epsilon}$. **All half-integer exponents cancel identically**, reducing the entire 3-variable $D = 4 - 2\epsilon$ maximal-cut cohomology (to all orders in $\epsilon$, with zero approximation) to a 1D twisted cohomology on the 5-punctured sphere $X_{1D} = \mathbb{CP}^1 \setminus \{0, r_+, r_-, v_4, \infty\}$:
   $$u_{\text{eff}}(z_9) = \frac{1}{z_9(z_9-r_+)(z_9-r_-)}\,u_{1D}(z_9), \qquad u_{1D}(z_9) = K(v)^{-\epsilon}\left[\frac{z_9(z_9-r_+)(z_9-r_-)}{z_9-v_4}\right]^{-\epsilon},$$
   where $K(v) = \big|\Delta_{\text{in}}(z_9)\big/\frac{z_9(z_9-r_+)(z_9-r_-)}{z_9-v_4}\big|$ is $z_9$-independent. Therefore $\dim H^3(X_{\text{pb}}, \nabla_\omega) = \dim H^1(X_{1D}, \nabla_{\omega_{1D}}) = 5 - 2 = \mathbf{3}$.
5. Any polynomial numerator $P(z_9, x_1, x_2)$ of degree $\le 2$ in $(x_1, x_2)$ reduces exactly via the 2D Gaussian moment rule $\langle 1\rangle = 1$, $\langle \delta x_i\rangle = 0$, $\langle \delta x_i \delta x_j\rangle = \frac{\Delta_{\text{in}}}{2\epsilon-1}(A_{\text{in}}^{-1})_{ij}$; in particular:
   $$[\det\mu] \;\longmapsto\; \frac{2\epsilon+1}{2\epsilon-1}\,\Delta_{\text{in}}(z_9)\,[1] \;\propto\; \frac{2\epsilon+1}{2\epsilon-1}\,\frac{z_9(z_9-r_+)(z_9-r_-)}{z_9-v_4}\,[1].$$
*(Verified directly against full 2-variable recursive twisted intersection numbers in `(x1, x2)` at `z9=1` with exact rational match `-(2459*eps + 2583)/868`, and via 3 independent 4D spinor-helicity kinematic seeds `0, 1, 2`.)*

### 5.2 Universal $d\log$ Basis, Dual $D$-Dim Cocycles, and Pure $\mu$-Basis

The three GHLP [1807.09812] top-sector masters $(I_{59}, I_{60}, I_{61})$ map under the 1D reduction (at all three seeds `0, 1, 2` with $\sqrt{\Delta_5} = |\mathrm{tr}_5| > 0$, $\epsilon^4$ stripped, canonical root ordering $r_\pm = (-B_q \mp \sqrt{\Delta_5})/(2A_q)$, and up to the overall chamber sign of $K_0^{\rm signed}$) to canonical $d\log$ 1-forms with universal integer residues on $(0, r_+, r_-, v_4, \infty)$:
$$I_{59} \to (0, 4, 4, -8, 0), \qquad I_{60} \to (0, -16, 16, 0, 0), \qquad I_{61} \to (-8, 4, 4, 0, 0).$$
*(Note: `sp.solve` does not fix root ordering between arbitrary chambers, and the chamber sign of $K_0^{\rm signed}$ flips to $-1$ at Seed 3; `Seed 4` also swaps $r_+ \leftrightarrow r_-$. All invariant outputs — $C_{\text{GHLP}}$, the $\mu$-insertion identities, and all DE matrices — are strictly unaffected.)*
By exact symbolic computation in `(r_+, r_-, v_4, eps)` (`05_symbolic_proofs_and_4d.py`), their intersection matrix is **universal and kinematic-independent**:
$$C_{\text{GHLP}} = \frac{32}{\epsilon}\begin{pmatrix} 1 & 0 & -1 \\ 0 & -16 & 0 \\ -1 & 0 & -3 \end{pmatrix},$$
and their **explicit dual $D$-dimensional $d\log$ cocycles** ($\langle I_K | \Omega_J \rangle_{\omega_{1D}} = \delta_{KJ}$ for all $r_+, r_-, v_4, \epsilon$) are:
$$\begin{aligned}
\Omega_{59} &= \frac{\epsilon}{16}\,d\log\!\left[\frac{z_9(z_9-r_+)(z_9-r_-)}{(z_9-v_4)^3}\right] \;\equiv\; -\frac{\epsilon}{8}\,d\log(z_9-v_4) \pmod{\nabla_{-\omega_{1D}}}, \\
\Omega_{60} &= \frac{\epsilon}{32}\,d\log\!\left(\frac{z_9-r_+}{z_9-r_-}\right), \\
\Omega_{61} &= \frac{\epsilon}{16}\,d\log\!\left[\frac{z_9(z_9-v_4)}{(z_9-r_+)(z_9-r_-)}\right] \;\equiv\; +\frac{\epsilon}{8}\,d\log(z_9) \pmod{\nabla_{-\omega_{1D}}}.
\end{aligned}$$
Under twisted-de Rham duality, these correspond bijectively to the regularized twisted cycles $\Gamma_{59} \leftrightarrow \mathrm{reg}(S^1_{v_4})$, $\Gamma_{60} \leftrightarrow \frac{1}{2}(\mathrm{reg}(S^1_{r_+}) - \mathrm{reg}(S^1_{r_-}))$, $\Gamma_{61} \leftrightarrow \mathrm{reg}(S^1_0)$ fibered over the 2D Lefschetz thimble in $(x_1, x_2)$.

**Universal extra-dimensional $\mu$-insertion identities on the 8-cut** (verified across Seeds 1, 0, 2 for all $\epsilon$, using $\sqrt{\Delta_5} = |\mathrm{tr}_5| > 0$):
$$\begin{aligned}
\epsilon^4 v_4 \sqrt{\Delta_5}\,I_{\text{pb}}[\mu_{11}] &= -(I_{59} + I_{61}), &
\epsilon^4 v_4 \sqrt{\Delta_5}\,I_{\text{pb}}[\mu_{12}] &= +(I_{59} - I_{61}), \\
\epsilon^4 v_4 \sqrt{\Delta_5}\,I_{\text{pb}}[\mu_{11} - \mu_{12}] &= -2 I_{59}, &
\epsilon^4 v_4 \sqrt{\Delta_5}\,I_{\text{pb}}[\mu_{11} + \mu_{12}] &= -2 I_{61}, \\
\epsilon^3(2\epsilon-1)\sqrt{\Delta_5}\,I_{\text{pb}}[\mu_{11}\mu_{22}-\mu_{12}^2] &= \frac{2\epsilon+1}{4}(-3 I_{59} + I_{61}), &
\epsilon^4(2\epsilon-1)\sqrt{\Delta_5}\,I_{\text{pb}}^{D=6-2\epsilon}[1] &= \frac{1}{2}(-3 I_{59} + I_{61}).
\end{aligned}$$
This exhibits an equivalent **manifestly $\mu$-based pure UT basis**:
$$\mathcal{M}_1 = I_{60} = \epsilon^4 v_1 v_2 v_4 I_{\text{pb}}[z_9], \qquad \mathcal{M}_2 = \frac{I_{61}-I_{59}}{2} = -\frac{\epsilon^4 v_4\sqrt{\Delta_5}}{2} I_{\text{pb}}[\mu_{12}], \qquad \mathcal{M}_3 = \frac{-3 I_{59}+I_{61}}{4} = \frac{\epsilon^4(2\epsilon-1)\sqrt{\Delta_5}}{2} I_{\text{pb}}^{6-2\epsilon}[1],$$
where $\mathcal{M}_3 \equiv \frac{4\,dz_9}{z_9 - v_4} + \nabla_{\omega_{1D}}(2/\epsilon)$ lives purely on the extra-dimensional pole $z_9 = v_4$. Its block-diagonal intersection matrix is $C_{\mathcal{M}} = \frac{1}{\epsilon}\begin{pmatrix}-512 & 0 & 0 \\ 0 & 0 & 16 \\ 0 & 16 & 24\end{pmatrix}$, with dual cocycle $\Omega_{\mathcal{M}_3} = \frac{\epsilon}{4}\,d\log\frac{z_9-v_4}{z_9}$ (zero at $r_\pm$ and $\infty$), yielding the universal projector on any simple-pole form $\phi = \frac{c_0}{z_9} + \frac{c_+}{z_9-r_+} + \frac{c_-}{z_9-r_-} + \frac{c_v}{z_9-v_4}$:
$$\mathrm{coeff}(\mathcal{M}_1) = \frac{c_- - c_+}{32}, \qquad \mathrm{coeff}(\mathcal{M}_2) = -\frac{2c_0 - c_- - c_+}{8}, \qquad \mathrm{coeff}(\mathcal{M}_3) = \frac{c_0 + c_v}{4}.$$

### 5.3 Verification of Canonical $\epsilon$-Form DE and Twisted Riemann Bilinear Relation

- **Exact symbolic DE match vs `arXiv:1807.09812` (`Atilde_W.txt` rows 59–61):** Computing $\langle \nabla_{v_m} I_K | \Omega_J \rangle_{\omega_{1D}}$ via exact dual-number linearization of the full 8-cut Gram matrix across all 5 directions $v_1, \dots, v_5$ and 3 independent rational 4D spinor-helicity points (Seed 1 strict Euclidean `[-3,-9,-24/7,-6,-3/7]`, Seed 0 `[1,1,-5/3,5,-2/3]`, Seed 2 `[-5,-14,69/5,-20,16/5]`) gives **135/135 exact symbolic zeros** for all $\epsilon$ (`out_03_5pt_pentabox.json`).
- **Independent Euler twisted-period DE check (`07_independent_checks.py`):** Bypassing `baikov_intersection.py` completely, we directly integrate the 3 real-interval Euler twisted periods $\Pi_{a,K}(\vec{v};\epsilon) = \int_{p_a}^{p_{a+1}} u_{\text{eff}}(z_9)\,e_K(z_9)\,dz_9$ over $v_4 < r_+ < 0 < r_-$ at generic Euclidean point `v = [-3.1, -8.9, -3.5, -6.1, -0.45]` and finite $\epsilon = 1/7$ to 45 digits using endpoint-subtracted quadrature. Finite-difference derivatives satisfy $\partial_{v_m}\Pi = \epsilon\,\Pi\,(\partial_{v_m}\tilde{A}_{59:61})^T$ with max relative errors **$2.48\times 10^{-21}$ to $3.92\times 10^{-20}$** across all $v_1,\dots,v_5$.
- **Twisted Riemann Bilinear Relation (TRBR):** With the exact symmetric intersection matrix $S_{aa} = \cot(\pi a_a) + \cot(\pi a_{a+1})$, $S_{a,a+1} = -\csc(\pi a_{a+1})$ for $(a_0,a_1,a_2,a_3) = (\epsilon,-\epsilon,-\epsilon,-\epsilon)$, $-\frac{1}{\pi}\Pi(\epsilon)^T S^{-1}\Pi(-\epsilon)$ matches $C_{\text{GHLP}} = \frac{32}{\epsilon}\begin{pmatrix}1&0&-1\\0&-16&0\\-1&0&-3\end{pmatrix}$ to **max error $5.76\times 10^{-29}$**.

---

## 6. Key Five-Point Subsectors (`04`, `05`, `06`)

All three top-type 5-pt subsectors (five including cyclic/reflection partners) are constructed and checked verbatim against `arXiv:1807.09812` `Atilde_W.txt`:

1. **Pentagon-bubble `(1,1,1,1,0,0,1,1)` ($I_{37}, I_{38}$; 2 masters, parity-odd $\sqrt{\Delta_5}$):**
   Integrating out the 1-loop massless bubble yields $(-z_9)^{-1-\epsilon}$, giving the 1D twist $u_{\text{pbub}}(z_9) = [z_9(z_9-r_+)(z_9-r_-)]^{-1-\epsilon}$ on $\mathbb{CP}^1\setminus\{0,r_+,r_-,\infty\}$ ($\dim H^1 = 2$). Symbolically for all $(r_+, r_-, \epsilon)$: $C = \mathrm{diag}\!\left(-\frac{3}{2\epsilon}, -\frac{2}{\epsilon}\right)$, universal residues $I_{37}\to(1,-\frac{1}{2},-\frac{1}{2},0)$ and $I_{38}\to(0,1,-1,0)$, exact extra-dim identity $\epsilon^3\sqrt{\Delta_5}\,I_{\text{pbub}}[\mu_{11}] = \frac{2}{3}I_{37}$ (zero $I_{38}$), and **5/5 exact symbolic DE match** against `Atilde_W.txt` rows 37–38 at generic Seed 3 (`v = [-7, -5, 175/11, -21, 210/11]`, `tr5 = 945/11`).
2. **One-mass double-box `(1,1,0,1,1,1,1,1)` ($I_{52}, I_{53}$; symmetric partner $I_{54}, I_{55}$; 2 masters, no $\sqrt{\Delta_5}$):**
   2D Baikov twist on $(z_9, z_{10})$ with $\gamma = -1-\epsilon$ gives $\dim H^2 = 2$, $C = \frac{1}{\epsilon^2}\begin{pmatrix}3&-1\\-1&0\end{pmatrix}$ (identical to 4-pt double-box), **5/5 exact symbolic DE match** against `Atilde_W.txt` rows 52–53 at Seed 3, and exact reduction to the 4-pt double-box DE as $M^2 = v_2 \to 0$.
3. **One-mass double-box `(1,1,1,0,1,1,1,1)` ($I_{56}, I_{57}, I_{58}$; symmetric partner $I_{49}, I_{50}, I_{51}$; 3 masters, parity-odd $\sqrt{\Delta_5}$):**
   Exact Schur-complement integration of the quadratic 2D fiber $(z_{10}, z_{11})$ reduces the 4-ISP 7-cut (all orders in $\epsilon$, for **generic** kinematics where the four lines are in general position; note Seed 1 is non-generic since $L_1 = 7z_9-3 \parallel L_0 = z_9$) to a **$\mathbb{Q}$-rational 4-line hyperplane arrangement** in $(z_4, z_9)$ with twist $u_{\text{eff}}(z_4, z_9) = [L_0 L_1 L_2]^{-1-\epsilon} L_3^{+\epsilon}$ ($\dim H^2 = 1 - 4 + 6 = 3$; 3 interior critical points computed to 50 digits). Including the exact rescaling-invariant Baikov prefactor $K_{\rm true} = \bigl(|G_p|\sqrt{|c_A c_\Delta|}\bigr)^{-1}$ (where $\det A_{\rm in} = c_A L_0L_1L_2L_3$ and $\Delta_{\rm in} = c_\Delta L_0L_1L_2/L_3$; omitting $K_{\rm true}$ leaks the kinematic-dependent factor $64/K_{\rm true}$, namely $7/11$ at Seed 3 and $2/365$ at Seed 4), all three GHLP masters decompose into $d\log L_i \wedge d\log L_j$ 2-forms with universal $\pm 64$ coefficients for $I_{56} = \mp 64\,(d\log L_0\wedge d\log L_1 - d\log L_0\wedge d\log L_2 + d\log L_1\wedge d\log L_2)$ and $I_{57} = \pm 64\,d\log L_1\wedge d\log L_2$ (while $I_{58}$'s coefficients depend on kinematics). Matsumoto's 4-line formula (cross-checked 9/9 against recursive fibration at generic exponents and against 50-digit localization to $4.79\times 10^{-46}$ at Seed 3 and $9.31\times 10^{-45}$ at Seed 4) gives the genuinely kinematic-independent block-diagonal matrix
   $$C_{56:58} = \left(\frac{64}{\epsilon}\right)^2\begin{pmatrix}3 & -1 & 0 \\ -1 & 0 & 0 \\ 0 & 0 & -\frac{1}{16}\end{pmatrix} = \frac{1}{\epsilon^2}\begin{pmatrix}12288 & -4096 & 0 \\ -4096 & 0 & 0 \\ 0 & 0 & -256\end{pmatrix},$$
   explicit dual $d\log$ 2-forms ($\Omega_{56} = \mp\frac{\epsilon^2}{64}d\log L_1\wedge d\log L_2$, etc.), and **5/5 (45/45 entries) DE match** against `Atilde_W.txt` rows 56–58 at **both** Seed 3 ($K_{\rm true}=704/7$, errors $3.47\times 10^{-49}$–$6.09\times 10^{-49}$) and Seed 4 (`v = [1, 7, 17, 2, 12/5]`, `tr5 = 438/5`, $K_{\rm true}=11680$, errors $1.78\times 10^{-48}$–$4.42\times 10^{-47}$).

---

## 7. Obstruction Theorem for Local Multi-Variable Residues and 4D Limit vs `arXiv:2610.10672`

**Theorem (Necessity of Twisted Cycles for $\mu$-Insertions in $D = 4 - 2\epsilon$):**
Consider the 5-pt pentabox 8-propagator maximal cut in $D = 4 - 2\epsilon$ with Baikov measure $d\mu_{11}\,d\mu_{22}\,d\mu_{12}\,(\det\mu)^{-3/2-\epsilon}$ (equivalently $dz_9\,dz_{10}\,dz_{11}\,[\det\mu(z)]^{-3/2-\epsilon}$).
1. **Non-closedness of local 3-tori:** Around any smooth point of the discriminant divisor $D_0 = \{\det\mu = 0\}$ (and around $\infty$, where the 1D reduced exponent is $+1+2\epsilon$), the twist acquires monodromy $e^{2\pi i(-3/2-\epsilon)} = -e^{-2\pi i\epsilon} \neq 1$ for generic $\epsilon$ (and $-1 \neq 1$ even at $\epsilon = 0$!). Hence no local Cauchy torus encircling $D_0$ defines a closed cycle in twisted homology $H_3(X_{\text{pb}}, \mathcal{L}_\omega^\vee)$.
2. **Identical vanishing on $\mu$-insertions:** Solving $\mu_{11} = \mu_{22} = \mu_{12} = 0$ gives exactly **4** discrete 4D maximal-cut points (`sol 1..4`, matching the 4 contours of Bourjaily `2610.10672` `[4,1,3]`). Every **simple-pole (unitarity-cut)** local 4D residue at these 4 points (after stripping the twist) annihilates $\mu_{11}$, $\mu_{22}$, $\mu_{12}$, and $\det\mu$ identically. *(Higher-order-pole derivative residues can extract derivatives of $\det\mu$ after stripping the twist, though they remain obstructed by item 1 because the Baikov twist $(\det\mu)^{-3/2-\epsilon}$ has monodromy $-e^{-2\pi i\epsilon} \neq 1$, still $-1$ at $\epsilon = 0$.)* Even in our reduced 1D cohomology $H^1(X_{1D}, \nabla_{\omega_{1D}})$, `I_pb[det_mu]` has residues `(0, 0, 0)` at all three 4D-cut punctures $\{0, r_+, r_-\}$ and non-zero residue only at the extra-dimensional puncture $z_9 = v_4$ (and $\infty$).
3. **Subtlety comparing to GHLP's ISP form vs $\mu$-form:** In GHLP's 4D-ISP presentation (`pentabox_basis2.txt`), $I_{59}$ and $I_{61}$ differ from $-\frac{1}{2}\epsilon^4 v_4\sqrt{\Delta_5}(\mu_{11}\mp\mu_{12})$ by exact $D$-dimensional IBP coboundaries $\nabla_{+\omega}\xi$, which produce non-zero 4D cut values on `sol 1..4` (with `sol 2` and `sol 3` degenerate at all 3 seeds, rank 3 out of 4!). Naive 4D residues do not respect $\nabla_{+\omega}$ and cannot isolate the genuine $\mu$-master $\mathcal{M}_3 \propto \epsilon^4(2\epsilon-1)\sqrt{\Delta_5}\,I_{\text{pb}}^{6-2\epsilon}[1]$, whereas the twisted pairing $\langle \cdot | \Omega_J \rangle_\omega$ respects $\nabla_{+\omega}$ identically and separates all 3 masters with diagonal $\delta_{KJ}$.

**Comparison with Bourjaily `arXiv:2610.10672` (`two_loop_masters.m`):**
Direct parsing of the ancillary `stored\`masterNumeratorDataC` confirms zero occurrences of $\mu_{11}, \mu_{22}, \mu_{12}$ and shows **8** strictly 4D masters for `[3,1,3]` (`{1,1,0,1,1,0}`, 4-pt double-box, separating IR regions) and **4** strictly 4D masters for `[4,1,3]` (`{1,1,1,0,1,1,0}`, 5-pt pentabox, corresponding to the 4 discrete 4D cut solutions $\mu_{ab}=0$). In the $\epsilon \to 0$ / $\mu_{ab} \to 0$ limit, our 4-pt leading $1/\epsilon^2$ intersection matrix $\lim_{\epsilon\to 0}\epsilon^2 C = \begin{pmatrix}3&-1\\-1&0\end{pmatrix}$ and 4D residues `LS1..LS4` recover the 2 independent 4D double-box maximal-cut leading singularities (with `det(mu_tilde)` vanishing on all 4), and our 5-pt parity-even master $I_{60} \leftrightarrow \Omega_{60} = \frac{\epsilon}{32}d\log\frac{z_9-r_+}{z_9-r_-}$ directly selects the antisymmetric combination of the two 4D pentagon-cut roots $r_\pm$ (verified by direct $\epsilon = 10^{-5}$ period check `max |eps*Pi - exp| = 7.21e-4`), while the genuine extra-dimensional $\mu$-combinations ($\mathcal{M}_2, \mathcal{M}_3$) require the twisted cycle at $z_9 = v_4$.

---

## 8. Closest Prior Result and Literature Search

- **Closest prior results:**
  - **Bourjaily (`arXiv:2610.10672`, 2026-10-07; follow-up `arXiv:2611.35087`, *Complete Prescriptivity: Matching Every Cut of sYM*, 2026-11-25):** Prescriptive pure maximal-weight two-loop master integrands separating IR regions, strictly in **4D** (momentum twistors, no $\mu_{ab}$ or $D=4-2\epsilon$ dual contours).
  - **Carrôlo, Chicherin, Henn, Yang, Zhang (`arXiv:2602.02783`, *JHEP* 2026):** 4D prescriptive integrands subsequently IBP-reduced to $D=4-2\epsilon$ canonical masters; poses the $D$-dim pure prescriptive dual-basis problem.
  - **Zhu, He, Han (`arXiv:2606.28052`, 2026-06 / 2026-09):** Möbius-inversion cut-sum reconstruction of $D$-dim planar integrands; not a dual basis of pure masters.
  - **Gehrmann, Henn, Lo Presti (`arXiv:1511.05409`, `arXiv:1807.09812`):** Canonical 61-master $D=4-2\epsilon$ planar 5-pt basis (`pentabox_basis2.txt`, `Atilde_W.txt`); constructed via integrand $d\log$ analysis + IBP reduction, without dual $D$-dim Baikov unitarity contours.
  - **Mastrolia–Mizera (`arXiv:1810.03818`), Frellesvig et al. (`arXiv:1901.11510`, `arXiv:1907.02000`, `arXiv:2008.04823`), Mizera (`arXiv:1711.00469`), Caron-Huot–Pokraka (`arXiv:2104.06898`), Fontana–Peraro (`arXiv:2304.14336`), Duhr–Porkert–Semper–Stawinski (`arXiv:2408.04904`, *Self-duality from twisted cohomology*), Henn (`arXiv:1304.1806`):** Twisted-cohomology intersection-number foundations, dual Feynman integrals, and self-duality (general formalism; not specialized to a prescriptive 4D-limit-matching planar 2-loop MHV basis with the Schur-complement 1D pentabox reduction and `2610.10672` comparison proved here).
- **Searches performed (through Dec 25, 2026):** Web searches for `"prescriptive" "dimensionally regulated" "two-loop" "Baikov"`, `"two-loop" "pentabox" "intersection numbers" "prescriptive"`; InspireHEP API queries covering `2024->2026`, `refersto:` citations of `2602.02783` (all 20 hits inspected), `2610.10672` (`2611.35087`), and `2606.28052` (`2608.19720`), plus arXiv abstracts/HTML of `2408.04904`, `2611.35087`, `2612.39333` (*All two-loop six-point massless integrals*, Dec 23 2026), `2612.17069`, and `2603.03649`. None constructs a $D=4-2\epsilon$ pure prescriptive dual basis for planar two-loop MHV amplitudes.

---

## 9. Weakest Step and What Remains Open

**Weakest step:**
1. In the 5-pt pentabox (`03_five_point_pentabox.py`), the exact mapping of GHLP's $(I_{59}, I_{60}, I_{61})$ to the universal 1D $d\log$ forms $(0,4,4,-8,0)$, $(0,-16,16,0,0)$, $(-8,4,4,0,0)$, the $\mu$-insertion identities, and the 45-entry DE match against `Atilde_W.txt` were proved **at 3 independent generic rational 4D spinor-helicity points** (Seeds 0, 1, 2; all orders in $\epsilon$ symbolically; independently confirmed at Seeds 3 and 4 by `verify-011333`), while the universal 1D intersection matrix $C_{\text{GHLP}}$, dual cocycles, pure $\mu$-basis projector, and `[37,38]` identities were proved **fully symbolically** for all $(r_+, r_-, v_4, \epsilon)$ (and all 4-pt double-box results fully symbolically in $(s, t, \epsilon)$). A 5-variable rational-function proof of the pentabox $I_{59}, I_{61}$ normalization (replacing the kinematic seeds) would close that minor symbolic gap; similarly `[56,57,58]`'s DE check used 50-digit critical-point localization at 2 generic rational points (Seeds 3 & 4) rather than symbolic $\epsilon$-dependent fibration (because $L_1\cap L_3$ hits a fake codimension-1 resonance $a_1+a_3 = 0$ in the $z_4$-first fibration).
2. We did **not** build an explicit momentum-twistor-to-Baikov change-of-basis dictionary between Bourjaily's 8 `[3,1,3]` (4-pt) / 4 `[4,1,3]` (5-pt) IR-separating numerators and the $D=4-2\epsilon$ masters; our 4D limit comparison operates at the level of the 4D maximal-cut solutions $\mu_{ab} = 0$ and leading $1/\epsilon^r$ residues.

**Still open:**
1. **Off-shell / full relative twisted cohomology (subsector-free duals):** Upgrading our maximal-cut dual cocycles $\Omega_J$ to the full $61\times 61$ relative dual basis of [1807.09812] (Caron-Huot–Pokraka [2104.06898] style) so that lower-propagator subsectors are also separated diagonally without IBPs, including all remaining 5-pt subsectors (`39..48`, `16..35`, `6..15`, `1..5`).
2. **Full amplitude projection:** Contracting the full $D$-dimensional dual basis with an $\mathcal{O}(\epsilon)$-exact 5-gluon two-loop MHV integrand (e.g. from `2606.28052`) and verifying exact agreement with the integrated 5-gluon MHV amplitude.
3. **Higher multiplicity ($n \ge 6$):** Planar two-loop 6-point double-pentagon (`[4,0,4]`, `[4,1,4]`), hexa-box, and higher-point elliptic/rigid subsectors ($n \ge 8$) in $D = 4 - 2\epsilon$ (note `arXiv:2612.39333` supplies 6-pt pure integrals/symbols as of Dec 2026, not dual $D$-dim contours).
