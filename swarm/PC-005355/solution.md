# Physical Reality versus Truncation Artifact of the Three-Flavor Anomalous Fixed Point $A^3_{1*}$ (PC-005355)

## Executive Summary

We test whether the three-flavor anomalous fixed point $A^3_{1*}$ reported by Fejős and Hatsuda (*Phys. Rev. D* **110**, 016021 (2024), `arXiv:2404.00554v3`) — claimed to have a single relevant direction with complex-conjugate stability eigenvalues (`RD = 1*`) in the $d=3$, $\mathcal{O}(\Phi^6)$ local potential approximation (LPA) — survives as a physical critical fixed point beyond that truncation.

Our calculations establish three main findings within the polynomial derivative-expansion hierarchy of the $d=3$ $SU(3)_L \times SU(3)_R$ matrix model:

1. **Failure of single-relevant-direction criticality already in $\mathcal{O}(\Phi^6)$ LPA.** Reproducing Table V of `2404.00554v3` identically (exact symbolic match against the bundled Supplemental Material `Nf_3.nb`, 50-digit `mpmath` residual $3.20\times 10^{-49}$), we confirm that the 5D Schur-complement stability matrix obtained after eliminating the four perturbatively marginal couplings $(\bar\lambda_1, \bar\lambda_2, \bar a_2, \bar g_3)$ gives `RD_red = 1` with four complex eigenvalues: $-1.07931$, $2.18885 \pm 1.49456i$, $12.72112 \pm 2.36346i$. However, the **true full 9D stability Jacobian** $\omega_{ij} = \partial\beta_i / \partial\bar g_j$ has **three relevant directions (`RD_full = 3`, six complex eigenvalues)**: $-0.953481$ and the complex-conjugate spiral-relevant pair **$-0.367498 \pm 4.890169i$**. Although all four eigenvalues of $J_{mm}$ are positive ($[2.427, 9.599, 11.930, 14.716]$, $\kappa(J_{mm}) = 8.495$), strong off-diagonal relevant–marginal mixing ($\|J_{\rm red} - J_{rr}\|_F = 30.804$) invalidates Papenbrock–Wetterich adiabatic elimination. Direct `RK45` integration of the 9D RG flow verifies outward IR spiraling with period $\Delta\tau = 1.284861$ and amplitude growth $2.571183$ over two periods (linear prediction $2.571183$, relative error $1.80\times 10^{-7}$), and shows that perturbations initialized on the 5D adiabatic "irrelevant" surface still grow by two orders of magnitude over $\tau \in [0, 12]$.
2. **Large, strongly irrep-split anomalous dimensions under wave-function renormalization (LPA').** Because $I_{\det} = \det\Phi^\dagger + \det\Phi$ is cubic for $N_f = 3$, the anomalous dimension $\eta_0$ is strictly nonzero already at $\Phi = 0$: $\eta_0 = \frac{2}{3\pi^2} \frac{\bar a^2}{(1+\bar m^2)^4}$ (exact $C_3 = 4$, verified for all 18 modes and via smooth-step limit of the Litim kernel). At $A^3_{1*}$ in $\mathcal{O}(\Phi^6)$ Litim LPA' ($\Phi = 0$), **$\eta_0 = 0.120794$** (50-digit residual $1.18\times 10^{-49}$), an order of magnitude larger than the $\mathcal{O}(10^{-2})$ assumed in Footnote 1 of `2404.00554v3`. Evaluating $\eta_\alpha$ at the nontrivial potential minimum $\Phi_0 = \sigma_0 T_0$ ($\sigma_0 = 0.77983$, $m_{\pi_8}^2 = 0$) reveals severe irrep splitting — $\eta_{s_0} = 0.59361$, $\eta_{p_0} = 0.32309$, $\eta_{s_8} = 0.18966$, $\eta_{p_8} = 0.03299$, $\bar\eta_{\rm avg} = 0.14988$ — and an $\mathcal{O}(1)$ cubic anomalous kinetic coupling $Z_{\det}$ ($\partial_\sigma \eta_r|_0 = (-0.81564, +0.81564, +0.40782, -0.40782)$ for $(s_0, p_0, s_8, p_8)$, exact group-theory ratio $-2.000000$, giving $\delta Z_{s_0} \sim +0.636$ at $\sigma_0$). Single-$Z_k$ Litim LPA' ($\Phi=0$), exponential `exp` LPA', and $\sigma_0$ conventions `p8` and `avg` retain a bounded `RD_full = 3`, `cx = 6` fixed point, while $\sigma_0$ conventions `s0`, `p0`, and `s8` fail to continue to $\xi = 1$.
3. **Destruction of $A^3_{1*}$ at $\mathcal{O}(\Phi^8)$ and $\mathcal{O}(\Phi^{10})$ and sensitivity to regulator shape.** Extending the exact Wetterich flow to $\mathcal{O}(\Phi^8)$ (16 couplings, 477 loop terms) and $\mathcal{O}(\Phi^{10})$ (27 couplings, 1914 loop terms), we prove that $A^3_{1*}$ disappears via a **saddle-node annihilation at $s_c \ll 1$** well before the physical truncation ($s=1$): in $\mathcal{O}(\Phi^8)$ LPA it merges with $\mathrm{FP}_8$ (the only other bounded anomalous $\mathcal{O}(\Phi^6)$ FP) at $s_c = 0.055321$ ($\Delta s_c = 6.98\times 10^{-8}$, $\|g_{\max}(A^3_{1*}) - g_{\max}(\mathrm{FP}_8)\| = 0.00934$, real eigenvalue $\to +0.0007 / +0.0032$), driven specifically by the degree-8 operators (degree-7 alone reaches $s = 1$). The same closed arch occurs in $\mathcal{O}(\Phi^8)$ LPA' ($s_c = 0.04060$) and $\mathcal{O}(\Phi^{10})$ LPA' ($s_c = 0.07848$), while $\mathcal{O}(\Phi^{10})$ LPA also fails ($s_{\max} = 0.10028$). Direct 400-start searches at $\mathcal{O}(\Phi^8)$ find no fixed point within $\ell_2$ distance $3.05$ (LPA) or $3.51$ (LPA') of $A^3_{1*}$ and no bounded 1-RD or 3-RD anomalous fixed point. Smooth-regulator checks at $\mathcal{O}(\Phi^6)$ (verified against `scipy.integrate.quad` to $1.44\times 10^{-14}$; `res(n=500) <= 7.5e-14`) show that $A^3_{1*}$ survives with `RD_full = 3, cx = 6` in both LPA and LPA' ($\Phi=0$) for the exponential regulators `exp` ($\eta_0 = 0.10096$) and `exp_pow2` (continued from `exp`, $\eta_0 = 0.17022$), while failing via saddle-node folds under both algebraic regulators `alg` ($1/q^2$) and `alg2` ($1/q^4$) in both LPA and LPA'.

**Conclusion:** Within the tested $d=3$ polynomial derivative-expansion hierarchy (through $\mathcal{O}(\Phi^{10})$, single-$Z_k$ LPA' at $\Phi=0$ and $\Phi=\sigma_0 T_0$, and five regulators), $A^3_{1*}$ is **not** a single-relevant-direction critical fixed point (it already has `RD_full = 3` in $\mathcal{O}(\Phi^6)$ LPA) and does **not** survive higher-order polynomial truncations ($\mathcal{O}(\Phi^8)$, $\mathcal{O}(\Phi^{10})$) or algebraic-regulator continuation (`alg`, `alg2`), while its bounded complex-spectrum `RD_full = 3` nature at $\mathcal{O}(\Phi^6)$ is robust across Litim, `exp`, and `exp_pow2` regulators (both LPA and LPA' at $\Phi=0$). A full non-polynomial 4-invariant potential $\mathcal{V}_k(I_1, I_2, I_3, I_{\det})$ coupled to full field-dependent $\mathcal{O}(\partial^2)$ (and higher-derivative $\mathcal{O}(\partial^4)$) flows remains open.

---

## 1. Model, Conventions, and Exact Wetterich Derivation

Following `arXiv:2404.00554v3` (Sec. II and Appendix A), the order parameter is a $3\times 3$ complex matrix $\Phi = (s_a + i\pi_a) T_a$ with $U(3)$ generators normalized by $\mathrm{Tr}(T_a T_b) = \delta_{ab}/2$. Equivalently, writing $\Phi_{jk} = (u_{jk} + i v_{jk})/\sqrt{2}$ defines an orthogonal transformation of the 18 real components $(s_0,\dots,s_8,\pi_0,\dots,\pi_8)$ with unit Jacobian and $I_1 = \mathrm{Tr}(\Phi^\dagger\Phi) = \frac{1}{2}\sum_{jk}(u_{jk}^2 + v_{jk}^2)$.

By singular-value decomposition $\Phi = U_L \mathrm{diag}(\sigma_1,\sigma_2,\sigma_3) U_R^\dagger$ ($\sigma_i \ge 0$, $\det(U_L U_R^\dagger) = e^{i\theta}$), the ring of parity-even $SU(3)_L \times SU(3)_R$-invariant local polynomials is freely generated by four algebraically independent invariants:
$$I_1 = \mathrm{Tr}(H), \qquad I_2 = \mathrm{Tr}(H - I_1/3)^2, \qquad I_3 = \mathrm{Tr}(H - I_1/3)^3, \qquad I_{\det} = \det\Phi^\dagger + \det\Phi,$$
where $H = \Phi^\dagger\Phi$. Because $\det H = \frac{1}{4}(I_{\det}^2 + \tilde I_{\det}^2) \ge \frac{1}{4} I_{\det}^2$ involves the free angle $\theta$, there are no polynomial syzygies among $(I_1, I_2, I_3, I_{\det})$, giving Hilbert series
$$H(t) = \frac{1}{(1-t^2)(1-t^3)(1-t^4)(1-t^6)} = 1 + t^2 + t^3 + 2t^4 + t^5 + 4t^6 + 2t^7 + 5t^8 + 4t^9 + 7t^{10} + \cdots.$$
The cumulative counts of non-constant couplings are therefore **9** at $\mathcal{O}(\Phi^6)$, **16** at $\mathcal{O}(\Phi^8)$, and **27** at $\mathcal{O}(\Phi^{10})$:
- $\mathcal{O}(\Phi^{\le 6})$ (9): $I_1$ ($m^2$), $I_1^2$ ($g_1$), $I_2$ ($g_2$), $I_{\det}$ ($a$), $I_1 I_{\det}$ ($b$), $I_1^3$ ($\lambda_1$), $I_1 I_2$ ($\lambda_2$), $I_{\det}^2$ ($a_2$), $I_3$ ($g_3$).
- $\mathcal{O}(\Phi^{7,8})$ (+7 = 16): $I_1^2 I_{\det}$, $I_2 I_{\det}$; $I_1^4$, $I_1^2 I_2$, $I_2^2$, $I_1 I_3$, $I_1 I_{\det}^2$.
- $\mathcal{O}(\Phi^{9,10})$ (+11 = 27): $I_1^3 I_{\det}$, $I_1 I_2 I_{\det}$, $I_3 I_{\det}$, $I_{\det}^3$; $I_1^5$, $I_1^3 I_2$, $I_1 I_2^2$, $I_1^2 I_3$, $I_2 I_3$, $I_1^2 I_{\det}^2$, $I_2 I_{\det}^2$.

With $Z_k \mathrm{Tr}[\partial_i \Phi^\dagger \partial_i \Phi]$, anomalous dimension $\eta = -k\partial_k \ln Z_k$, and dimensionless couplings $\bar c_n = c_n Z_k^{-n/2} k^{n/2 - 3}$, the $d=3$ Wetterich equation with regulator $R_k(q) = Z_k k^2 r(q^2/k^2)$ yields
$$k\partial_k \bar{\mathcal{V}}_k = -3\bar{\mathcal{V}}_k + \frac{1+\eta}{2}\bar\Phi \cdot \frac{\partial \bar{\mathcal{V}}_k}{\partial \bar\Phi} + \frac{1}{6\pi^2} \sum_{k=1}^{D} (-1)^k L_k(\bar m^2;\eta)\, \mathrm{tr}\!\left(\delta\bar M^k\right) + \text{const.},$$
where $\delta\bar M = \bar{\mathcal{V}}_k'' - \bar m^2 \mathbb{1}_{18}$ and the threshold function (normalized to Litim $r(y) = (1-y)\Theta(1-y)$) is
$$L_k(\bar m^2;\eta) = \frac{3}{4} \int_0^\infty y^{1/2}\,\frac{(2-\eta)r(y) - 2y r'(y)}{(y + r(y) + \bar m^2)^{k+1}}\,dy \xrightarrow{\text{Litim}} \frac{1 - \eta/5}{(1 + \bar m^2)^{k+1}}.$$
For a degree-$n$ coupling $\bar c_n$, the tree-level term in $\beta_{c_n} = k\partial_k \bar c_n$ is $(n/2 - 3 + n\eta/2)\bar c_n$. Notice in particular that all four $\mathcal{O}(\Phi^6)$ couplings acquire a positive linear term $+3\eta\bar c_6$ when $\eta > 0$.

### Exact Algorithmic Derivation and Verification (`derive_nf3_fast.py`)

Evaluating on the complex diagonal background $\Phi_{\rm bg} = \mathrm{diag}(x_1 + i y_1, x_2, x_3)$ keeps all four invariants algebraically independent (turning on $y_1 \neq 0$ removes the real-diagonal syzygy $\frac{1}{4}I_{\det}^2 = \det H = \frac{1}{27}I_1^3 - \frac{1}{6}I_1 I_2 + \frac{1}{3}I_3$) and block-diagonalizes the $18\times 18$ Hessian into one $6\times 6$ diagonal block and three $4\times 4$ off-diagonal blocks. Using exact rational hyper-dual numbers (`fractions.Fraction`) at integer sample points plus **3 extra verification points per degree**:
- $\mathcal{O}(\Phi^6)$ (103 loop terms): exact invariance residual $= 0$ on all 3 extra points; **exact symbolic identity** `sympy.cancel(beta - beta_Nf3_nb) == 0` for all 9 beta functions against `data/Nf_3.nb` from `2404.00554v3`. (Note: while auditing `frg_2404.py` across $N_f$, we also noticed a typographical error `-M2` instead of `-2*M2` in `Nf_5.nb`, unrelated to `Nf_3.nb`.)
- $\mathcal{O}(\Phi^8)$ (477 loop terms): exact invariance residual $= 0$ on all 3 extra points; exact truncation reduction $\mathcal{O}(\Phi^8)|_{C_7,C_8=0} \equiv \mathcal{O}(\Phi^6)$.
- $\mathcal{O}(\Phi^{10})$ (1914 loop terms): exact invariance residual $= 0$ on all 3 extra points; exact truncation reduction $\mathcal{O}(\Phi^{10})|_{C_9,C_{10}=0} \equiv \mathcal{O}(\Phi^8)$.

Global boundedness-from-below of the highest homogeneous term $\mathcal{V}_D(\Phi)$ follows exactly from SVD: since $I_1, I_2, I_3$ depend only on $\sigma_i^2$ and $I_{\det} = 2\sigma_1\sigma_2\sigma_3\cos\theta$ reaches its extrema at $\cos\theta = \pm 1$, minimizing $\mathcal{V}_D$ over all $\Phi\in\mathbb{C}^{3\times 3}\setminus\{0\}$ reduces to minimizing over real diagonal matrices $(r_1, r_2, r_3) \in S^2$ ($I_1 = 1$), evaluated on an $80\times 40$ grid followed by Nelder–Mead polishing (`xatol = fatol = 1e-12`).

---

## 2. Exact $\mathcal{O}(\Phi^6)$ LPA Audit: 5D Schur Complement vs Full 9D Stability

A 1000-start Newton search in 9D (modulo the exact $\mathbb{Z}_2$ parity $(a,b)\to(-a,-b)$ and collapsing the 4D Gaussian marginal hyperplane $\bar m^2=\bar g_1=\bar g_2=\bar a=\bar b=0$) locates **11 distinct real fixed points** (Table 1). This recovers all four named entries of Table V of `2404.00554v3` plus 7 additional anomalous fixed points (six of which have complex eigenvalues in `RD_red`, matching the text, plus one more, giving 7 complex-spectrum FPs total: $A^3_{1*}$ and $\mathrm{FP}_5$–$\mathrm{FP}_{10}$; $\mathrm{FP}_{10}$ matches the commented-out line in `chiralNf_revised.tex`).

| Label | $\bar m^2$ | $\bar g_1$ | $\bar g_2$ | $\bar a$ | $\bar b$ | `RD_red` (cx) | `RD_full` (cx) | $\min_{S^2} \mathcal{V}_6$ | Residual |
|---|---|---|---|---|---|---|---|---|---|
| `Gaussian` | $0$ | $0$ | $0$ | $0$ | $0$ | — | $5$ (0) | $0$ | $0$ |
| `O(18)` | $-0.31496$ | $+0.43763$ | $0$ | $0$ | $0$ | $3$ (0) | $3$ (0) | $+0.2563$ (BND) | $8.7\times 10^{-16}$ |
| `C~3_2` | $-0.38262$ | $+0.59726$ | $-0.62042$ | $0$ | $0$ | $2$ (0) | $2$ (2) | $+0.3901$ (BND) | $2.7\times 10^{-15}$ |
| `A3_4` | $-0.01786$ | $+0.09163$ | $-0.14148$ | $-0.11900$ | $+0.39087$ | $4$ (0) | $5$ (2) | $-0.1783$ (UNBND) | $2.8\times 10^{-17}$ |
| **`A3_1*`** | **$-0.41126$** | **$+0.73099$** | **$-0.88199$** | **$-0.46585$** | **$-0.91131$** | **$1$ (4)** | **$3$ (6)** | **$+0.5824$ (BND)** | **$9.6\times 10^{-15}$** |
| `FP_5` | $-0.02840$ | $+0.09568$ | $-0.05120$ | $-0.11338$ | $+0.37701$ | $4$ (2) | $4$ (2) | $-0.1690$ (UNBND) | $2.4\times 10^{-14}$ |
| `FP_6` | $+0.28064$ | $+1.31444$ | $-5.19186$ | $-2.87708$ | $-1.04123$ | $3$ (2) | $5$ (4) | $-1.1939$ (UNBND) | $2.1\times 10^{-11}$ |
| `FP_7` | $+0.02024$ | $-0.02433$ | $-0.13143$ | $-0.12344$ | $+0.45727$ | $4$ (2) | $6$ (4) | $-0.4496$ (UNBND) | $7.5\times 10^{-15}$ |
| **`FP_8`** | **$-0.03242$** | **$+1.30564$** | **$-2.77284$** | **$-1.51808$** | **$-2.58886$** | **$3$ (2)** | **$4$ (6)** | **$+0.4682$ (BND)** | **$5.9\times 10^{-12}$** |
| `FP_9` | $-0.01192$ | $+2.13489$ | $-2.82817$ | $-2.57896$ | $-6.09574$ | $2$ (2) | $3$ (4) | $-3.4583$ (UNBND) | $3.4\times 10^{-12}$ |
| `FP_10` | $+0.37351$ | $+1.99157$ | $-6.25259$ | $-4.06874$ | $-2.18673$ | $2$ (4) | $4$ (6) | $-2.3872$ (UNBND) | $5.6\times 10^{-11}$ |

*Table 1. All 11 distinct real $\mathcal{O}(\Phi^6)$ LPA fixed points found by 1000-start 9D Newton search (marginal couplings for $A^3_{1*}$: $\bar\lambda_1 = 0.89811$, $\bar\lambda_2 = -1.40879$, $\bar a_2 = 0.31545$, $\bar g_3 = 2.91300$; for $\mathrm{FP}_8$: $1.2206, -2.8860, -0.3979, 9.7719$). Among the 8 anomalous fixed points, only $A^3_{1*}$ and $\mathrm{FP}_8$ are bounded from below.*

### 50-Digit `mpmath` Verification and Why Schur-Complement Elimination Fails at $A^3_{1*}$

Polishing $A^3_{1*}$ in 50-digit `mpmath` (`res = 3.20e-49`) yields:
$$(\bar m^2, \bar g_1, \bar g_2, \bar a, \bar b) = (-0.4112636931589184,\; 0.7309867427063539,\; -0.8819868219870771,\; -0.4658467318715601,\; -0.9113118878352702),$$
$$(\bar\lambda_1, \bar\lambda_2, \bar a_2, \bar g_3) = (0.8981094478406011,\; -1.4087898100461072,\; 0.3154478958713376,\; 2.9129986037804554).$$

The stability spectra in 5D reduced vs full 9D space are:
- **5D Schur complement** ($J_{\rm red} = J_{rr} - J_{rm} J_{mm}^{-1} J_{mr}$, used in `2404.00554v3`):
  $$-1.079312, \qquad 2.188850 \pm 1.494561i, \qquad 12.721123 \pm 2.363457i \qquad (\mathrm{RD}_{\rm red} = 1,\; \mathrm{cx} = 4).$$
- **True full 9D Jacobian** ($\omega_{ij} = \partial\beta_i / \partial\bar g_j$):
  $$-0.953481, \qquad \mathbf{-0.367498 \pm 4.890169i}, \qquad 1.794165 \pm 1.734838i, \qquad 9.694048, \qquad 13.513501, \qquad 15.415677 \pm 6.314031i$$
  ($\mathrm{RD}_{\rm full} = \mathbf{3}$, $\mathrm{cx} = 6$).

Why does Papenbrock–Wetterich adiabatic elimination fail here even though $\mathrm{eig}(J_{mm}) = [2.4275, 9.5985, 11.9302, 14.7156]$ are all positive ($\kappa(J_{mm}) = 8.495$)? Because adiabatic elimination preserves eigenvalue sign stability only when the off-diagonal blocks are small relative to the spectral gap; at $A^3_{1*}$, the Schur shift has Frobenius norm $\|J_{\rm red} - J_{rr}\|_F = 30.804$, far exceeding the gap, so dynamical coupling between the relevant and marginal sectors pushes a complex-conjugate pair across $\mathrm{Re}(\omega) = 0$ into the relevant half-plane.

Direct `RK45` integration (`rtol = 1e-12, atol = 1e-14`) of the IR flow $dg/d\tau = -\beta(g)$ ($\tau = \ln(\Lambda/k)$) confirms this unambiguously (Fig. 1):
- Perturbing by $\epsilon_0 = 10^{-6}$ along the real part of the $-0.367498 \pm 4.890169i$ eigenvector yields an outward spiral of period $\Delta\tau = 1.284861$, growth factor $1.603491$ per period, and two-period ratio $\|\delta g(2T)\|/\epsilon_0 = 2.571183$ vs exact linear prediction $e^{0.367498 \times 2T} = 2.571183$ (relative error **$1.80\times 10^{-7}$**).
- Initializing on the 5D adiabatic surface $\delta m = -J_{mm}^{-1} J_{mr} \delta u_5$ along the 5D "irrelevant" mode $12.721 + 2.363i$ still amplifies the projection onto the 9D complex-relevant pair from $2.13\times 10^{-5}$ at $\tau=0$ to $2.00\times 10^{-3}$ at $\tau=12$.

![A3_1* stability spectrum and IR spiral](fig1_spectra_and_spiral.png)

*(Figure 1. Left: $A^3_{1*}$ stability eigenvalues in the 5D Schur reduction (`RD = 1*`), full 9D LPA (`RD = 3*`), and full 9D Litim LPA' at $\Phi=0$ (`RD = 3*`). Right: Direct `RK45` IR trajectory over two periods starting from $\delta g_0 = 10^{-6}\hat u$ in the $-0.367 \pm 4.890i$ eigenplane.)*

*(Note: $\tilde C^3_2$ also acquires two complex eigenvalues $0.35459 \pm 4.28801i$ in 9D, though they remain barely irrelevant; `A3_4` changes from `RD_red=4` to `RD_full=5`.)*

---

## 3. Wave-Function Renormalization: LPA' at $\Phi=0$, at $\Phi=\sigma_0 T_0$, and Cubic $Z_{\det}$

### Exact $d=3$ Anomalous Dimension Formula

From the Wetterich equation for $\Gamma_k^{(2)}(p)$ with constant background and momentum-independent 3-point vertices,
$$\eta_\alpha = -\frac{1}{Z_k}\lim_{p^2\to 0}\frac{\partial}{\partial p^2} \partial_t \Gamma^{(2)}_{k,\alpha\alpha}(p) = \frac{1}{6\pi^2}\sum_{a,b} (\bar\Gamma^{(3)}_{\alpha ab})^2 \int_0^\infty y^{3/2} f_a'(y)\,G_b'(y)\,dy,$$
where $G_b = (y + r(y) + \bar m_b^2)^{-1}$ and $f_a = [(2-\eta)r(y) - 2y r'(y)] G_a^2$. For the Litim regulator $r(y) = (1-y)\Theta(1-y)$, the factor $(1-y)$ cancels the explicit $\eta$ contribution at the boundary $y=1$, leaving the exact $\eta$-independent formula
$$\eta_\alpha^{\rm Litim} = \frac{1}{6\pi^2}\sum_{a,b} \frac{(\bar\Gamma^{(3)}_{\alpha ab})^2}{(1+\bar m_a^2)^2 (1+\bar m_b^2)^2}.$$
We verified the prefactor $1/(6\pi^2)$ numerically by smoothing the step function $\Theta_\epsilon(1-y) = (1 + e^{(y-1)/\epsilon})^{-1}$ at $(\bar m_1^2, \bar m_2^2, \eta) = (0.3, 0.7, 0.15)$: the ratio to $1/[6\pi^2(1+\bar m_1^2)^2(1+\bar m_2^2)^2]$ converges cleanly as $1.003449$ ($\epsilon=0.05$), $1.000468$ ($0.01$), $1.000082$ ($0.002$), **$1.000040$ ($0.001$)**.

### Single-$Z_k$ LPA' at $\Phi = 0$

For $N_f = 3$, $\Gamma^{(3)}_{\alpha ab}|_{\Phi=0} = \bar a\, \partial^3 I_{\det}/(\partial\phi_\alpha\partial\phi_a\partial\phi_b)$. Direct enumeration over all 18 real components yields $\sum_{a,b} (\partial^3 I_{\det})^2 = 4$ identically for every mode $\alpha = 0,\dots,17$, hence
$$\eta_0^{\rm Litim} = \frac{2}{3\pi^2}\,\frac{\bar a^2}{(1+\bar m^2)^4}.$$
Continuously turning on $\eta(\xi) = \xi \eta_0$ from $\xi = 0$ (LPA) to $\xi = 1$ (full LPA') via pseudo-arclength continuation:
- **7 of the 8 anomalous LPA fixed points survive** (only $\mathrm{FP}_{10}$ disappears at $\xi_{\max} = 0.58361$);
- **$A^3_{1*}$ survives** with **$\eta_0 = 0.1207937630755434225463$** (50-digit `mpmath` residual $1.18\times 10^{-49}$), $(\bar m^2, \bar g_1, \bar g_2, \bar a, \bar b) = (-0.33414, 0.80823, -1.05109, -0.59290, -1.09099)$, $(\bar\lambda_1, \bar\lambda_2, \bar a_2, \bar g_3) = (0.94064, -1.59678, 0.36189, 3.14891)$, bounded ($\min_{S^2}\mathcal{V}_6 = +0.5759$), and with **the complex-relevant pair becoming nearly twice as relevant**:
  $$-0.865389, \qquad \mathbf{-0.661674 \pm 3.478556i}, \qquad 1.439912 \pm 1.187424i, \qquad 7.451249, \qquad 10.503363, \qquad 11.113906 \pm 6.050191i$$
  (`RD_red = 1 (cx=4)`, `RD_full = 3 (cx=6)`).

A fresh 1000-start search in $\mathcal{O}(\Phi^6)$ Litim LPA' ($\Phi=0$) finds **15 distinct fixed points**, including a new bounded anomalous FP (`LPAP_8`) with `RD_full = 1 (cx=4)` at $(\bar m^2, \bar g_1, \bar g_2, \bar a, \bar b) = (-0.42064, 0.76874, -0.40542, -0.96486, -1.58426)$, $\eta = 0.558126$ (50-digit residual $1.29\times 10^{-45}$, spectrum $-0.5710, 2.0938\pm 2.2444i, 2.1644, 8.0642\pm 14.2915i, 8.4051, 11.0124, 16.4517$). Tracking `LPAP_8` backward to $\xi=0$ proves it **does not exist in LPA** (folds at $\xi_{\min} = 0.71994$), and it also **vanishes in $\mathcal{O}(\Phi^8)$ ($s_{\max} = 0.667$) and $\mathcal{O}(\Phi^{10})$ ($s_{\max} = 0.355$)** — an extreme-$\eta$ truncation artifact.

### LPA' at the Potential Minimum $\Phi_0 = \sigma_0 T_0$ and Cubic Anomalous Kinetic Term $Z_{\det}$

At $\Phi = \sigma T_0 = (\sigma/\sqrt{6})\mathbb{1}_3$, the exact $SU(3)_V$-symmetric potential $\mathcal{V}_0(\sigma)$, diagonalized masses $(m_{s_0}^2, m_{s_8}^2, m_{p_0}^2, m_{p_8}^2)$, and 3-point vertex sums were derived symbolically (`compute_nf3_eta_formulas.py`, saved in `nf3_eta_sigma_o6.pkl`, reproducing $4\bar a^2$ for all 4 irreps at $\sigma \to 0$ and the exact $O(18)$ limit $8\bar g_1^2\sigma^2$ in `p8–s0`).

At $A^3_{1*}$ (LPA), the nontrivial minimum lies at **$\sigma_0 = 0.779826$** ($\mathcal{V}_0(\sigma_0) = -0.078851$), with masses and anomalous dimensions:
- $s_0$ (singlet scalar, $\times 1$): $\bar m^2 = +1.34794$, **$\eta_{s_0} = 0.59361$**;
- $p_0$ (singlet pseudoscalar, $\times 1$): $\bar m^2 = +0.67069$, **$\eta_{p_0} = 0.32309$**;
- $s_8$ (octet scalar, $\times 8$): $\bar m^2 = -0.08411$, **$\eta_{s_8} = 0.18966$**;
- $p_8$ (Goldstone octet, $\times 8$): $\bar m^2 = 0.00000$ ($1.8\times 10^{-15}$), **$\eta_{p_8} = 0.03299$**;
- 18-component weighted average: **$\bar\eta_{\rm avg} = 0.14988$**.

The $\mathcal{O}(\sigma^1)$ derivative of $\eta_\alpha(\sigma)$ at $\sigma=0$ directly extracts the 1-loop generation of the unique $\mathcal{O}(\partial^2 \Phi^1)$ anomalous kinetic invariant $\frac{1}{2} Z_{\det} \epsilon_{abc}\epsilon_{a'b'c'}\Phi_{cc'}(\partial_i\Phi_{aa'})(\partial_i\Phi_{bb'}) + \text{h.c.}$:
$$\left.\frac{\partial\eta_r}{\partial\sigma}\right|_{\sigma=0} = (-0.81564,\; +0.81564,\; +0.40782,\; -0.40782) \quad (s_0, p_0, s_8, p_8),$$
obeying the exact group-theory ratio $(\partial_\sigma\eta_{s_0} - \partial_\sigma\eta_{p_0})/(\partial_\sigma\eta_{s_8} - \partial_\sigma\eta_{p_8}) = -2.000000000009$. At $\sigma_0 = 0.780$, this implies $\delta Z_{s_0} \sim +0.636$, demonstrating an $\mathcal{O}(1)$ breakdown of the uniform-$Z_k$ assumption (Fig. 2, right).

Continuing single-$Z_k$ LPA' from $\xi = 0 \to 1$ at the self-consistent minimum $\sigma_0(\bar g)$ yields strong scheme sensitivity: `p8` ($\sigma_0 = 0.77018, \eta = 0.03248$) and `avg` ($\sigma_0 = 0.72059, \eta = 0.15731$) survive with `RD_full = 3, cx = 6` (`V_6 = +0.5859 / +0.5564`), whereas `s0` ($\xi_{\max}=0.880$), `p0` ($\xi_{\max}=0.440$), and `s8` ($\xi_{\max}=0.760$) all fail before $\xi = 1$.

![Saddle-node annihilation and irrep-split eta](fig2_saddlenode_and_eta.png)

*(Figure 2. Left: Closed saddle-node annihilation arches as degree-$>6$ loop feed-in $s$ is ramped from $0$ toward the physical truncation $s=1$ (far off-scale to the right): $\mathcal{O}(\Phi^8)$ LPA connects $A^3_{1*}$ (red solid) directly onto $\mathrm{FP}_8$ (blue dashed) at $s_c = 0.055321$; $\mathcal{O}(\Phi^8)$ LPA' folds at $s_c = 0.04060$ (green); $\mathcal{O}(\Phi^{10})$ LPA' folds at $s_c = 0.07848$ (purple dash-dot). Right: Anomalous dimensions $\eta_\alpha$ evaluated at the $A^3_{1*}$ minimum $\sigma_0 = 0.780$ and at $\Phi=0$, contrasted with the $\mathcal{O}(10^{-2})$ baseline assumed in `2404.00554v3`.)*

---

## 4. Higher-Order Polynomial Truncations: $\mathcal{O}(\Phi^8)$ and $\mathcal{O}(\Phi^{10})$

To test whether $A^3_{1*}$ survives adding perturbatively irrelevant operators, we introduce a homotopy parameter $s \in [0, 1]$ multiplying the loop terms in the beta functions of degree-$>6$ couplings:
$$\beta_{\rm new}(\bar g; s) = d_{\rm eff} \bar g_{\rm new} + s\,\big[\beta_{\rm new}(\bar g) - d_{\rm eff} \bar g_{\rm new}\big],$$
so $s = 0$ reproduces $\mathcal{O}(\Phi^6)$ identically ($\bar g_{\rm new} = 0$) and $s = 1$ is the full exact $\mathcal{O}(\Phi^8)$ (16 couplings) or $\mathcal{O}(\Phi^{10})$ (27 couplings) system.

| Order | Fixed point / mode | Reached $s=1$? | $s_{\max}$ | Turned back? | $\bar m^2$ (final) | `RD_full` (cx) | $\min_{S^2} \mathcal{V}_D$ | Lowest eigenvalue / fold note |
|---|---|---|---|---|---|---|---|---|
| $\mathcal{O}(\Phi^8)$ | `O(18)` (control) | **Yes** | $1.000$ | No | $-0.37220$ | $3$ (0) | $+0.1231$ (BND) | $-1.4247, -1.0446, -0.8971$ |
| $\mathcal{O}(\Phi^8)$ | `C~3_2` | No | $0.04797$ | No | — | — | — | $\min|\omega| = -0.0923$ |
| $\mathcal{O}(\Phi^8)$ | **`A3_1*` LPA** | **No** | **$0.05532$** | **Yes** | — | — | — | Fold: $\omega_0=+0.0032$; lands near `FP_8` |
| $\mathcal{O}(\Phi^8)$ | **`FP_8` LPA** | **No** | **$0.05532$** | **Yes** | — | — | — | Fold: $\omega_0=+0.0007$; lands near `A3_1*` |
| $\mathcal{O}(\Phi^8)$ | **`A3_1*` LPA' ($\Phi=0$)** | **No** | **$0.04060$** | **Yes** | — | — | — | Fold: $\omega_0=+0.0252$ (returns to `FP_8` LPA') |
| $\mathcal{O}(\Phi^8)$ | `LPAP_8` ($\eta=0.558$) | No | $0.66723$ | No | — | — | — | Lost before $s=1$ |
| $\mathcal{O}(\Phi^8)$ | `A3_1*` only deg-7 | Yes | $1.000$ | No | — | — | — | Degree-7 alone harmless |
| $\mathcal{O}(\Phi^8)$ | `A3_1*` only deg-8 | **No** | $0.04824$ | No | — | — | — | Driven by degree-8 couplings |
| $\mathcal{O}(\Phi^{10})$ | `O(18)` (control) | **Yes** | $1.000$ | No | $-0.35656$ | $3$ (0) | $-0.0413$ | Classic $O(N)$ poly osc. |
| $\mathcal{O}(\Phi^{10})$ | `C~3_2` (control) | **Yes** | $1.000$ | No | $-0.46877$ | $4$ (10) | $-0.4114$ | Marginal pair turns rel. ($-0.045\pm 2.94i$) |
| $\mathcal{O}(\Phi^{10})$ | **`A3_1*` LPA** | **No** | $0.10028$ | No | — | — | — | Fails well below $s=1$ |
| $\mathcal{O}(\Phi^{10})$ | **`FP_8` LPA** | **No** | $0.02655$ | No | — | — | — | Fails well below $s=1$ |
| $\mathcal{O}(\Phi^{10})$ | **`A3_1*` LPA' ($\Phi=0$)** | **No** | **$0.07848$** | **Yes** | — | — | — | Fold: $\omega_0=+0.0085$ (returns to `FP_8` LPA') |
| $\mathcal{O}(\Phi^{10})$ | `LPAP_8` ($\eta=0.558$) | No | $0.35513$ | No | — | — | — | Lost before $s=1$ |

*Table 2. Continuation of $\mathcal{O}(\Phi^6)$ fixed points into exact $\mathcal{O}(\Phi^8)$ (16 couplings) and $\mathcal{O}(\Phi^{10})$ (27 couplings) Litim truncations.*

**Exact saddle-node identification:** In $\mathcal{O}(\Phi^8)$ LPA, the turning points of $A^3_{1*}$ and $\mathrm{FP}_8$ coincide to $|s_c(A^3_{1*}) - s_c(\mathrm{FP}_8)| = 6.98\times 10^{-8}$ and $\|g_{\max}(A^3_{1*}) - g_{\max}(\mathrm{FP}_8)\|_2 = 0.00934$, with a single real eigenvalue vanishing at the fold ($+0.0032$ / $+0.0007$). Following either branch past the fold sweeps smoothly back along the opposite branch toward $s=0$ (note `s_end = -0.00638 / -0.00957` slightly overshoots $s=0$ in pseudo-arclength stepping, giving residual distances $0.112$ to `FP_8` and $0.617$ to `A^3_{1*}`; in a finer-step check stopping at `s_end = -0.00046 / -0.00058`, both matched to $<0.01$). The exact same closed fold occurs in $\mathcal{O}(\Phi^8)$ LPA' ($s_c = 0.04060$) and $\mathcal{O}(\Phi^{10})$ LPA' ($s_c = 0.07848$), confirming that the disappearance is not an isolated parity-of-order artifact of $\mathcal{O}(\Phi^8)$.

**Direct $\mathcal{O}(\Phi^8)$ search (400 starts each, Gaussian scales $\sigma = 0.3, 1.0, 2.5$ around $A^3_{1*}$):**
- **LPA:** 17 distinct nontrivial fixed points found. Closest to $A^3_{1*}$ in the 9D $\mathcal{O}(\Phi^{\le 6})$ subspace is at distance $d_6 = 3.053$ ($\bar m^2=-0.0101, \bar a=-0.0733$, `RD_full=8`, $V_8 = -0.005$); the only bounded FP found is `O(18)` ($d_6 = 3.580$, `RD_full=3`, $V_8 = +0.123$).
- **LPA' ($\Phi=0$):** 13 distinct nontrivial fixed points found. Closest is at $d_6 = 3.512$ (`RD_full=7`, $V_8 = -0.005$); again the only bounded FP found is `O(18)` ($d_6 = 3.971$).

*(Caveat: 400-start local-plus-broad Newton search does not mathematically certify absence of a distant fixed point in $\mathbb{R}^{16}$; we claim only that $A^3_{1*}$ fails continuation at $s_c \le 0.10$ and has no nearby counterpart within $d_6 \lesssim 3.0$.)*

*(Note on `C~3_2`: it fails continuation in $\mathcal{O}(\Phi^8)$ at $s=0.048$ yet reappears cleanly in $\mathcal{O}(\Phi^{10})$ with `RD_full = 4 (cx = 10)` and its marginal pair pushed slightly negative, $-0.0445 \pm 2.9392i$, showing that even the anomaly-free $\tilde C^3_2$ fixed point exhibits substantial polynomial-truncation fragility — relevant to PC-003738 as well.)*

---

## 5. Smooth-Regulator Robustness Check at $\mathcal{O}(\Phi^6)$

Using Gauss–Legendre quadrature with $y = c\,t^2/(1-t)^2$ ($n_{\rm quad} = 220$, overflow-free cutoff $y, y^2 \le 180$, verified against `scipy.integrate.quad` for `alg` $L_1(-0.3;0) = 2.126021977521$, relative error $1.44\times 10^{-14}$, and against $n_{\rm quad} = 80, 120, 360, 500$), we continue $A^3_{1*}$ from Litim to `exp` ($r = y/(e^y-1)$), and then from the smooth `exp` solution (avoiding the Litim $\bar m^2=-1$ pole) to `exp_pow2` ($r = y/(e^{y^2}-1)$), `alg` ($r = 1/y$), and `alg2` ($r = 1/y^2$).

| Regulator | Mode | Reached $s=1$? | $\eta_0$ | $\bar m^2$ | $\bar a$ | `RD_red` (cx) | `RD_full` (cx) | $\min_{S^2}\mathcal{V}_6$ | `res(n=500)` | Lowest full 9D eigenvalues |
|---|---|---|---|---|---|---|---|---|---|---|
| Litim | LPA | Yes | $0$ | $-0.41126$ | $-0.46585$ | $1$ (4) | $3$ (6) | $+0.5824$ | exact | $-0.9535,\;-0.3675\pm 4.8902i$ |
| Litim | LPA' | Yes | $0.12079$ | $-0.33414$ | $-0.59290$ | $1$ (4) | $3$ (6) | $+0.5759$ | exact | $-0.8654,\;-0.6617\pm 3.4786i$ |
| `exp` | LPA | Yes | $0$ | $-0.68673$ | $-0.46063$ | $1$ (4) | $3$ (6) | $+0.5894$ | $4.94\times 10^{-14}$ | $-0.9241\pm 7.6422i,\;-0.8363$ |
| `exp` | LPA' | Yes | $0.10096$ | $-0.56451$ | $-0.67501$ | $1$ (2) | $3$ (6) | $+0.6295$ | $7.46\times 10^{-14}$ | $-1.3252\pm 4.9601i,\;-0.8387$ |
| `exp_pow2` (from `exp`) | LPA | Yes | $0$ | $-0.74377$ | $-0.66235$ | $1$ (4) | $3$ (6) | $+0.5819$ | $5.31\times 10^{-14}$ | $-0.9497,\;-0.4193\pm 5.3287i$ |
| `exp_pow2` (from `exp`) | LPA' | Yes | $0.17022$ | $-0.50077$ | $-1.03392$ | $1$ (4) | $3$ (6) | $+0.5450$ | $7.24\times 10^{-14}$ | $-1.0592\pm 2.9690i,\;-0.7876$ |
| `alg` ($1/q^2$, from `exp`) | LPA | **No** | — | — | — | — | — | — | — | Fold: $s_{\max}=0.27802$, tb ($\bar m^2=-0.977$) |
| `alg` ($1/q^2$, from `exp`) | LPA' | **No** | — | — | — | — | — | — | — | Fold: $s_{\max}=0.22966$, tb ($\bar m^2=-0.259$) |
| `alg2` ($1/q^4$, from `exp`) | LPA | **No** | — | — | — | — | — | — | — | Fold: $s_{\max}=0.99014$, tb ($\bar m^2=-0.923$) |
| `alg2` ($1/q^4$, from `exp`) | LPA' | **No** | — | — | — | — | — | — | — | Fold: $s_{\max}=0.22774$, tb ($\bar m^2=-0.263$) |

*Table 3. Regulator dependence of $A^3_{1*}$ at $\mathcal{O}(\Phi^6)$ with corrected threshold-integral indexing $L_k[k] = \frac{3}{4}\int_0^\infty y^{1/2}[(2-\eta)r-2yr']/(y+r+\bar m^2)^{k+1}dy$ and parameterized $\bar m^2_{\min}$ matching each regulator pole (`exp`: $-1.000$; `exp_pow2`: $-1.568$; `alg`: $-2.000$; `alg2`: $-1.891$). Quadrature convergence (`max|dL|` across $k=0..6$): $360\text{ vs }500 \le 2.75\times 10^{-14}$ for all four regulators.*

![Regulator dependence of full 9D spectrum](fig3_regulator_spectra.png)

*(Figure 3. Full 9D stability eigenvalues of $A^3_{1*}$ at $\mathcal{O}(\Phi^6)$ across Litim, `exp`, and `exp_pow2` regulators.)*

This cleanly separates two distinct mechanisms: the **existence of the bounded complex-spectrum `RD_full = 3` fixed point at $\mathcal{O}(\Phi^6)$** is *not* merely a Litim-cutoff kink artifact (it persists under smooth `exp` and `exp_pow2` in both LPA and LPA' at $\Phi=0$, with `exp` matching PC-003738 identically), **yet** continuation fails via saddle-node folds under both algebraic regulators (`alg`, `alg2`), and survival under polynomial expansion breaks down immediately at $\mathcal{O}(\Phi^8)$ and $\mathcal{O}(\Phi^{10})$.

---

## 6. Convergence, Validation Checks, and Remaining Open Scope

- **Symbolic & truncation cross-checks:** `cancel(beta - beta_Nf3_nb) == 0` for all 9 couplings at $\mathcal{O}(\Phi^6)$; exact rational invariance residual $= 0$ on 3 extra complex-diagonal points at every order ($\mathcal{O}(\Phi^6), \mathcal{O}(\Phi^8), \mathcal{O}(\Phi^{10})$); exact truncation nesting $\mathcal{O}(\Phi^{10}) \to \mathcal{O}(\Phi^8) \to \mathcal{O}(\Phi^6)$; Litim $\eta$ kernel smooth-step limit $1.000040$ at $\epsilon = 10^{-3}$; exact $C_3 = 4$ across all 18 modes; exact $Z_{\det}$ slope ratio $-2.000000000009$; exact `O(18)` limit reproduced at $\sigma\to 0$ and in `p8–s0`.
- **Precision & quadrature convergence (one step beyond relied-upon resolution):**
  - 50-digit `mpmath`: $A^3_{1*}$ LPA residual $3.20\times 10^{-49}$; LPA' ($\Phi=0$) residual $1.18\times 10^{-49}$; `LPAP_8` residual $1.29\times 10^{-45}$.
  - Smooth regulators: `scipy.integrate.quad` cross-check `alg` $L_1(-0.3;0) = 2.126021977521$ (`rel_err = 1.44e-14`); $n_{\rm quad} = 80 \to 120 \to 220 \to 360 \to 500$; `max|dL|` drops to $\le 2.75\times 10^{-14}$ (360 vs 500), and full beta residual at $n_{\rm quad}=500$ of the $n_{\rm quad}=220$ solution is $\le 7.5\times 10^{-14}$.
  - Higher-order truncation convergence: $\mathcal{O}(\Phi^6) \to \mathcal{O}(\Phi^8) \to \mathcal{O}(\Phi^{10})$ (one order beyond $\mathcal{O}(\Phi^8)$!). Positive control `O(18)` retains `RD_full = 3 (cx = 0)` at all three orders.
  - Direct `RK45` flow check: relative error $1.80\times 10^{-7}$ over 2 spiral periods.
- **What remains open:** We do **not** solve the non-polynomial global 4-invariant FRG fixed-point PDE $\mathcal{V}_*(I_1, I_2, I_3, I_{\det})$ (e.g., on a grid or via pseudo-spectral/PINN methods), nor the fully coupled $\mathcal{O}(\partial^2)$ derivative expansion with field-dependent $Z_0, Z_{\det}, Z_1,\dots,Z_5$ (note our $\partial_\sigma\eta_r|_0$ check proves $Z_{\det}$ is $\mathcal{O}(1)$!), nor $\mathcal{O}(\partial^4)$ terms, nor certify global non-existence of distant fixed points in $\mathbb{R}^{16}$ / $\mathbb{R}^{27}$ (e.g., via certified polynomial homotopy continuation). Note also that non-unitary/complex-exponent fixed points in real-action 3D theories can also signal proximity to a weakly first-order transition (complex CFT / walking mechanism) rather than a unitary second-order CFT; that interpretation lies outside local truncated FRG alone.

## 7. Prior Literature Check (through 2026-12-25)

Checked `arXiv:2404.00554` (44 INSPIRE-HEP citations as of 2026-12-25), G. Fejős's papers since 2022 (`2201.07909`, `2311.02186`, `2502.10134` on $\mathrm{QC}_2\mathrm{D}$, `2610.13754` on $O(N)$ PINNs), and 2024–2026 follow-ups (`2603.09977` Chen–Cherman–Pisarski conformal manifold, `2610.00472` Pisarski fractional determinants, `2606.28086` 3-flavor MDWF lattice). No published paper found computes the full 9D stability matrix, anomalous dimension $\eta$, $\mathcal{O}(\Phi^8)$/$\mathcal{O}(\Phi^{10})$ saddle-node annihilation, or smooth-regulator continuation of $A^3_{1*}$.

## 8. Files & Reproduction Command

All files in `submission/PC-005355/` are self-contained (zero `.tmp/` dependencies):
- `data/Nf_3.nb` — Supplemental Mathematica notebook from `arXiv:2404.00554v3`.
- `frg_2404.py` — Mathematica BoxData parser & analyzer (default `src_dir = ./data`).
- `derive_nf3_fast.py` — Independent exact rational Wetterich derivation of $\mathcal{O}(\Phi^6)$, $\mathcal{O}(\Phi^8)$, and $\mathcal{O}(\Phi^{10})$ (generates `nf3_o6_exact.pkl`, `nf3_o8_exact.pkl`, `nf3_o10_exact.pkl`).
- `compute_nf3_eta_formulas.py` — Exact symbolic $\eta$ at $\Phi=0$ and $\Phi=\sigma T_0$ (generates `nf3_eta_sigma_o6.pkl`).
- `run_pc005355.py` — Main analysis script generating `results_pc005355.json`.
- `make_plots.py` — Generates `fig1_spectra_and_spiral.png`, `fig2_saddlenode_and_eta.png`, `fig3_regulator_spectra.png`.

Reproduce everything from the repository root (1 CPU core, zero warnings; ~30 min total, dominated by the 400-start $\mathcal{O}(\Phi^8)$ searches and $\mathcal{O}(\Phi^{10})$ continuations; `run_pc005355.py` reuses the bundled exact `.pkl` files, which can be regenerated in ~40 s + ~85 s):
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-005355/run_pc005355.py && \
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-005355/make_plots.py
```
