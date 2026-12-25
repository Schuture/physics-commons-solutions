# PC-004192: Coupled Gluon, Graviton, and Mixed Gluon–Graviton Bootstrap Bounds on $G M^2 / g_{\mathrm{YM}}^2$ in 10D $\mathcal{N}=(1,0)$ Theories

## 1. Executive Summary & Scope

**Answer.** In the linearized tree-level four-point dispersive S-matrix bootstrap for 10D $\mathcal{N}=(1,0)$ (and more generally $D \ge 4$) supergluon, supergraviton, and mixed gluon–graviton scattering with mass gap $M > 0$:

1. **Exact lower bound:**
   $$\inf \frac{8\pi G M^2}{g_{\mathrm{YM}}^2} = 0\,,$$
   achieved identically by the planar Type I open superstring amplitude ($\mathcal{M}^{(1)} = \mathcal{M}^{(1)}_{\mathrm{Type\,I}}$, $\mathcal{M}^{(2)} = \mathcal{M}_{gghh} = \mathcal{M}_{gggh} = \mathcal{M}_{ghgh} = \mathcal{M}_{hhhh} = 0$) for any $SO(N)$, $E_8$, or $E_8 \times E_8$ gauge group and any $D \le 10$ (and approached continuously as $g_s \to 0^+$ in weakly coupled Type I open+closed string theory, where $g_{\mathrm{YM}}^2 \sim g_s$ and $8\pi G \sim g_s^2$).

2. **Exact all-orders dual no-go theorem (no finite upper bound):**
   **No valid dual functional** of the coupled tree-level four-point dispersive bootstrap can produce **any finite upper bound** on $8\pi G M^2 / g_{\mathrm{YM}}^2$ — for **any** finite truncation $(k_{\max}, n_{\max})$, **any** spacetime dimension $D \ge 4$, **any** gauge group $SO(N)$ with $N \ge 4$ (including $SO(32)$), $E_8$, or $E_8 \times E_8$, **any** finite signed Borel smearing measure $\mu$ on $(0, M]$ with $\int_{(0,M]} p^{-2}\,d|\mu|(p) < \infty$ (covering all $L^1$ wavepackets, power-law kernels, delta functions, and finite fixed-$u_j < 0$ evaluations), **any** fixed EFT Wilson coefficients $g_k^{(i)}$, and **even after adding the $2\times 2$ singlet block $(|gg;\mathbf{1}\rangle, |hh;\mathbf{1}\rangle)$, the $2\times 2$ adjoint block $(|gg;\mathrm{adj}\rangle, |gh;\mathrm{adj}\rangle)$, and the nonlinear factorization relation $g_{\mathrm{YM}}\kappa = \sqrt{g_{\mathrm{YM}}^2 \cdot 8\pi G}$**.

   This is proved analytically via **Theorems 1–3 and the Corollary** (Section 4), verified symbolically in SymPy and to $\le 2.94 \times 10^{-39}$ in 40-digit `mpmath`, and confirmed numerically by **16/16** direct upper-bound / feasibility LP–SDPs returning `infeasible` at iteration 0 (Section 6).

3. **Recommended verdict:** `partial` — the exact lower bound `0` and the exact all-orders dual no-go Theorems 1–3 + Corollary are completely proved for the stated linearized 4-pt bootstrap, while no explicit primal $g_{\mathrm{YM}}=0, G>0$ amplitude is constructed for $SO(32)$ ($n_V=496$) or $E_8$ ($n_V=248$), and full 10D $SO(8)$ spinning external-graviton matrices, an $SO(9)$-covariant $D=10$ singlet projection, $SO(3)$, and $ghgh(+-)\!\leftrightarrow\!gghh(+-)$ crossing remain outside scope (see Sections 7–8).

**Explicit scope.**
- Tree-level, weakly coupled four-point amplitudes with mass gap $M > 0$ (set $M = 1$ below), spin-1 Regge behavior for $\mathcal{M}^{(1)}$ ($\lim_{|s|\to\infty} s\mathcal{M}^{(1)} = 0$) and spin-2 Regge behavior for $\mathcal{M}^{(2)}, \mathcal{M}_{gghh}, \mathcal{M}_{ghgh}, \mathcal{M}_{gggh}, \mathcal{M}_{hhhh}$ ($\lim_{|s|\to\infty} \mathcal{M} = 0$). (If $\mathcal{M}^{(1)}$ only has spin-2 Regge behavior, the $k=-1$ sum rule disappears and the no-go theorem is even stronger.)
- Gauge groups covered by Theorems 1–3: $SO(N)$ for all $N \ge 4$ (with $SO(3)$ excluded because irreps $R = 2, 4, 6$ are absent), $E_8$, and $E_8 \times E_8$.
- Spacetime dimensions covered by Theorems 1–3: all real $D \ge 4$ (numerical bootstrap runs are in $D = 10$).
- External states in the coupled numerical SDP: supergluons $g^a$, singlet supergraviton $h$ with internal polarization $e^i$ ($\Phi_V^i$ dilaton/moduli sector, $n_H = 1$ singlet direction), yielding the $2\times 2$ singlet block $(|gg;\mathbf{1}\rangle, |hh;\mathbf{1}\rangle)$ and scalar $gh$ channel. The $2\times 2$ adjoint block $(|gg;5\rangle, |gh;5\rangle)$ is verified analytically and on the 4D heterotic spectrum and is covered by Theorems 1–3 and the Corollary.
- **Not** included in Theorems 1–3: five- and higher-point nonlinear factorization (cf. [arXiv:2610.12318](https://arxiv.org/abs/2610.12318)), Green–Schwarz anomaly cancellation, modular/UV-completion constraints, full 10D $SO(8)$ spinning external-graviton helicity matrices beyond the scalar/vector/tensor sector tested here, and an explicit check for potential $O(1)$ $s \leftrightarrow t$ crossing sum rules between $ghgh(+-)$ and $gghh(+-)$.

---

## 2. Exact Coupled 10D $\mathcal{N}=(1,0)$ Setup, Heterotic Normalization, and `2606.09980` Errata

### 2.1 Conventions and heterotic tree amplitudes

Set $\alpha' = 4$ so the first massive closed-string level lies at $M^2 = 1$, with $s + t + u = 0$ and the Virasoro–Shapiro kernel
$$\mathcal{M}_{\mathrm{VS}}(s, u) = -\frac{\Gamma(-s)\Gamma(-t)\Gamma(-u)}{\Gamma(1+s)\Gamma(1+t)\Gamma(1+u)} = \frac{1}{stu} + 2\zeta(3) + \cdots,$$
whose residue at $s = n \in \mathbb{N}$ is $-\operatorname{Res}_{s=n}\mathcal{M}_{\mathrm{VS}}(s, u) = R_{\mathrm{VS}}(n, u) = \left[\frac{1}{n!}\prod_{k=1}^{n-1}(u+k)\right]^2$.

Decompose the color-dressed 4-gluon reduced amplitude (after stripping the super-Ward factor $\mathcal{K}_{gggg}$) as in [arXiv:2606.09980](https://arxiv.org/abs/2606.09980) Sec. 3.1:
$$\mathcal{M}^{abcd}(s,u) = \operatorname{Tr}(T^a T^b T^c T^d)\,\mathcal{M}^{(1)}(s,t) + \operatorname{Tr}(T^a T^c T^d T^b)\,\mathcal{M}^{(1)}(s,u) + \operatorname{Tr}(T^a T^d T^b T^c)\,\mathcal{M}^{(1)}(t,u)$$
$$\quad + \delta^{ac}\delta^{bd}\,\mathcal{M}^{(2)}(s,t) + \delta^{ad}\delta^{bc}\,\mathcal{M}^{(2)}(s,u) + \delta^{ab}\delta^{cd}\,\mathcal{M}^{(2)}(t,u).$$
Both $\mathcal{M}^{(1)}(s,u)$ and $\mathcal{M}^{(2)}(s,u)$ are $s \leftrightarrow u$ symmetric, with low-energy expansions
$$\mathcal{M}^{(1)}_{\mathrm{IR}}(s,u) = -\frac{g_{\mathrm{YM}}^2}{su} + g_0^{(1)} + g_1^{(1)}(s+u) + \cdots, \qquad \mathcal{M}^{(2)}_{\mathrm{IR}}(s,u) = -\frac{8\pi G}{t} + g_0^{(2)} + g_1^{(2)}(s+u) + \cdots.$$

With $\alpha' = 4$ ($M^2 = 1$), the 10D $SO(32)$ heterotic string tree amplitudes are:
- **Pure gluon ($gggg$):**
  $$\mathcal{M}^{(1)}_{\mathrm{Het}}(s,u) = -8t\,\mathcal{M}_{\mathrm{VS}}(s,u), \qquad \mathcal{M}^{(2)}_{\mathrm{Het}}(s,u) = -\frac{2su}{1+t}\,\mathcal{M}_{\mathrm{VS}}(s,u),$$
  giving $g_{\mathrm{YM}}^2 = 8$, $g_0^{(1)} = 0$, $g_1^{(1)} = 16\zeta(3) \approx 19.23291$, $8\pi G = 2$, $g_0^{(2)} = 2$, $g_1^{(2)} = 2$, and $g_{\mathrm{YM}}\kappa = \sqrt{g_{\mathrm{YM}}^2 \cdot 8\pi G} = 4$. Hence the dimensionless heterotic ratio is
  $$\left.\frac{8\pi G M^2}{g_{\mathrm{YM}}^2}\right|_{\mathrm{Het}} = \frac{1}{4}\,.$$
  (This matches [arXiv:2606.09980](https://arxiv.org/abs/2606.09980) Eq. (57) and [arXiv:2610.12318](https://arxiv.org/abs/2610.12318) Eq. (82), where $xr = g^2/(\kappa^2 M^2) = 4$.)
- **Pure graviton ($hhhh$, reduced):**
  $$\mathcal{M}_{hhhh}^{\mathrm{Het}}(s,u) = -2\left(\frac{tu}{1+s} + \frac{su}{1+t} + \frac{st}{1+u}\right)\mathcal{M}_{\mathrm{VS}}(s,u) = -2\left(\frac{1}{s}+\frac{1}{t}+\frac{1}{u}\right) + 6 + \cdots$$
  ($8\pi G = 2$, $g_0^{hh} = 6$, so $g_0^{hh}/(8\pi G M^2) = +3$; Type II has $g_0^{hh} = 0$).
- **Two-gluon two-graviton ($gghh$):** In the 4D polarization basis ($g_1^- g_2^- h_3 h_4$ after stripping $\langle 12\rangle^2$), Koba–Nielsen ratios $L(a,b)/\mathcal{M}_{\mathrm{VS}}$ verified symbolically in [heterotic_and_sumrules.py](file://heterotic_and_sumrules.py) give:
  - Internal polarization ($e_3^i e_4^j$): $\delta^{ab}\delta^{ij}\left(-\frac{2tu}{1+s}\right)\mathcal{M}_{\mathrm{VS}}(s,u)$ (note identical $s$-channel residue to the double-trace $s$-channel term in $\mathcal{M}^{(2)}_{\mathrm{Het}}(t,u)$!).
  - Opposite helicity ($h_3^+ h_4^-$): $\mathcal{M}_{gghh}^{+-} = -([23]\langle 14\rangle)^2 \mathcal{M}_{\mathrm{VS}}$ (equivalently in our script's label convention, $-(\langle 41\rangle [13])^2 \mathcal{M}_{\mathrm{VS}}$, verified to `max_gghh_pm_formula_err = 1.08e-15`).
  - Same helicity ($h_3^+ h_4^+$): $[34]^2\left(-\frac{tu}{1+s}\right)\mathcal{M}_{\mathrm{VS}}$ (`max_gghh_pp_formula_err = 5.49e-15`).
- **Three-gluon one-graviton ($gggh(+)$):** Verified to `max_gggh_formula_err = 3.08e-15` and gauge/reference-spinor invariance `max_gauge_and_ref_err = 6.83e-14` across 4 random complex 4D spinor-helicity seeds (7, 19, 31, 53):
  $$\mathcal{M}_{gggh}^{abc}(1^-,2^-,3^+,4^+) \propto g_{\mathrm{YM}}\kappa\, f^{abc}\,[14][24]\langle 12\rangle\,\mathcal{M}_{\mathrm{VS}}(s,u),$$
  totally antisymmetric in $(1,2,3)$ and coupling the adjoint gluon pair $|gg;5\rangle$ to $|gh;5\rangle$ (channel $R = 5$ of $SO(N)$).
- **Fixed-$t$ $k=0$ sum rules verified on heterotic** (`t = -0.3`, `n < 120`, [heterotic_summary.json](file://heterotic_summary.json)):
  - $ghgh(+-)$: $\mathrm{LHS} = 6.666667$, $\mathrm{RHS}_{n<120} = 6.442161$.
  - $gggh(+)$: $\mathrm{LHS} - \mathrm{Res}_{-t} = 3.333333$ ($\mathrm{Res}_{-t} = -3.333333$, $\mathrm{Res}_{s=1} = 1.0$, $\mathrm{Res}_{u=1} = 0.7$), $\mathrm{RHS}_{n<120} = 3.22108$.
- **Sum-rule & `C_1` checks** (`n < 35`, $SO(32)$ heterotic; `n < 40`, Type I):
  - Heterotic $C_1 M^6 / g_{\mathrm{YM}}^2 = 38.973$ (`2606.09980` Eq. (77): `38.9`).
  - Heterotic $g_1^{(1)} = 19.226191$ (exact $16\zeta(3) = 19.23291$), $g_1^{(2)} = 2.0$, $g_0^{(2)} = 2.0$.
  - Type I $C_1 M^6 / g_{\mathrm{YM}}^2 = 50.627$ (`2606.09980` Eq. (77): `50.6`).

### 2.2 Explicit $SO(4)$ check of projectors

Using explicit normalized $SO(4)$ generators in [heterotic_and_sumrules.py](file://heterotic_and_sumrules.py) (`P5^{abdc} = (1/(N-2)) f^{abi} f^{cdi}`), we confirm exact agreement with `2606.09980` Eqs. (48)–(49):
$$P_5\text{ coeffs: } (m_{1,st}, m_{1,su}, m_{1,tu}, m_{2,st}, m_{2,su}, m_{2,tu}) = (-1/2,\,+1/2,\,0,\,+1,\,-1,\,0).$$

### 2.3 Four verified discrepancies / typos in `arXiv:2606.09980`

1. **Eqs. (18)–(19):** At $\alpha' = 4$, Eq. (18) equals $-\left(\frac{tu}{1+s}+\frac{su}{1+t}+\frac{st}{1+u}\right)\mathcal{M}_{\mathrm{VS}} = \frac{1}{2}\mathcal{M}_{hhhh}^{\mathrm{Het}}$, expanding as $-\left(\frac{1}{s}+\frac{1}{t}+\frac{1}{u}\right) + 3 + 2(1+\zeta(3))(s^2+su+u^2)+\cdots$ ($8\pi G = 4/\alpha' = 1$, $g_0 = 3$). Multiplying by 2 gives $8\pi G = 8/\alpha' = 2$ and $g_0 = 6$ (matching Eq. (57)'s $8\pi G = 8/\alpha'$ and Eq. (19)'s $g_0 = 6$), whereas Eq. (19) prints $8\pi G = 1/\alpha'$.
2. **Eqs. (30) & (34):** Omit the factor of $2$ on $8\pi G / p^2$ relative to Eq. (29) ($-\frac{2}{u}8\pi G + g_0 = \langle\cdots\rangle$). Using the exact Eq. (29) factor of $2$, our pure-$hhhh$ SDP reproduces Eq. (37)'s $-7.08$ as $-7.0841$ at $(k_{\max}, n_{\max}) = (7, 8)$.
3. **Eq. (56):** Both $\mathcal{M}_{\mathrm{Het}}^{(1)} = 2\alpha' t\,\mathcal{M}_{\mathrm{VS}}$ and $\mathcal{M}_{\mathrm{Het}}^{(2)} = \frac{\alpha'^2 su}{8(1+\alpha't/4)}\mathcal{M}_{\mathrm{VS}}$ carry the opposite overall sign relative to Eqs. (17), (55), and (57). Including the overall minus sign reproduces $g_{\mathrm{YM}}^2 = 128/\alpha'^2$, $g_0^{(1)} = 0$, $g_1^{(1)} = 4\zeta(3)\alpha'$, $8\pi G = 8/\alpha'$, $g_0^{(2)} = 2$, $g_1^{(2)} = \alpha'/2$ and positive spectral residues identically.
4. **Eq. (80), $\mathcal{Y}_{1,0}^{(1)}$ entry $R=3$:** Printed as $20 - \mathcal{J}^2$; the exact entry is $-\mathcal{J}^2 - 20$. At $D=10, J=4$ ($\mathcal{J}^2 = 44$), our SymPy evaluation gives $\{1\!:\!0,\, 2\!:\!-22,\, 3\!:\!32,\, 4\!:\!-10,\, 5\!:\!20,\, 6\!:\!-20\} = -\frac{1}{2}[0, 44, -64, 20, -40, 40]$. On the $SO(32)$ heterotic spectrum (`n < 35`), the corrected sum evaluates to `0.0`, while the paper's `20 - J^2` gives `17.014141`. (Separately, in Eq. (79) for $g_1^{(2)}$, the coefficient `308/155` is exact — giving `g_1^{(2)} = 2.00000000` on $SO(32)$ heterotic — whereas `312/155` in Eq. (80) gives `2.00182948`.)

---

## 3. Positivity & Saturation of the $2\times 2$ Singlet and Adjoint PSD Blocks on Heterotic

All numerical checks below are recorded in [heterotic_summary.json](file://heterotic_summary.json).

### 3.1 $2\times 2$ singlet block $(|gg;\mathbf{1}\rangle, |\Phi_V^i \Phi_V^i;\mathbf{1}\rangle)$: $D=4$ vs. $D=10$

With $n_V = N(N-1)/2$ gauge bosons and $n_H$ internal-scalar directions ($i = 1,\dots,n_H$), the singlet partial-wave matrix is
$$M_{\mathbf{1}}(n,J) = \begin{pmatrix} n_V a_s + a_{tu} + a_1 & \sqrt{n_V n_H}\, a_s \\ \sqrt{n_V n_H}\, a_s & n_H a_s + a_{tu} \end{pmatrix} \succeq 0.$$
At $(n=1, J=0)$, we find the exact closed-form determinant:
$$\det M_{\mathbf{1}}(1,0) = (N-1)\left[16 - \frac{D-2}{D-1}\left(\frac{N}{2} + n_H\right)\right].$$
- **In $D = 4$** ($S^2$, where internal polarizations $e^i \in \mathbb{R}^6$ remain strictly orthogonal to $p_1,\dots,p_4$): $SO(32)$ heterotic satisfies $M_{\mathbf{1}}(n,J) \succeq 0$ for all $n=1,\dots,8$ and $n_H = 1, 6, 8$, with **exact rank-1 saturation** $\det M_{\mathbf{1}}(1,0) = 0$ at $n_H = 8$, where $N/2 + n_H = 16 + 8 = 24 = c_L^{\mathrm{transverse}}$.
- **In $D = 10$** ($S^8$, naive Gegenbauer projection with fixed $e^i$ breaks $SO(9)$ transversality): $SO(32)$ heterotic passes pure $4g$ ($R=1,\dots,6$, $n=1,\dots,6$; $SO(33)$ fails at $(3,0)$ with $-0.00466$), **but fails** the naive $n_H = 1$ singlet block at $(n=2, J=0)$ ($\det = -124/2673 \approx -0.04639$) and $(n=3, J=0)$ ($\det \approx -0.001004$). By contrast, $E_8$ heterotic ($n_V = 248$) passes both pure $4g$ ($n=1,\dots,6$) and $n_H = 1$ singlet ($n=1,\dots,6$) in both $D = 4$ and $D = 10$. (In our $D=10$ numerical SDP runs below, the $n_H = 1$ singlet block is retained only as an extra positivity constraint; because our No-Go theorem holds with or without it, it strengthens the dual test without affecting the obstruction.)
- Note also $D=6, 8, 9$ for $SO(32), n_H = 1$: `violations = []` across $n=1,\dots,8$ (while $n_H=6$ fails in $D=6,8,9,10$).

### 3.2 $2\times 2$ adjoint block $(|gg;5\rangle, |gh;5\rangle)$ in $D = 4$

Projecting onto Wigner functions $d^J_{00}(x), d^J_{01}(x), d^J_{11}(x)$ for $SO(32)$ heterotic across $n=1,\dots,6$ and all $J \le 2n-1$: every matrix is PSD ($a_{gg} \ge 0$, $a_{gh} \ge 0$, $a_{gg}a_{gh} \ge a_{\mathrm{mix}}^2$), and the Cauchy–Schwarz ratio $a_{\mathrm{mix}}^2/(a_{gg}a_{gh})$ equals **exactly `1.0`** on the entire leading Regge trajectory $(n, J=2n-1)$ for all $n=1,\dots,6$ (while strictly $<1$ on subleading trajectories, e.g. `0.15` at $(2,1)$, `0.25974026` at $(3,3)$, `0.45023444` at $(6,9)$).

---

## 4. Exact All-Orders Dual No-Go Theorems (Theorems 1–3 & Corollary)

Full symbolic and 40-digit `mpmath` proofs are implemented in [prove_nogo.py](file://prove_nogo.py) with exact outputs saved in [nogo_certificates.json](file://nogo_certificates.json).

### Setup of a general dual functional

Consider any finite-truncation dual functional $L$ of the coupled tree-level four-point dispersive bootstrap:
- Finite signed Borel smearing measures $\mu_\alpha$ on $(0, M]$ satisfying $\int_{(0,M]} p^{-2}\,d|\mu_\alpha|(p) < \infty$ (encompassing all $L^1$ wavepackets, power laws $p^{k+1/2}$, $f_\infty = \delta(p-M)$, and finite sums of fixed-$u_j = -p_j^2 < 0$ evaluations) paired with the $k=-1$ sum rule $\mathcal{U}_{-1}^{(1)}$ (if spin-1 Regge is assumed) and the $k=0$ sum rules $\mathcal{U}_0^{(1)}, \mathcal{V}_0^{(1)}, \mathcal{U}_0^{(2)}, \mathcal{V}_0^{(2)}, \mathcal{K}_0^{gh}, \mathcal{C}_0^{hh}$ (plus optionally $\mathcal{M}_{gggh}$ $k=0$ smeared by $\mu_{\mathrm{mix}}$).
- Arbitrary finite linear combinations of $k \ge 1$ dispersive sum rules and null constraints (all of which decay at least as $O(m^{-2})$ at fixed $b = 2J/m$ as $m \to \infty$, and vanish on the massless poles).
- Optional linear equalities fixing arbitrary EFT couplings $g_k^{(i)}$ to prescribed values.

Validity requires that for every heavy state $(m^2 \ge M^2, J)$:
- Every pure scalar channel $R$ satisfies $W_R(m^2, J) \ge 0$ (even $J$ for symmetric irreps, odd $J$ for antisymmetric irreps).
- Every $2\times 2$ PSD block yields a PSD dual matrix $\begin{pmatrix} W_{11} & W_{12} \\ W_{12} & W_{22} \end{pmatrix} \succeq 0$; **in particular its diagonal entries satisfy $W_{11}(m^2, J) \ge 0$ and $W_{22}(m^2, J) \ge 0$ individually**.
- Evaluating on the massless poles yields the low-energy inequality
  $$0 \le c_Y\, g_{\mathrm{YM}}^2 + c_G\,(8\pi G) + c_{\mathrm{mix}}\,(g_{\mathrm{YM}}\kappa) + c_{\mathrm{EFT}},$$
  where $c_{\mathrm{EFT}}$ collects any fixed higher-derivative couplings (absent when testing homogeneous bounds on $8\pi G M^2 / g_{\mathrm{YM}}^2$).

Let $\nu = (D-4)/2 \ge 0$ and define the normalized Bessel kernel
$$g_\nu(x) \equiv \Gamma(\nu+1)\frac{J_\nu(x)}{(x/2)^\nu}, \qquad g_\nu(0) = 1,\quad |g_\nu(x)| \le 1,\quad \lim_{x\to\infty} g_\nu(x) = 0.$$
In the impact-parameter limit $m \to \infty$ with $b = 2J/m \ge 0$ fixed, $\mathcal{P}_J^{(D)}(1 - 2p^2/m^2) \to g_\nu(bp)$, and the normalized Bessel transform of a measure $\mu$ is $h_\mu(b) = \int_{(0,M]} g_\nu(bp)\,d\mu(p)$.

### Theorem 1 (Exact vanishing of $c_Y$)

*For any valid dual functional $L$ in any $D \ge 4$, any $SO(N)$ with $N > 2$, and $E_8$ (or $E_8 \times E_8$), the $k=-1$ smearing measure vanishes identically: $\mu_{\mathcal{U}_{-1}^{(1)}} \equiv 0$, and hence $c_Y = \int_{(0,M]} p^{-2}\,d\mu_{\mathcal{U}_{-1}^{(1)}}(p) = 0$.*

**Proof.** Inverting the $6\times 6$ $SO(N)$ crossing matrix for $(m_{1,st}, m_{1,su}, m_{1,tu}, m_{2,st}, m_{2,su}, m_{2,tu})$ in terms of channel densities $(a_1,\dots,a_6)$ (with parity $\eta_R = (+,+,+,+,-,-)$), the unique $O(m^2)$ sum rule at fixed $b = 2J/m$ is $\mathcal{U}_{-1}^{(1)}$ with coefficient vector $u^{(-1)} = \operatorname{coeff}(m_{1,su} - \eta_R m_{1,tu})$:
$$u^{(-1)}_{SO(N)} = \left(0,\;\frac{2}{N-2},\;-\frac{2(N+1)}{3(N-2)},\;\frac{2}{3},\;\frac{2}{N-2},\;-\frac{2}{N-2}\right).$$
Both $R = 2$ (even $J$, $u_2 = \frac{2}{N-2} > 0$) and $R = 6$ (odd $J$, $u_6 = -\frac{2}{N-2} < 0$) are **pure scalar channels**, untouched by either the singlet ($R=1$) or adjoint ($R=5$) $2\times 2$ blocks. Taking $m \to \infty$ with fixed $b = 2J/m$ and dividing $W_2, W_6 \ge 0$ by $m^2$ yields
$$+\frac{2}{N-2}\,h_{\mathcal{U}_{-1}^{(1)}}(b) \ge 0 \quad \text{and} \quad -\frac{2}{N-2}\,h_{\mathcal{U}_{-1}^{(1)}}(b) \ge 0 \qquad \forall\, b \ge 0.$$
Thus $h_{\mathcal{U}_{-1}^{(1)}}(b) \equiv 0$ for all $b \ge 0$. By injectivity of the Hankel transform on finite signed Borel measures on $(0, M]$, $\mu_{\mathcal{U}_{-1}^{(1)}} \equiv 0$, so $c_Y = 0$.

For $E_8$ ($\mathbf{248}\otimes\mathbf{248} = (\mathbf{1}\oplus\mathbf{3875}\oplus\mathbf{27000})_S \oplus (\mathbf{248}\oplus\mathbf{30380})_A$, with $T_1\!\cdot\!T_2 / C_2(\mathrm{adj}) = (-1, -1/5, +1/30, -1/2, 0)$), [prove_nogo.py](file://prove_nogo.py) works in the exact 5-dimensional crossing basis spanning $c_s = f^{12e}f^{34e}$, $c_t = f^{14e}f^{23e}$, and $d_{13}, d_{14}, d_{12}$ (absorbing the totally symmetric piece $S_1 = \frac{1}{100}(M_1(s,t)+M_1(s,u)+M_1(t,u))$ into $M_2$). The exact coefficient vector of $m_{1,su} - \eta_R m_{1,tu}$ is
$$u^{(-1)}_{E_8} = \left(0,\;\frac{15}{7},\;-\frac{15}{7},\;\frac{1}{3},\;-\frac{1}{3}\right).$$
Both $\mathbf{3875}$ ($+\frac{15}{7} > 0$) and $\mathbf{27000}$ ($-\frac{15}{7} < 0$) are pure scalar even-spin channels, again forcing $h_{\mathcal{U}_{-1}^{(1)}}(b) \equiv 0$ and $\mu_{\mathcal{U}_{-1}^{(1)}} \equiv 0$. For $E_8 \times E_8$, each $E_8$ factor independently contains the same pure scalar pair. $\square$

*(Remark: $u_1^{(-1)} = 0$ and $v_{1}^{(2m_{2,st})} = 0$ as well, so the singlet channel never participates in either Theorem 1 or Theorem 2.)*

### Theorem 2 (Pointwise nonnegativity of the $O(1)$ graviton-pole Bessel transforms)

*For any valid dual functional $L$ in any $D \ge 4$, define the three $O(1)$ graviton-pole Bessel transforms $h_D(b) \equiv 2 h_{\mathcal{V}_0^{(2)}}(b)$, $h_K(b) \equiv 2 h_{\mathcal{K}_0^{gh}}(b)$, and $h_C(b) \equiv 2 h_{\mathcal{C}_0^{hh}}(b)$. Then for all $b \ge 0$:*
$$h_D(b) \ge 0, \qquad h_K(b) \ge 0, \qquad h_C(b) \ge 0,$$
*for all $SO(N)$ with $N \ge 4$, for $E_8$, and for $E_8 \times E_8$.*

**Proof.** By Theorem 1, $\mu_{\mathcal{U}_{-1}^{(1)}} \equiv 0$. Every remaining $k \ge 1$ sum rule and null constraint is $O(m^{-2})$ at fixed $b = 2J/m$. In the $O(1)$ limit, for each channel $R$:
$$W_R(m^2, J) \longrightarrow \sum_{r=0}^{n_{\max}} \frac{(b/2)^{2r}}{r!\,(\nu+1)_r}\left[ v_{u_1,R}^{(0)}\,c_{u_1,r} + v_{v_1,R}^{(0)}\,c_{v_1,r} \right] + v_{u_2,R}^{(0)}\,h_{\mathcal{U}_0^{(2)}}(b) + v_{2m_{2,st},R}\,h_{\mathcal{V}_0^{(2)}}(b),$$
where $v_{u_1,R}^{(0)}, v_{v_1,R}^{(0)}, v_{u_2,R}^{(0)}$ are the coefficients of $m_{1,su}+\eta_R m_{1,tu}$, $2m_{1,st}$, and $m_{2,su}+\eta_R m_{2,tu}$ respectively (all verified symbolically in [prove_nogo.py](file://prove_nogo.py)):
- $v_{u_1}^{(0)} = \left(0,\;\frac{2}{N-2},\;\frac{2(N-5)}{3(N-2)},\;-\frac{2}{3},\;\frac{2}{N-2},\;-\frac{2}{N-2}\right)$,
- $v_{v_1}^{(0)} = \left(0,\;\frac{4}{N-2},\;-\frac{4}{N-2},\;0,\;-\frac{4}{N-2},\;\frac{4}{N-2}\right)$,
- $v_{u_2}^{(0)} = \left(\frac{2}{N(N-1)},\;-\frac{4}{N(N-2)},\;\frac{N^2-3N+8}{3(N-2)(N-1)},\;\frac{1}{6},\;0,\;-\frac{1}{2}\right)$,
- $v_{2m_{2,st}} = \left(0,\;0,\;\frac{2}{3},\;\frac{1}{3},\;0,\;1\right)$.

Notice that the $r \ge 1$ moments of $\mathcal{U}_0^{(1)}$ and $\mathcal{V}_0^{(1)}$ carry the exact same channel vectors $v_{u_1}^{(0)}$ and $v_{v_1}^{(0)}$ as $r = 0$. Therefore any vector $\lambda \in \mathbb{R}_{\ge 0}^6$ with $\lambda \cdot v_{u_1}^{(0)} = \lambda \cdot v_{v_1}^{(0)} = \lambda \cdot v_{u_2}^{(0)} = 0$ annihilates **all** $r \ge 0$ terms of $\mathcal{U}_0^{(1)}, \mathcal{V}_0^{(1)}$ and all of $\mathcal{U}_0^{(2)}$ simultaneously, giving $0 \le \sum_R \lambda_R W_R(b) = c_D\,h_{\mathcal{V}_0^{(2)}}(b)$ with $c_D = \lambda \cdot v_{2m_{2,st}}$. Explicit exact nonnegative solutions (all with $\lambda_1 = 0$, never touching the singlet block):

1. **$SO(N)$, $N \ge 7$** ($\lambda_1 = \lambda_5 = 0$, never touching **either** the singlet $R=1$ **or** adjoint $R=5$ block!):
   $$\lambda = \frac{1}{3(N-2)(N^2-N-8)}\Big(0,\;2N(N-3),\;(N-1)(N^2-8),\;(N+2)(N^2-9N+16),\;0,\;(N-2)(N^2-N-4)\Big),$$
   with $c_D = \frac{2(N-3)(N+2)}{3(N^2-N-8)} > 0$. Since $N^2-N-8 = (N-7)(N+6)+34 > 0$ and $N^2-9N+16 = (N-7)(N-2)+2 > 0$, every entry is strictly positive (for $R \in \{2,3,4,6\}$) for all $N \ge 7$.
   At $N = 32$: $\lambda = \left(0,\;\frac{116}{5535},\;\frac{3937}{11070},\;\frac{1598}{5535},\;0,\;\frac{247}{738}\right)$, $c_D = \frac{493}{738} > 0$.

2. **$SO(N)$, $N \in \{4, 5, 6\}$** ($\lambda_1 = \lambda_4 = 0$, using the diagonal positivity $W_{gg}^5(b) \ge 0$ of the adjoint block):
   - $N = 4$: $\lambda = \left(0,\;\frac{1}{4},\;\frac{3}{8},\;0,\;\frac{1}{8},\;\frac{1}{4}\right)$, $c_D = \frac{1}{2}$.
   - $N = 5$: $\lambda = \left(0,\;\frac{15}{74},\;\frac{15}{37},\;0,\;\frac{7}{74},\;\frac{11}{37}\right)$, $c_D = \frac{21}{37}$.
   - $N = 6$: $\lambda = \left(0,\;\frac{15}{98},\;\frac{45}{98},\;0,\;\frac{2}{49},\;\frac{17}{49}\right)$, $c_D = \frac{32}{49}$.

3. **$E_8$ (hence $E_8 \times E_8$)** ($\lambda_{\mathbf{1}} = 0$, ordered $(\mathbf{1}, \mathbf{3875}, \mathbf{27000}, \mathbf{248}, \mathbf{30380})$):
   $$\lambda_{E_8} = \left(0,\;\frac{62}{247},\;\frac{62}{247},\;\frac{123}{494},\;\frac{123}{494}\right), \qquad c_D = \frac{1}{2} > 0.$$

(Here we also note $v_{2m_{2,st}, E_8} = (0, \frac{1}{7}, \frac{6}{7}, 0, 1)$, so dividing by $c_D > 0$ gives $h_D(b) = 2 h_{\mathcal{V}_0^{(2)}}(b) \ge 0$.)

For the $gh$ channel, the even- and odd-spin $O(1)$ Bessel limits are both $2 h_{\mathcal{K}_0^{gh}}(b)$, giving $h_K(b) \ge 0$ (even if $W_{gh}^o$ sits in the $(2,2)$ slot of the adjoint $2\times 2$ block, diagonal positivity gives $W_{gh}^o(b) \ge 0$). For the singlet $hh$ channel, the $(2,2)$ diagonal entry has $O(1)$ Bessel limit $2 h_{\mathcal{C}_0^{hh}}(b)$, giving $h_C(b) \ge 0$. $\square$

### Theorem 3 (Unconditional nonnegativity of $c_G$ for all $D \ge 4$)

*Let $\mu$ be any finite signed Borel measure on $(0, M]$ with $\int_{(0,M]} p^{-2}\,d|\mu|(p) < \infty$. If its normalized Bessel transform $h_\mu(b) = \int_{(0,M]} g_\nu(bp)\,d\mu(p)$ ($\nu = (D-4)/2 \ge 0$) satisfies $h_\mu(b) \ge 0$ for all $b \ge 0$, then*
$$\int_{(0,M]} \frac{d\mu(p)}{p^2} \ge 0.$$
*Moreover, if $\int_{(0,M]} p^{-2}\,d\mu(p) = 0$, then $h_\mu(b) \equiv 0$ for all $b \ge 0$ and hence $\mu \equiv 0$.*

**Proof.** Define the nonnegative radial Green's-function kernel on $[0, B]$ ($B > 0$):
$$K_{D,B}(b) \equiv \begin{cases} b \ln(B/b), & D = 4, \\[4pt] \dfrac{b}{D-4}\left(1 - (b/B)^{D-4}\right), & D \ge 5. \end{cases}$$
Clearly $K_{D,B}(b) > 0$ for all $b \in (0, B)$ and $K_{D,B}(B) = 0$. Note that $g_\nu(bp)$ satisfies the radial Bessel equation $\left[\partial_b^2 + \frac{D-3}{b}\partial_b + p^2\right]g_\nu(bp) = 0$ with $g_\nu(0) = 1$, $g_\nu'(0) = 0$. Writing $\frac{1}{b^{D-3}}\partial_b\bigl(b^{D-3}\partial_b g_\nu(bp)\bigr) = -p^2 g_\nu(bp)$ and integrating twice with $K_{D,B}(b)$ (integrating by parts twice, where boundary terms vanish at $b=0$ and yield $-g_\nu(Bp)$ at $b=B$) gives the exact identity for all $D \ge 4$, $B > 0$, $p > 0$:
$$\int_0^B K_{D,B}(b)\,g_\nu(bp)\,db = \frac{1 - g_\nu(Bp)}{p^2}.$$
*(Numerically verified to $\le 2.94 \times 10^{-39}$ across all $D = 4, 5, 6, 7, 8, 9, 10$ at 3 $(p, B)$ points each in [nogo_certificates.json](file://nogo_certificates.json); for $f_1(p) = p^{3/2}$ at $B=80$, LHS and RHS agree to `< 1e-20`.)*

Since $h_\mu(b) \ge 0$, $K_{D,B}(b) > 0$, and $\int_0^B \int_{(0,M]} K_{D,B}(b)|g_\nu(bp)|\,d|\mu|(p)\,db \le \int_0^B K_{D,B}(b)\,db \cdot |\mu|((0,M]) < \infty$, Fubini's theorem yields
$$0 \le I(B) \equiv \int_0^B K_{D,B}(b)\,h_\mu(b)\,db = \int_{(0,M]} \frac{1 - g_\nu(Bp)}{p^2}\,d\mu(p).$$
Because $|1 - g_\nu(Bp)| \le 2$, $\int_{(0,M]} p^{-2}\,d|\mu|(p) < \infty$, and $\lim_{B\to\infty} g_\nu(Bp) = 0$ for every $p \in (0, M]$, the Dominated Convergence Theorem gives
$$0 \le \lim_{B\to\infty} I(B) = \int_{(0,M]} \frac{d\mu(p)}{p^2}.$$
Finally, note $\partial_B K_{4,B}(b) = b/B > 0$ and $\partial_B K_{D,B}(b) = (b/B)^{D-3} > 0$ ($D \ge 5$) for all $b \in (0, B)$. Thus $I(B)$ is nondecreasing in $B$. If $\lim_{B\to\infty} I(B) = 0$, then $I(B) = 0$ for every $B > 0$; since $K_{D,B} > 0$ and $h_\mu \ge 0$ is continuous, $h_\mu(b) \equiv 0$ for all $b \ge 0$, and by Hankel injectivity $\mu \equiv 0$. $\square$

*(Remark: compactly supported distributions on $(0, M]$ strictly bounded away from $p = 0$ — such as finite linear combinations of derivatives $\partial_u^r|_{u=-p_0^2}$ at fixed $p_0 > 0$ — lie outside finite signed Borel measures, though the same Green–Bessel identity extends to them by linearity and integration by parts; at $p = 0$, the $1/p^2$ graviton pole forbids evaluating $\partial_u^r|_{u=0}$.)*

Applying Theorem 3 to $h_D, h_K, h_C$ (where $8\pi G$ enters $\mathcal{V}_0^{(2)}, \mathcal{K}_0^{gh}, \mathcal{C}_0^{hh}$ with relative weights $1 : 1 : 2$ as verified in Section 6) yields
$$c_G = \int_{(0,M]} \frac{d\mu_D(p) + d\mu_K(p) + 2\,d\mu_C(p)}{p^2} \ge 0,$$
with equality $c_G = 0$ if and only if $\mu_D = \mu_K = \mu_C \equiv 0$.

### Corollary (No finite upper bound on $8\pi G M^2 / g_{\mathrm{YM}}^2$)

*No valid dual functional $L$ of the coupled tree-level four-point bootstrap (under the stated assumptions, including arbitrary fixed EFT couplings $g_k^{(i)}$, the $2\times 2$ singlet and adjoint PSD blocks, and the nonlinear relation $g_{\mathrm{YM}}\kappa = \sqrt{g_{\mathrm{YM}}^2 \cdot 8\pi G}$) can imply any finite upper bound $8\pi G M^2 / g_{\mathrm{YM}}^2 \le B < \infty$.*

**Proof.** Set $x \equiv \sqrt{8\pi G M^2 / g_{\mathrm{YM}}^2} \ge 0$. By Theorem 1, $c_Y = 0$, so dividing the dual inequality by $g_{\mathrm{YM}}^2 M^{-2} > 0$ yields
$$0 \le c_G x^2 + c_{\mathrm{mix}} x + c_{\mathrm{EFT}}.$$
By Theorem 3, $c_G \ge 0$.
- If $c_G > 0$, the quadratic tends to $+\infty$ as $x \to +\infty$, yielding no upper bound on $x$.
- If $c_G = 0$, the strict-positivity clause of Theorem 3 forces $\mu_D = \mu_K = \mu_C \equiv 0$. In particular $W_{gh}^o(b) = h_K(b) \equiv 0$, so the $2\times 2$ adjoint PSD condition $W_{\mathrm{mix}}(b)^2 \le W_{gg}^5(b) W_{gh}^o(b) = 0$ forces the $O(1)$ Bessel transform of any $gggh$ sum rule to vanish identically ($W_{\mathrm{mix}} \equiv 0$), giving $c_{\mathrm{mix}} = 0$ (assuming no $O(m^2)$ $gggh$ contribution, which is already ruled out at $O(m^2)$ by $W_{gg}^5 = O(1)$ and $W_{gh}^o = O(1)$). Thus $0 \le c_{\mathrm{EFT}}$, which is completely independent of $x$.

*(In the homogeneous case $c_{\mathrm{EFT}} = 0$, note also that any purported proof of $c_G < 0$ is impossible, and the direct numerical LP/SDP confirms `infeasible` at `it = 0` in all 16/16 tests below.)* $\square$

---

## 5. Lower-Bound & Pure-Gravity ($g_{\mathrm{YM}} = 0$) Witnesses

1. **Exact lower bound $0$:** Planar Type I open superstring ($\mathcal{M}^{(1)}_{\mathrm{Type\,I}} = -\frac{\Gamma(-\alpha' s/2)\Gamma(-\alpha' u/2)}{\Gamma(1+\alpha' t/2)}$, $\mathcal{M}^{(2)} = \mathcal{M}_{gghh} = \mathcal{M}_{gggh} = \mathcal{M}_{ghgh} = \mathcal{M}_{hhhh} = 0$) satisfies every four-point unitarity, crossing, Regge, and coupled PSD constraint for any $SO(N)$, $E_8$, or $E_8 \times E_8$ and any $D \le 10$, giving $8\pi G M^2 / g_{\mathrm{YM}}^2 = 0$.
   - *Caution on naive superposition:* Combining $\mathcal{M}_{\mathrm{Type\,I}} + \epsilon\,\mathcal{M}_{\mathrm{Het}}$ does **not** satisfy the $2\times 2$ adjoint block at $(n=1, J=1)$ because $\mathcal{M}_{\mathrm{Type\,I}}$ vanishes at $s = 1, J = 1$ while $g_{\mathrm{YM}}^2 = g_{\mathrm{I}}^2 + \epsilon g_{\mathrm{H}}^2$ increases. (Physically, weakly coupled Type I open+closed string theory realizes $G M^2 / g_{\mathrm{YM}}^2 \sim g_s \to 0^+$.)
2. **Closed-form $g_{\mathrm{YM}} = 0, 8\pi G = 2$ (i.e. $G M^2 / g_{\mathrm{YM}}^2 = +\infty$) witness for small $n_V$:** Setting $\mathcal{M}^{(1)} = 0$ and $\mathcal{M}^{(2)} = \mathcal{M}_{\mathrm{Het}}^{(2)}$ (with $\mathcal{M}_{gghh} = \mathcal{M}_{gghh}^{\mathrm{Het}}$, $\mathcal{M}_{hhhh} = \mathcal{M}_{hhhh}^{\mathrm{Het}}$, $\mathcal{M}_{gggh} = 0$) satisfies pure-$4g$ unitarity ([heterotic_summary.json](file://heterotic_summary.json)):
   - **$D = 10$:** passes for all $n_V \le 16$ (`n = 1..15`; e.g., $SO(4), SO(5), SO(6)$ have $n_V = 6, 10, 15$); first fails at $n_V = 17$ at $(n=2, J=0)$ with $-0.006734$ (and $n_V = 19$ fails at $(1,0)$ with $-0.222222$). At $n_V = 15$ it also passes the $2\times 2$ singlet block ($n_H = 1$, $n=1,\dots,8$) in **both** $D=4$ and $D=10$.
   - **$D = 4$:** passes for all $n_V \le 24$; first fails at $n_V = 25$ at $(n=1, J=0)$ with $-0.166667$.
   - *Honest gap:* We do **not** have an explicit closed-form $g_{\mathrm{YM}} = 0, G > 0$ primal amplitude for $SO(32)$ ($n_V = 496$) or $E_8$ ($n_V = 248$).

---

## 6. Numerical Coupled Cutting-Plane SDP Results (`D = 10`, `CLARABEL`)

All runs in [coupled_bootstrap_numerics.py](file://coupled_bootstrap_numerics.py) use QR-orthogonalized wavepacket bases on $p \in [0, 1]$, exact $m \to \infty$ fixed-$b$ Bessel rows, leading $b \to \infty$ monomial sign constraints, and iterative out-of-sample cutting planes (`CLARABEL`, 1 core, $< 2$ GB RAM). Full outputs are in [bootstrap_results.json](file://bootstrap_results.json) and independent denser-grid checks (`m^2` 65 pts up to $10^5$, `J` up to $1000$, `b` 350 pts up to $5000$, `n_gl = 180`) are in [verification_report.json](file://verification_report.json).

### 6.1 Pure $hhhh$ benchmark (`g_0^{hh} M^2 / (8\pi G) >= val`; `2606.09980` Eq. (37): `-7.08`)

| $(k_{\max}, n_{\max})$ | Nulls | Status | Bound | It | Run `oos_min` | Verify `oos_min` (worst pt) |
|---:|---:|---|---:|---:|---:|---|
| $(3, 4)$ | 1 | `optimal` | `-11.5459` | 2 | `-2.86e-9` | `-1.05e-8` at `(1.0, 2)` |
| $(4, 5)$ | 2 | `optimal` | `-8.0466` | 1 | `-6.92e-10` | `-2.38e-5` at `b=44.09` |
| $(5, 7)$ | 5 | `optimal` | `-7.1874` | 3 | `-5.50e-10` | `-8.69e-5` at `(1.82, 4)` |
| $(6, 7)$ | 5 | `optimal` | `-7.0901` | 2 | `-8.37e-11` | `-1.51e-5` at `b=590.70` |
| $(7, 8)$ | 7 | `optimal` | **`-7.0841`** | 5 | `-5.17e-10` | `-6.09e-4` at `(12.64, 18)` |

### 6.2 Universal sufficient ansatz $f(s;t,u) = f(s;u,t)$ (`g_0^{(2)} M^2 / (8\pi G) >= val`, `M1 = 0`)

| $(k_{\max}, n_{\max})$ | Status | Bound | It | Run `oos_min` | Verify `oos_min` (worst pt) |
|---:|---|---:|---:|---:|---|
| $(4, 3)$ | `MAX_ITER(optimal_inaccurate)` | `-27.6668` | 30 | `-2.26e-6` | — |
| $(5, 4)$ | `optimal` | `-4.3442` | 5 | `-2.43e-7` | — |
| $(6, 4)$ | `optimal` | `-3.9991` | 5 | `-2.70e-7` | — |
| $(6, 5)$ | `optimal` | `-3.7896` | 7 | `-4.18e-7` | — |
| $(7, 5)$ | `optimal` | `-3.7234` | 10 | `-6.87e-8` | `-4.11e-6` at `b=1121.8` |
| $(8, 5)$ | `optimal` | `-3.7233` | 9 | `-2.96e-7` | — |
| $(8, 6)$ | `optimal` | **`-3.6694`** | 15 | `-2.89e-7` | `-1.03e-4` at `('te', 1.82, 4)` |

### 6.3 Pure $gggg$ (`M1 = 0`, 3-channel reduction $a_1, a_e, a_o$) and Coupled $gggg + gghh(ij) + hhhh$ ($2\times 2$ singlet, $n_H = 1$)

All entries below bound $g_0^{(2)} M^2 / (8\pi G) \ge \text{val}$ (Heterotic value: $+1.0$):

| System | $N$ | $M_1=0$? | $(k_{\max}, n_{\max})$ | Status | Bound | It | Verify `oos_min` (worst pt) |
|---|---:|:---:|---:|---|---:|---:|---|
| `gggg` | 4 | Yes | $(3,2)$ | `optimal_inaccurate` | `-29.2232` | 13 | — |
| `gggg` | 4 | Yes | $(4,3)$ | `optimal` | `-8.2859` | 13 | — |
| `gggg` | 4 | Yes | $(5,4)$ | `optimal` | `-3.8589` | 4 | — |
| `gggg` | 4 | Yes | $(6,4)$ | `optimal` | `-3.8283` | 2 | — |
| `gggg` | 4 | Yes | $(6,5)$ | `optimal` | `-3.7102` | 9 | `-2.66e-4` at `b=25.63` |
| `gggg` | 32 | Yes | $(3,2)$ | `optimal_inaccurate` | `-26.1726` | 16 | — |
| `gggg` | 32 | Yes | $(4,3)$ | `optimal` | `-8.2126` | 10 | — |
| `gggg` | 32 | Yes | $(5,4)$ | `optimal` | `-3.8589` | 3 | — |
| `gggg` | 32 | Yes | $(6,4)$ | `optimal` | `-3.8283` | 2 | — |
| `gggg` | 32 | Yes | $(6,5)$ | `optimal` | `-3.7056` | 10 | `-2.69e-4` at `b=25.63` |
| `coupled` | 32 | Yes | $(4,3)$ | `optimal` | `-8.2590` | 5 | — |
| `coupled` | 32 | Yes | $(5,4)$ | `optimal` | `-3.8589` | 2 | — |
| `coupled` | 32 | Yes | $(6,4)$ | `optimal` | `-3.8283` | 2 | `-5.84e-4` at `b=25.63` |
| `coupled` | 32 | Yes | $(6,5)$ | `optimal` | **`-3.7062`** | 3 | `-2.69e-4` at `b=25.63` |
| `gggg` | 32 | No | $(6,4)$ | `MAX_ITER(optimal)` | `-66.5509` | 20 | `-7.58e-7` at `(R=3, 1.0, 12)` |
| `coupled` | 32 | No | $(6,4)$ | `MAX_ITER(optimal_inaccurate)` | `-125.3444` | 20 | `-1.78e-6` at `(R=5, 1.0, 13)` |

*(Note: `gggg` `-3.7056` vs `coupled` `-3.7062` at `(6,5)` differ by `5.6e-4`, purely reflecting finite cutting-plane / solver tolerance and the `~2.7e-4` inter-grid ripple at `b=25.63`; adding constraints cannot relax an exact bound. Note also `gggg_N32_M1free_k6_n4` passes the $SO(32)$ heterotic spectrum up to solver noise `-6.14e-7` with `y_u1m_norm = 1.15e-7`, and `cpld_N32_M1free_k6_n4` stops at `MAX_ITER(optimal_inaccurate)` with `het_state_min = -5.15e-6`, `ev0_err = 1.59e-6`, and `y_u1m_norm = 1.30e-7`, confirming Theorem 1 numerically; all `M1=0` runs satisfy `ev0_err <= 4.80e-9`.)*

Because every $g_0^{(2)} / (8\pi G M^2)$ lower bound is strictly negative (below Heterotic $+1.0$), positivity of $g_0^{(2)}$ cannot produce an upper bound on $8\pi G M^2 / g_0^{(2)}$ either.

### 6.4 Direct upper-bound / `feas_G8` infeasibility checks (`N = 32, D = 10`)

**16 / 16** tests across `system in {gggg, coupled}`, `(M1_zero, mode) in {(False, bound_G_over_Y), (True, feas_G8)}`, and `(k_max, n_max) in {(3,2), (4,3), (5,4), (6,4)}` returned **`infeasible` at iteration `0`**, numerically confirming Theorems 1–3.

---

## 7. Closest Prior Results & Literature Searches

- **Closest prior results:**
  1. **Boisvert, Knop, Rastelli (2026),** *"Where is tree-level heterotic string theory?"*, [arXiv:2606.09980](https://arxiv.org/abs/2606.09980): poses the 10D $\mathcal{N}=(1,0)$ $SO(32)$ gluon bootstrap, obtains the pure-$hhhh$ bound $g_0 M^2/(8\pi G) \ge -7.08$ (Eq. (37)), and notes in §3.3 that mixed signs in the diagonalized $SO(32)$ channels prevent bounding $G/g_{\mathrm{YM}}^2$ in the purely gluonic bootstrap. We extend this to an **exact all-orders dual no-go theorem** covering the **coupled** gluon + graviton + mixed gluon–graviton system (singlet and adjoint $2\times 2$ blocks, $gggh$, all $D \ge 4$, $SO(N)$ for $N \ge 4$, $E_8$, $E_8 \times E_8$, and arbitrary truncations/measures), identify 4 discrepancies/typos in Eqs. (18)–(19), (30)/(34), (56), (80), and compute the first quantitative $g_0^{(2)}/(8\pi G M^2)$ lower bounds.
  2. **Chiang, Huang, Weng (2026),** *"Cornering the Heterotic String: Higher-Point Consistency of Gauge Theory and Gravity"*, [arXiv:2610.12318](https://arxiv.org/abs/2610.12318): derives rigorous bounds on $b_{0,0} g^2/\kappa^2$ (4D $\mathcal{N}=4$ Einstein–Yang–Mills) using **six-gluon** nonlinear factorization and peculiar scalar parity, explicitly leaving external-graviton and mixed gluon–graviton amplitudes outside its scope.
  3. **Albert, Knop, Rastelli (2025),** *"Where is tree-level string theory?"*, *JHEP* **02** (2025) 157, [arXiv:2406.12959](https://arxiv.org/abs/2406.12959): open-string / Type I pure-gluon bootstrap baseline.
- **Web searches executed (2026-12-25):**
  - `"2606.09980" OR "2610.12318" OR "heterotic" "S-matrix bootstrap" "gluon" "graviton" 2026` — returned only `2606.09980` and `2610.12318`.
  - `"Einstein-Yang-Mills" bootstrap "heterotic" 2025 OR 2026 "supergluon" OR "supergraviton"` — returned Albert–Knop–Rastelli (2025); no newer paper solving the coupled 10D gluon+graviton $G/g_{\mathrm{YM}}^2$ bootstrap was found.

---

## 8. Weakest Step & Open Questions

### Weakest steps (explicitly disclosed)
1. **Numerical inter-grid ripples (does NOT affect exact Theorems 1–3!):** The independent denser-grid checker [verification_report.json](file://verification_report.json) finds small negative out-of-sample dips between the discrete cutting-plane grid points, up to `-6.09e-4` (`hhhh_k7_n8` at `(12.64, 18)`), `-5.84e-4` (`cpld_N32_M1z_k6_n4` at `b=25.63`), `-2.69e-4` (`gggg_N32_M1z_k6_n5` and `cpld_N32_M1z_k6_n5` at `b=25.63`), and `-1.03e-4` (`fstu_k8_n6` at `('te', 1.82, 4)`). Because our SDP bounds are floating-point `CLARABEL` solutions without interval/rational rounding, the numerical values in Section 6 should be read as accurate to $\sim 10^{-3}$ rather than strictly certified rational bounds. By contrast, **Theorems 1–3 and the Corollary are 100% exact symbolic + 40-digit `mpmath` results**, completely independent of floating-point SDP solving.
2. **Incomplete cutting-plane convergence on `M1free` `(6,4)`:** Both `gggg_N32_M1free_k6_n4` (`MAX_ITER(optimal)`, `-66.5509`, `OOS=-7.58e-7`) and `cpld_N32_M1free_k6_n4` (`MAX_ITER(optimal_inaccurate)`, `-125.3444`, `OOS=-1.78e-6`, `het_state_min=-5.15e-6`) hit `max_iter=20` before reaching `tol_oos=5e-7`, so these `M1free` numbers are preliminary rather than converged bounds.
3. **Primal gap at $N = 32$:** While Theorems 1–3 rigorously rule out *any* dual upper bound on $8\pi G M^2 / g_{\mathrm{YM}}^2$ in the linearized 4-pt system, we have an explicit closed-form $g_{\mathrm{YM}} = 0, G > 0$ primal amplitude only for $n_V \le 16$ in $D=10$ ($n_V \le 15$ with $n_H = 1$) and $n_V \le 24$ in $D=4$ — not for $SO(32)$ ($n_V = 496$) or $E_8$ ($n_V = 248$).
4. **External polarization & crossing scope:** We did not include the full 10D $SO(8)$ spinning external-graviton helicity matrix. Regarding a possible $k=0$ $s \leftrightarrow t$ crossing sum rule $X_0$ coupling $ghgh(+-)$ to $gghh(+-)$ (shifting $W_{gh}^o = 2 h_K + h_X$ and $W_{12}^{\mathrm{singlet}} = -h_X$): even adding such a constraint still fails to evade Theorem 3, because $c_G = 0 \implies h_C \equiv 0 \implies W_{22}^{\mathrm{singlet}} \equiv 0 \implies W_{12}^{\mathrm{singlet}} = -h_X \equiv 0 \implies h_K \equiv 0$ (and $h_D \ge 0, h_C \ge 0$ rely only on $gggg$ and $hhhh$ and are unaffected).
5. **$SO(3)$ excluded:** Theorems 1–2 assume $N \ge 4$ (for $SO(3)$, irreps $R = 2, 4, 6$ do not exist).
6. **Subtlety in `D = 10` singlet projection:** The naive fixed-$e^i$ Gegenbauer projection of the $n_H = 1$ singlet block fails $SO(32)$ heterotic at $(2,0)$ and $(3,0)$ in $D=10$ (though passing in $D=4, 6, 8, 9$); a proper $SO(9)$-covariant partial-wave decomposition for 10D graviton-dilaton states was not constructed.

### Still open
- Does a primal $g_{\mathrm{YM}} = 0, G > 0$ tree-level 4-pt amplitude exist for $SO(32)$ ($n_V = 496$) and $E_8$ ($n_V = 248$) in $D=10$ (which would upgrade the dual no-go theorem to an exact primal supremum $+\infty$)?
- Does adding 5- and 6-point nonlinear factorization (extending [arXiv:2610.12318](https://arxiv.org/abs/2610.12318) to external gravitons and 10D $\mathcal{N}=(1,0)$), Green–Schwarz anomaly cancellation, or the full $SO(8)$ external-graviton matrix yield a finite upper bound on $G M^2 / g_{\mathrm{YM}}^2$?
- Check whether $ghgh(+-)\leftrightarrow gghh(+-)$ crossing yields any extra $k=0$ sum rules restricting $h_K(b)$ (and verify $O(m^2)$ / $O(1)$ scaling of $gggh$ in full 10D spinning kinematics).
- Push `M1free` `(6,4)` past `max_iter=20` (with higher-precision solving) and refine the cutting-plane grid / add rational rounding for the numerical $g_0^{(2)}/(8\pi G M^2)$ bounds.

---

## 9. Artifacts & Exact Reproduction Command

All files live in `submission/PC-004192/` (zero `.tmp/` dependencies):
- [heterotic_and_sumrules.py](file://heterotic_and_sumrules.py) (`34K`) $\to$ [heterotic_summary.json](file://heterotic_summary.json) (`9.2K`)
- [prove_nogo.py](file://prove_nogo.py) (`11K`) $\to$ [nogo_certificates.json](file://nogo_certificates.json) (`3.1K`)
- [coupled_bootstrap_numerics.py](file://coupled_bootstrap_numerics.py) (`34K`) $\to$ [bootstrap_results.json](file://bootstrap_results.json) (`13K`), [dual_certs.npz](file://dual_certs.npz) (`33K`)
- [verify_certificates.py](file://verify_certificates.py) (`19K`) $\to$ [verification_report.json](file://verification_report.json) (`3.9K`)

**Exact reproduction command** (exit code `0`, `~5.5–6.5 min`, 1 CPU core, `< 2 GB` RAM; the rerun of `coupled_bootstrap_numerics.py && verify_certificates.py` after the two singlet-block fixes completed in `5m32s`):
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-004192/heterotic_and_sumrules.py && \
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-004192/prove_nogo.py && \
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-004192/coupled_bootstrap_numerics.py && \
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-004192/verify_certificates.py
```
