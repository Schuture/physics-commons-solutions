# Dynamical Black-Hole Entropy at Second Order and Finite Departures in Einstein–Gauss–Bonnet Gravity

**Problem:** PC-007553 — *Dynamical black-hole entropy far from equilibrium in higher-curvature gravity*  
**Verdict:** `partial`  
**Reproduction:** `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 reproduce.py` (writes `results_data.json` in this directory; runtime ~20–60 s on 1 CPU thread).

---

## 1. Summary of Main Results

We address the problem of assigning a covariant, background-generator-free dynamical entropy to horizon cross-sections in higher-curvature gravity—specifically in $d \ge 5$ Einstein–Gauss–Bonnet (EGB) gravity (and, for our second-order vacuum E-MOTS identity, in general Lovelock gravity), executing the problem's entry point of extending the Hollands–Wald–Zhang (HWZ) entropy (`arXiv:2402.00818`) to second order in perturbations and testing the generator-free entropic marginally outer trapped surface (E-MOTS) proposal of Furugori et al. (`arXiv:2507.14105`) beyond linear order and at finite departures from stationarity.

Our concrete, symbolically and numerically verified results are:

1. **Exact nonlinear HWZ entropy and $O(\epsilon^2)$ mismatch in 5D EGB (Theorem 1).** Evaluating HWZ's covariant phase-space prescription $\mathbf{S}_{\mathrm{HWZ}} = \frac{2\pi}{\kappa}(\mathbf{Q}[\xi] - \xi\cdot\mathbf{B}_{\mathcal{H}})$ directly in affinely parameterized Gaussian null coordinates (GNC) with $\xi = \kappa(v\partial_v - r\partial_r)$ for triaxial Bianchi-IX $S^3$ (nonzero intrinsic curvature $\mathcal{R}[\mu]$ and shear) and planar anisotropic horizons yields the exact nonlinear density $s_{\mathrm{HWZ}}^{\mathrm{EGB}}$ and its exact difference from $(1-v\partial_v) s_{\mathrm{JM}}$. All extrinsic $K_{AB}\bar{K}_{CD}$ terms cancel identically at $O(\epsilon)$ on any stationary Killing horizon ($\bar{K}_{AB}^{(0)} = v\bar{k}_{AB}$), recovering $(1-v\partial_v)S_{\mathrm{JM}}$; at $O(\epsilon^2)$, a nonzero remainder survives on both planar and curved horizons.
2. **Exact $O(\epsilon^2)$ modified canonical energy flux $\mathbf{e}_G^{\mathrm{EGB}}$ and $O(\alpha_{\mathrm{GB}})$ second-law violation of $S_{\mathrm{HWZ}}^{\mathrm{EGB}}$ (Theorem 2).** Eliminating the radial-derivative perturbation $\partial_v \delta\bar{K}$ via the linearized spatial EGB equation gives exact closed-form on-shell expressions for $\mathbf{e}_G^{\mathrm{EGB}}$ on both (a) a 5D planar AdS–EGB black brane ($\lambda_{\mathrm{AdS}} = -\frac{4}{3}\Lambda\alpha_{\mathrm{GB}} = 4\tilde\alpha/L_{\mathrm{AdS}}^2 \in [0,1]$) and (b) a 5D asymptotically flat Boulware–Deser black hole with triaxial Bianchi-IX $S^3$ shear wave ($\lambda = \alpha_{\mathrm{GB}}/r_h^2 \ge 0$, exact to all orders in $\lambda$). For compactly supported shear pulses, the **integrated** entropy change is strictly positive for all physical couplings ($\frac{2}{1+4\lambda}\int v(h_0')^2 dv$ in 5D BD; $2(1-\lambda_{\mathrm{AdS}})\int v(h_0')^2 dv$ in planar AdS–EGB), matching the Jacobson–Myers (JM) equilibrium shift. However, the **local** flux $e_G^{\mathrm{EGB}}(v)$ turns strictly negative already at $O(\lambda^1) = O(\ell_{\mathrm{UV}}^2/r_h^2)$—even for arbitrarily small $\lambda > 0$ and bounded-derivative $C^4$ compactly supported pulses deep inside the EFT regime (near turning points $h_0'(v_*)=0, h_0''(v_*)\ne 0$).
3. **Generator-free covariant E-MOTS prescription: Second-Order Vacuum Identity and sharp EFT vs. exact separation (Theorem 3).** Define $S_{\mathrm{dyn}}^{\mathrm{E\text{-}MOTS}}[\mathcal{C}] \equiv S_{\mathrm{JM}}[\mathcal{T}[\mathcal{C}]]$, where $\mathcal{T}[\mathcal{C}]$ solves the JM E-MOTS condition $\Theta_+^{\mathrm{JM}} = (\mu^{AB} - 4\alpha_{\mathrm{GB}}\mathcal{G}^{AB}[\mu]) K_{AB}^{(\ell)} = 0$ on the unique past-directed ingoing null hypersurface $\mathcal{N}_{\mathcal{C}}^-$ orthogonal to $\mathcal{C}$ (using no background Killing vector $\xi^a$ and invariant under boost rescalings $v \to f(x)v$, $r \to r/f(x)$). We prove that for **all vacuum perturbations of any stationary bifurcate Killing horizon** in $d \ge 5$ EGB (and any Lovelock theory, by the contracted Bianchi identity $D_A E_{\mathrm{L}}^{AB}[\mu]=0$, allowing arbitrary inhomogeneity and $\beta_A \ne 0$, under future stationarity and trivial kernel of the stability operator $\mathcal{W}_{\mathrm{JM}}$),
   $$S_{\mathrm{JM},[2]}[\mathcal{T}_v] = (1 - v\partial_v)\,S_{\mathrm{JM},[2]}[\mathcal{C}_v].$$
   On the 5D asymptotically flat BD triaxial Bianchi-IX $S^3$ shear wave, all $O(\lambda^2)$ curvature-shear terms cancel identically in the rate, yielding the exact all-orders-in-$\lambda$ expression
   $$\frac{d}{dv} S_{\mathrm{JM},[2]}[\mathcal{T}_v] = \frac{\Omega_3 r_h^3}{4G}\,2v\left[(h_0')^2 + \frac{4\lambda}{1+4\lambda} v h_0' h_0''\right] \ge -\frac{\Omega_3 r_h^3}{4G}\,8v\left(\frac{\lambda}{1+4\lambda}\right)^2 (v h_0'')^2.$$
   Hence, **modulo $O(\lambda^2) = O(\ell_{\mathrm{UV}}^4)$ (the EFT sense)**, $S_{\mathrm{JM}}[\mathcal{T}_v]$ obeys the second law at $O(\epsilon^2)$, in sharp contrast to both $S_{\mathrm{HWZ}}[\mathcal{C}_v]$ and the standard-MOTS entropy $S_{\mathrm{JM}}[\mathcal{A}_v]$, which both violate it at $O(\lambda^1)$. Conversely, in **exact** 5D EGB ($\lambda > 0$ finite), even $S_{\mathrm{JM}}[\mathcal{T}_v]$ violates local monotonicity near turning points of $h_0'(v)$ (or for exponentially decaying shear $\sigma_t = \partial_t h_0$ with $\partial_t\ln|\sigma_t| < -\frac{1+4\lambda}{4\lambda}\kappa$), and on unrestricted bent cuts $v = \psi(z)$ the tilted ingoing null normal develops a focal point at $\psi''(z) = 3c_0\psi(z)$, reflecting the same shear–bending mechanism as Suryaatmadja–Mann (`arXiv:2611.03970`).
4. **Exact finite-departure test: spherical Vaidya–Boulware–Deser (VBD) in $d \ge 5$.** For arbitrarily large finite mass changes $m(v)$ (arbitrary $\alpha_{\mathrm{GB}} \ge 0$ on the Einstein branch, arbitrary $\Lambda$), the JM E-MOTS coincides identically with the apparent horizon $f(v, r_{\mathrm{AH}}(v)) = 0$ and obeys both the exact finite-departure dynamical-horizon first law $\frac{\kappa_{\mathrm{DH}}(v)}{2\pi}\frac{d S_{\mathrm{JM}}[\mathcal{T}_v]}{dv} = \frac{dM_{\mathrm{MS}}}{dv} = \int_{\mathcal{T}_v} T_{vv}\,dA$ (verified symbolically for $d=5,6,7$ and numerically for $500\%$ accretion) and a non-perturbative second law under the null energy condition ($T_{vv} \ge 0$). At $O(\epsilon^2)$ in 5D VBD, where $\delta^1\theta \ne 0$ (matter-sourced), $S_{\mathrm{HWZ}}[\mathcal{C}_v]$ differs from $S_{\mathrm{JM}}[\mathcal{T}_v]$ during dynamical accretion even at $\alpha_{\mathrm{GB}} = 0$ (vanishing in stationary eras), and the exact balance law contains the expected $-\frac{2}{3} r_0^4 \theta_1^2/\kappa$ Raychaudhuri term at $\alpha_{\mathrm{GB}}=0$ plus explicit $\alpha_{\mathrm{GB}}$-dependent terms.

These results do **not** settle the full open question for arbitrary higher-curvature (non-Lovelock) Lagrangians or generic far-from-equilibrium non-spherical horizons (where existence/uniqueness of E-MOTS and monotonicity fail in exact theory or remain unproved). The verdict is therefore `partial`.

---

## 2. Setup, Conventions, and Relation to Prior Literature

We use signature $(-,+,+,\dots,+)$ and Wald's curvature conventions (`arXiv:2402.00818`):
$$R^d{}_{cab} = \partial_a \Gamma^d_{bc} - \partial_b \Gamma^d_{ac} + \Gamma^d_{ae}\Gamma^e_{bc} - \Gamma^d_{be}\Gamma^e_{ac}, \qquad R_{cb} = R^a{}_{cab}, \qquad R = g^{cb} R_{cb},$$
so that a round $S^2$ of radius $a$ has $R = +2/a^2$. The $d$-dimensional EGB Lagrangian $d$-form is
$$\mathbf{L} = \frac{1}{16\pi G}\boldsymbol{\epsilon}\left(R - 2\Lambda + \alpha_{\mathrm{GB}}\mathcal{G}\right), \qquad \mathcal{G} = R_{abcd}R^{abcd} - 4R_{ab}R^{ab} + R^2.$$
In $d$ dimensions we set $\tilde\alpha \equiv (d-3)(d-4)\alpha_{\mathrm{GB}}$, so $\tilde\alpha = 2\alpha_{\mathrm{GB}}$ in $d=5$. The coupling in Davies–Reall (`arXiv:2212.09777`, Eq. (45)–(46)) satisfies $kl^2 = 4\alpha_{\mathrm{GB}}$, giving $s_{\mathrm{IWW}}^v = 1 + \frac{1}{2}kl^2 \mathcal{R}[\mu] = 1 + 2\alpha_{\mathrm{GB}}\mathcal{R}[\mu] = s_{\mathrm{JM}}$.

Define the Lovelock tensor
$$P^{abcd} \equiv \frac{\partial\mathcal{G}}{\partial R_{abcd}} = 2R^{abcd} - 2(g^{ac}R^{bd} - g^{ad}R^{bc} - g^{bc}R^{ad} + g^{bd}R^{ac}) + R(g^{ac}g^{bd} - g^{ad}g^{bc}),$$
which satisfies $P^{abcd}R_{abcd} = 2\mathcal{G}$ and the exact divergence-free identity $\nabla_d P^{abcd} = 0$. The vacuum field equations are $E_{ab} \equiv G_{ab} + \Lambda g_{ab} + \alpha_{\mathrm{GB}} H_{ab} = 8\pi G T_{ab}$, where $H^a{}_b = P^{acde}R_{bcde} - \frac{1}{2}\delta^a_b \mathcal{G}$.

Specializing HWZ (`arXiv:2402.00818`, Eqs. (96)–(98)) to Gauss–Bonnet ($\alpha_1=1, \alpha_2=-4, \alpha_3=1$, where $\nabla_f P^{cdmf}=0$ eliminates the $\xi_m\nabla R$ term in $\mathbf{Q}$):
$$\theta^{\mathrm{GB}}_{a_1\cdots a_{d-1}} = \frac{\alpha_{\mathrm{GB}}}{8\pi G}\,\epsilon_{m a_1\cdots a_{d-1}} P^{mbcd}\nabla_d\delta g_{bc},$$
$$Q^{\mathrm{GB}}_{a_1\cdots a_{d-2}} = -\frac{\alpha_{\mathrm{GB}}}{16\pi G}\,\epsilon_{cd a_1\cdots a_{d-2}} P^{cdef}\nabla_{[e}\xi_{f]},$$
$$B^{\mathrm{GB}}_{\mathcal{H}\,a_1\cdots a_{d-1}} = \frac{\alpha_{\mathrm{GB}}}{8\pi G}\,N^f \epsilon_{f a_1\cdots a_{d-1}} P^{abcd}\xi_a N_d \mathscr{L}_\xi g_{bc}.$$
(Note: the sign typo noted in HWZ fn. 11 for the older formula of $\boldsymbol{\theta}_{\mathrm{GB}}$ is avoided here because we derive $\boldsymbol{\theta}, \mathbf{Q}, \mathbf{B}_{\mathcal{H}}$ directly from $P^{abcd}$ and verify both $P^{abcd}R_{abcd}=2\mathcal{G}$ and the Noether identity symbolically.)

In affinely parameterized GNC adapted to a smooth null horizon $\mathcal{H}$ at $r=0$,
$$ds^2 = -r^2\alpha\,dv^2 + 2\,dv\,dr + 2r\beta_A\,dv\,dx^A + \mu_{AB}\,dx^A dx^B,$$
(note HWZ Eq. (81) uses $\beta_A^{\mathrm{HWZ}} = -\beta_A$), we take the HWZ vector field $\xi^a = \kappa\big[v(\partial_v)^a - r(\partial_r)^a\big]$ and transverse null normal $N^a \mathrel{\hat{=}} \kappa^{-1}[\nabla^a\log v + \frac{1}{2}\beta^a - \frac{1}{8}v\beta^2 k^a]$ with $N^a\xi_a \mathrel{\hat{=}} 1$ (HWZ Eqs. (82), (194)). On a constant-$v$ cross-section $\mathcal{C}_v$ with $K_{AB} = \frac{1}{2}\partial_v\mu_{AB}$ and $\bar{K}_{AB} = \frac{1}{2}\partial_r\mu_{AB}$, the HWZ entropy is
$$S_{\mathrm{HWZ}}[\mathcal{C}_v] = \frac{2\pi}{\kappa}\int_{\mathcal{C}_v} (\mathbf{Q}[\xi] - \xi\cdot\mathbf{B}_{\mathcal{H}}) = \frac{1}{4G}\int_{\mathcal{C}_v} d^{d-2}x\,\sqrt{\mu}\,s_{\mathrm{HWZ}}.$$

**Notation for perturbation expansions.** For any 1-parameter family $X(\epsilon) = X^{(0)} + \epsilon X^{(1)} + \epsilon^2 X_{[2]} + O(\epsilon^3)$, we write $X_{[2]} = \frac{1}{2}\delta^2 X$ for the coefficient of $\epsilon^2$, matching the standard convention $\delta^2 X \equiv \frac{d^2 X}{d\epsilon^2}\big|_{\epsilon=0}$.

**Comparison with recent work (2024–2026).**
- HWZ (`arXiv:2402.00818`) treated second-order vacuum perturbations only in Einstein gravity, obtaining $\mathbf{e}_G = \frac{1}{4\pi G}(\kappa V)^2 \delta\sigma_{cd}\delta\sigma^{cd}\,\boldsymbol{\epsilon}^{(d-1)} \ge 0$ (in $G=1$ units in their Eq. (113)).
- Fu, Ji, Zhou, and Cao (`arXiv:2606.16757`, `arXiv:2607.12794`) extended second-order analyses with matter to Einstein and Einstein–Maxwell gravity, explicitly leaving higher-curvature and AdS theories open.
- Kong, Tian, Zhang, and Zhao (`arXiv:2412.00647`) treated $f(R)$ and canonical scalar–tensor theories via conformal mapping to Einstein gravity; EGB gravity is not conformally equivalent to Einstein gravity.
- Ashtekar, Paraizo, and Shu (`arXiv:2512.11659`, `arXiv:2604.00170`) formulated finite-departure dynamical-horizon first laws in Einstein gravity.
- Davies and Reall (`arXiv:2212.09777`, `arXiv:2312.07659`) proved a non-perturbative second law in EFT order-by-order in derivatives using GNC (gauge-invariant for $N \le 6$ derivatives), reducing at linear order to $S_{\mathrm{Wall}} = S_{\mathrm{JM}}$ on $\mathcal{C}_v$ rather than $(1-v\partial_v)S_{\mathrm{JM}}$.
- Furugori, Nishii, Yoshida, and Yoshimura (`arXiv:2507.14105`, Eq. (4.66)) proved $S_{\mathrm{HWZ}}[\mathcal{C}_v] = S_{\mathrm{Wall}}[\mathcal{T}_v] + O(\epsilon^2)$ on an E-MOTS $\mathcal{T}_v$ in any diffeomorphism-invariant theory.
- Bhattacharyya, Biswas, and Kundu (`arXiv:2607.27732`) compared $S_{\mathrm{Wall}}$ and $S_{\mathrm{dyn}}$ at linear order (with Riemann-squared example) and demonstrated nonlinear mismatch in a toy model.
- Suryaatmadja and Mann (`arXiv:2611.03970`) proved that in exact 5D EGB no smooth cut-local covariant entropy density with Jacobson–Myers stationary normalization is monotone between every ordered pair of event-horizon cuts, with the obstruction entering at $O(\epsilon^2)$.
- Additional related work consulted: Visser & Yan (`arXiv:2403.07140`, `arXiv:2510.20747`), Jia, Qi & Gao (`arXiv:2509.05700`), Mondal & Prabhu (`arXiv:2603.02320`), and Wald in `arXiv:2410.14414`.

---

## 3. Theorem 1: Exact Nonlinear HWZ Entropy in 5D EGB

Consider the 5D triaxial Bianchi-IX $S^3$ horizon metric in affinely parameterized GNC,
$$ds^2 = -r^2\alpha(v,r)\,dv^2 + 2\,dv\,dr + \sum_{i=1}^3 L_i(v,r)^2 (\sigma^i)^2,$$
where the left-invariant $SU(2)$ 1-forms satisfy $d\sigma^1 = -2\sigma^2\wedge\sigma^3$ (cyclic), so a round $S^3$ of radius $r_h$ corresponds to $L_1=L_2=L_3=r_h$ with intrinsic scalar curvature $\mathcal{R}[S^3] = 6/r_h^2$. (The planar anisotropic limit is obtained as $L_i \to \infty$ at fixed $K_i = \partial_v\ln L_i$, $\bar{K}_i = \partial_r\ln L_i$, setting intrinsic curvatures to zero.) Let $K_{vr,i} \equiv \partial_v\partial_r \ln L_i|_{r=0} = \partial_v \bar{K}_i|_{r=0}$.

Using the null-spatial Cartan coframe $e^0 = dv$, $e^1 = dr - \frac{1}{2}r^2\alpha\,dv$, $e^{i+1} = L_i \sigma^i$ (verified in `reproduce.py`, passing $P^{abcd}R_{abcd}=2\mathcal{G}$ and exact vanishing of $E_{ab}|_{r=0}$ on the 5D Boulware–Deser black hole), we obtain:

1. **Iyer–Wald / Noether-charge component:**
   $$P^{vrvr}\big|_{r=0} = -\mathcal{R}[\mu] + 2\left(\theta\bar\theta - K_{AB}\bar{K}^{AB}\right),$$
   where $\theta = \sum_i K_i$, $\bar\theta = \sum_i \bar{K}_i$, and $\mathcal{R}[\mu] = \frac{4(L_1^2L_2^2+L_2^2L_3^2+L_3^2L_1^2) - 2(L_1^4+L_2^4+L_3^4)}{L_1^2L_2^2L_3^2}$.
   In contrast to the boost-weight-zero Jacobson–Myers density $s_{\mathrm{JM}} = 1 + 2\alpha_{\mathrm{GB}}\mathcal{R}[\mu]$, the raw Noether-charge density $1 - 2\alpha_{\mathrm{GB}}P^{vrvr} = s_{\mathrm{JM}} - 4\alpha_{\mathrm{GB}}(\theta\bar\theta - K_{AB}\bar{K}^{AB})$ contains an explicit $O(\epsilon)$ extrinsic term whenever $\bar{K}_{AB}^{(0)} \ne 0$. (In 5D spherical Vaidya–Boulware–Deser with $f=1-X$, we independently obtain $P^{vrvr} = -6X/r^2 = -\mathcal{R}[q] + 6f/r^2$, confirming the same extrinsic term on non-null or non-stationary spheres.)

2. **Exact $\mathbf{B}_{\mathcal{H}}$ contribution:**
   With $\mathcal{B}_{\mathrm{GB}} \equiv \sum_{i=1}^3 P^{r,i+1,i+1,v} K_i\big|_{r=0}$, we find
   $$\mathcal{B}_{\mathrm{GB}} = 2\,\mathcal{G}^{AB}[\mu]\,K_{AB} + 2\sum_{i\ne j} K_i K_{vr,j} + 2\sum_{i\ne j} K_i K_j(\bar{K}_i + \bar{K}_j) + 4(K_1 K_2\bar{K}_3 + K_1 K_3\bar{K}_2 + K_2 K_3\bar{K}_1).$$
   Here the first term reproduces the exact $v$-derivative of the JM density, $\frac{1}{\sqrt{\mu}}\partial_v(\sqrt{\mu}\,s_{\mathrm{JM}}) = \theta - 4\alpha_{\mathrm{GB}}\mathcal{G}^{AB}[\mu]K_{AB}$, so that
   $$(1 - v\partial_v) s_{\mathrm{JM}} = 1 - v\theta + 2\alpha_{\mathrm{GB}}\left(\mathcal{R}[\mu] + 2v\,\mathcal{G}^{AB}[\mu]K_{AB}\right).$$

3. **Exact nonlinear HWZ entropy and remainder:**
   Combining $s_{\mathrm{HWZ}}^{\mathrm{EGB}} = 1 - v\theta - 2\alpha_{\mathrm{GB}} P^{vrvr} + 2\alpha_{\mathrm{GB}} v \mathcal{B}_{\mathrm{GB}}$, the exact nonlinear remainder relative to $(1-v\partial_v)s_{\mathrm{JM}}$ is
   $$s_{\mathrm{HWZ}}^{\mathrm{EGB}} - (1 - v\partial_v) s_{\mathrm{JM}} = 4\alpha_{\mathrm{GB}}\left[\sum_{i\ne j} K_i\big(v K_{vr,j} - \bar{K}_j\big) + v\sum_{\mathrm{cyc}} K_i K_j\big(\bar{K}_i + \bar{K}_j + 2\bar{K}_k\big)\right].$$
   **Exact $O(\epsilon)$ cancellation.** On any stationary bifurcate Killing horizon in affinely parameterized GNC, $\mu_{AB}^{(0)} = \mu_{AB}^{(0)}(rv,x)$, so $\bar{K}_j^{(0)} = v\bar{k}_j$ and $K_{vr,j}^{(0)} = \bar{k}_j$ with $vK_{vr,j}^{(0)} - \bar{K}_j^{(0)} = 0$, while $K_i^{(0)} = 0$. Therefore:
   - At $O(1)$: $s_{\mathrm{HWZ}}^{(0)} = s_{\mathrm{JM}}^{(0)} = s_{\mathrm{Wald}}$.
   - At $O(\epsilon)$: $s_{\mathrm{HWZ}}^{(1)} = (1-v\partial_v) s_{\mathrm{JM}}^{(1)}$ identically (all $v\bar{k}_j K_i^{(1)}$ terms cancel between $Q^{rv}$ and $v\mathcal{B}_{\mathrm{GB}}$).
   - At $O(\epsilon^2)$: $K_i^{(1)}(vK_{vr,j}^{(1)} - \bar{K}_j^{(1)})$ and $v K_i^{(1)} K_j^{(1)} \bar{K}_k^{(0)}$ are **generically nonzero**, yielding an explicit $O(\epsilon^2)$ discrepancy between $S_{\mathrm{HWZ}}^{\mathrm{EGB}}$ and $(1-v\partial_v)S_{\mathrm{JM}}$.

*(Cross-check of factor-of-2 normalization.)* In GR ($\alpha_{\mathrm{GB}}=0$), for a pure shear perturbation $K_1^{(1)} = -K_2^{(1)} = h_0'(v)$, $K_3^{(1)}=0$, we have $\delta\sigma_{AB}\delta\sigma^{AB} = 2(h_0')^2$, and the balance law $\frac{1}{\sqrt{\mu}}\partial_v(\sqrt{\mu}s_{\mathrm{HWZ}}) = vE_{vv}^{\mathrm{EGB}} + \frac{e_G^{\mathrm{EGB}}}{\kappa v}$ gives $S_{\mathrm{HWZ},[2]}'(v) = 2v(h_0')^2 = v\,\delta\sigma_{AB}\delta\sigma^{AB}$ (so $\delta^2 S_{\mathrm{HWZ}}' = 2S_{\mathrm{HWZ},[2]}' = \frac{1}{2G}\int v\,\delta\sigma^2\,dA$, matching HWZ Eq. (113)–(114) $\frac{2\pi}{\kappa}\mathbf{e}_G = \frac{1}{2G}V\delta\sigma^2 dV\wedge\boldsymbol{\epsilon}_{\mathcal{C}}$).

---

## 4. Theorem 2: Exact Second-Order Modified Canonical Energy Flux $e_G^{\mathrm{EGB}}$ and $O(\alpha_{\mathrm{GB}})$ Second-Law Violation

We evaluate the exact vacuum balance law $\frac{1}{\sqrt{\mu}}\partial_v(\sqrt{\mu}s_{\mathrm{HWZ}}^{\mathrm{EGB}}) = vE_{vv}^{\mathrm{EGB}} + \frac{e_G^{\mathrm{EGB}}}{\kappa v}$ on two exact 1-parameter families of sheared vacuum perturbations ($L_1 = L_{\mathrm{bg}} e^{\epsilon h}$, $L_2 = L_{\mathrm{bg}} e^{-\epsilon h}$, $L_3 = L_{\mathrm{bg}}$, with $h(v,r)|_{r=0}=h_0(v)$, $\partial_r h|_{r=0}=h_1(v)$, and an $O(\epsilon^2)$ isotropic mode $U_0(v)$ enforcing $E_{vv}^{(2)} = 0$). By $1\leftrightarrow 2$ symmetry, $E_{vv}^{(1)}=E_{vr}^{(1)}=E_{rr}^{(1)}=E_{33}^{(1)}=0$ and $s_{\mathrm{HWZ}}^{(1)}=0$ identically, while $E_{11}^{(1)} = -E_{22}^{(1)} = 0$ uniquely fixes $h_1'(v) = \partial_v\partial_r h|_{r=0}$.

### 4.1 5D Planar AdS–EGB Black Brane ($\Lambda < 0$)

For $f(r_a) = \frac{r_a^2}{2\tilde\alpha}\big(1 - \sqrt{1 + 4\tilde\alpha(\frac{\Lambda}{6} - \frac{m}{r_a^4})}\big)$ with horizon at $f(r_h)=0$, $\Lambda = -6/L_{\mathrm{AdS}}^2$, $\tilde\alpha = 2\alpha_{\mathrm{GB}}$, define the dimensionless coupling $\lambda_{\mathrm{AdS}} \equiv -\frac{4}{3}\Lambda\alpha_{\mathrm{GB}} = \frac{4\tilde\alpha}{L_{\mathrm{AdS}}^2} \in [0,1]$ ($\lambda_{\mathrm{AdS}}=1$ is the Chern–Simons point). In GNC, $r_a = r_h + \kappa v r$ with $\kappa = -\frac{1}{3}\Lambda r_h$, $c_0 \equiv \kappa/r_h = -\Lambda/3 = 2/L_{\mathrm{AdS}}^2 > 0$, and $a_0 = \frac{1}{2}f''(r_h) = -c_0(1-2\lambda_{\mathrm{AdS}})$.

Symbolic elimination (verified both directly and as the $r_h \to \infty$ limit of Bianchi-IX in `reproduce.py`) gives:
- **Linearized spatial equation $E_{11}^{(1)} = 0$** (for $\lambda_{\mathrm{AdS}} \ne 1$):
  $$h_1'(v) = -\frac{c_0}{2}(3 + 2\lambda_{\mathrm{AdS}})\,v\,h_0'(v).$$
  (At $\lambda_{\mathrm{AdS}}=0$, $2h_1' + 3c_0 v h_0' = 0$ reproduces the horizon limit of $\Box h = 0$ on planar AdS$_5$-Schwarzschild.)
- **Second-order Raychaudhuri–GB equation** ($U_0''(v) = E_{vv,[2]}^{(h)}$):
  $$-E_{vv,[2]}^{(h)} = 2(h_0')^2 + 2\lambda_{\mathrm{AdS}}\,v\,h_0' h_0''.$$
- **Second-order HWZ entropy density** (normalized by $\mathrm{Vol}_3 r_h^3/(4G)$, shear part):
  $$s_{\mathrm{HWZ},[2]}^{\mathrm{shear}} = \lambda_{\mathrm{AdS}}(2\lambda_{\mathrm{AdS}} - 1)\,v^2 (h_0')^2 + \frac{2\lambda_{\mathrm{AdS}}}{c_0}\,h_1 h_0'.$$
- **Exact modified canonical energy flux** ($f_{\mathrm{flux}} \equiv e_{G,[2]}^{\mathrm{EGB}}/(\kappa v) = \partial_v s_{\mathrm{HWZ},[2]}^{\mathrm{shear}} - v E_{vv,[2]}^{(h)}$, independent of all $\delta^2 g$ modes):
  $$f_{\mathrm{flux}}^{\mathrm{planar}}(v) = (2 - 5\lambda_{\mathrm{AdS}} + 2\lambda_{\mathrm{AdS}}^2)\,v(h_0')^2 + 4\lambda_{\mathrm{AdS}}^2\,v^2 h_0' h_0'' + \frac{2\lambda_{\mathrm{AdS}}}{c_0}\,h_1 h_0''.$$
  (Equivalently, rewriting $2\lambda_{\mathrm{AdS}}^2 v^2 \partial_v((h_0')^2)$ and $\frac{2\lambda_{\mathrm{AdS}}}{c_0}\partial_v(h_1 h_0')$ as total derivatives separates out $2(1-\lambda_{\mathrm{AdS}})v(h_0')^2$.)
- **Total integrated entropy change** for any smooth shear pulse with $h_0' = 0$ at $v_1, v_2$: integrating $v^2\partial_v((h_0')^2)$ and $\partial_v(h_1 h_0')$ by parts gives
  $$\Delta S_{\mathrm{HWZ},[2]}^{\mathrm{planar}} = \Delta S_{\mathrm{JM},[2]}^{\mathrm{planar}} = \frac{\mathrm{Vol}_3 r_h^3}{4G}\,2(1 - \lambda_{\mathrm{AdS}})\int_{v_1}^{v_2} dv\,v\,(h_0')^2 \ge 0 \quad (0 \le \lambda_{\mathrm{AdS}} \le 1).$$
- **Local negativity at $O(\lambda_{\mathrm{AdS}})$:** At any turning point $v_*$ where $h_0'(v_*) = 0$ and $h_0''(v_*) \ne 0$, $f_{\mathrm{flux}}^{\mathrm{planar}}(v_*) = \frac{2\lambda_{\mathrm{AdS}}}{c_0} h_1(v_*) h_0''(v_*) = 8\alpha_{\mathrm{GB}} h_1(v_*) h_0''(v_*)$. Integrating $h_1'(v)$ from $v_*$ to $\infty$ with future stationary condition $h_1(\infty)=0$ gives $h_1(v_*) = -\frac{c_0}{2}(3+2\lambda_{\mathrm{AdS}})\big[v_* h_0(v_*) + \int_{v_*}^\infty h_0\,dv\big]$. For any nonnegative double-bump pulse with a positive local minimum at $v_*$ ($h_0(v_*)>0, h_0'(v_*)=0, h_0''(v_*)>0$), we have $h_1(v_*) < 0$ and $h_0''(v_*) > 0$, so $f_{\mathrm{flux}}^{\mathrm{planar}}(v_*) < 0$ strictly at $O(\lambda_{\mathrm{AdS}}^1)$ for every $\lambda_{\mathrm{AdS}} \in (0,1)$, regardless of how small $\lambda_{\mathrm{AdS}}$ is or how slowly $h_0$ varies.

### 4.2 5D Asymptotically Flat Boulware–Deser Black Hole ($\Lambda = 0$, all $\lambda = \alpha_{\mathrm{GB}}/r_h^2 \ge 0$)

For the exact 5D BD black hole ($m = r_h^2 + 2\alpha_{\mathrm{GB}}$), define $\lambda \equiv \alpha_{\mathrm{GB}}/r_h^2 \in [0,\infty)$ (the horizon exists for all $\lambda \ge 0$). Then $\kappa = \frac{1}{r_h(1+4\lambda)}$, $c_0 = \frac{1}{r_h^2(1+4\lambda)}$, and $a_0 = \frac{16\lambda^2 - 3}{r_h^2(1+4\lambda)^3}$. With the triaxial Bianchi-IX $S^3$ shear wave (exact same symmetry class as `arXiv:2611.03970`), `reproduce.py` verifies identically:
- **Linearized spatial equation $E_{11}^{(1)} = 0$:**
  $$h_1'(v) = \frac{8(1+4\lambda)(1+24\lambda+48\lambda^2)\,h_0 - (3+40\lambda+80\lambda^2)\,v h_0'}{2r_h^2(1+4\lambda)^3}.$$
  At $\lambda = 0$ (5D Schwarzschild–Tangherlini), $h_1' = (8h_0 - 3vh_0')/(2r_h^2)$, matching $\delta\mathcal{R}_{11} = +8h_0/r_h^2$.
- **Second-order Raychaudhuri–GB equation** ($-(1+4\lambda)U_0'' + E_{vv,[2]}^{(h)} = 0$):
  $$U_0''(v) = \frac{-2\big[(1 - 28\lambda - 128\lambda^2)(h_0')^2 - 32\lambda(1+4\lambda)h_0 h_0'' + 4\lambda v h_0' h_0''\big]}{(1+4\lambda)^2}.$$
- **Exact second-order HWZ entropy density** (normalized by $\Omega_3 r_h^3/(4G)$, with $S_{\mathrm{HWZ},[2]} = (1+4\lambda)(U_0 - vU_0') + s_{\mathrm{HWZ},[2]}^{\mathrm{shear}}$):
  $$s_{\mathrm{HWZ},[2]}^{\mathrm{shear}} = -32\lambda h_0^2 + 8\lambda r_h^2 h_1 h_0' + \frac{4\lambda}{(1+4\lambda)^3}\Big[(16\lambda^2 + 8\lambda - 1)v^2(h_0')^2 - 8(64\lambda^3+48\lambda^2+4\lambda-1)vh_0 h_0'\Big].$$
  Equivalently, since $S_{\mathrm{JM},[2]}^{\mathrm{shear}}[\mathcal{C}_v] = -32\lambda h_0^2$ and $(1-v\partial_v)(-32\lambda h_0^2) = -32\lambda h_0^2 + 64\lambda vh_0 h_0'$, the discrepancy from $(1-v\partial_v)S_{\mathrm{JM},[2]}[\mathcal{C}_v]$ is:
  $$S_{\mathrm{HWZ},[2]}[\mathcal{C}_v] - (1-v\partial_v)S_{\mathrm{JM},[2]}[\mathcal{C}_v] = 8\lambda r_h^2 h_1 h_0' + \frac{4\lambda}{(1+4\lambda)^3}\Big[(16\lambda^2+8\lambda-1)v^2(h_0')^2 - 8(1+4\lambda)(48\lambda^2+24\lambda+1)vh_0 h_0'\Big].$$
- **Exact modified canonical energy flux** ($f_{\mathrm{flux}}^{\mathrm{BD}} = \partial_v S_{\mathrm{HWZ},[2]}$ on-shell):
  $$f_{\mathrm{flux}}^{\mathrm{BD}} = 8\lambda r_h^2(h_1 h_0'' + h_0' h_1') - \frac{32\lambda(48\lambda^2+24\lambda+1)}{(1+4\lambda)^2}\partial_v(vh_0 h_0') + \frac{64\lambda^2(2\lambda+1)}{(1+4\lambda)^3}v^2\partial_v\big((h_0')^2\big) + \frac{2(128\lambda^3+80\lambda^2+8\lambda+1)}{(1+4\lambda)^3}v(h_0')^2.$$
  At $O(\lambda^1)$ (substituting $r_h^2 h_1' = 4h_0 - \frac{3}{2}vh_0' + O(\lambda)$ and $(1+4\lambda)^{-3} = 1 - 12\lambda + O(\lambda^2)$), the $h_0 h_0'$ terms cancel, leaving:
  $$f_{\mathrm{flux}}^{\mathrm{BD}} = 2v(h_0')^2 + 8\lambda\left[(r_h^2 h_1 - 4vh_0)h_0'' - \frac{13}{2}v(h_0')^2\right] + O(\lambda^2).$$
- **Exact total integrated change** (for any compactly supported shear pulse $h_0$ with $h_0'=0$ at endpoints, verified symbolically in `reproduce.py`):
  $$\Delta S_{\mathrm{HWZ},[2]}^{\mathrm{BD}} = \Delta S_{\mathrm{JM},[2]}^{\mathrm{BD}} = \frac{\Omega_3 r_h^3}{4G}\,\frac{2}{1+4\lambda}\int_{v_1}^{v_2} dv\,v\,(h_0'(v))^2 > 0 \qquad (\forall\,\lambda \ge 0).$$
  Notice this vanishes in the singular limit $\lambda \to \infty$ (fixed $r_h$) and recovers the exact GR value $2\int v(h_0')^2 dv$ at $\lambda=0$.

---

## 5. Theorem 3: Generator-Free E-MOTS Prescription, Second-Order Vacuum Identity, and EFT vs. Exact Second Law

### 5.1 Covariant, Generator-Free Construction

Given any smooth compact spacelike cross-section $\mathcal{C}$ of a horizon in $d \ge 5$ EGB gravity, the two future/past-directed null directions orthogonal to $\mathcal{C}$ are unique. Let $\mathcal{N}_{\mathcal{C}}^-$ be the unique past-directed ingoing null hypersurface generated by null geodesics orthogonal to $\mathcal{C}$. For any candidate compact spacelike surface $\mathcal{T} \subset \mathcal{N}_{\mathcal{C}}^-$ with induced metric $q_{AB}$ and outgoing null normal $\ell^a$, define the **Jacobson–Myers entropic expansion** (the Euler–Lagrange functional derivative of $S_{\mathrm{JM}}[q] = \frac{1}{4G}\int q^{1/2}(1+2\alpha_{\mathrm{GB}}\mathcal{R}[q])$):
$$\Theta_+^{\mathrm{JM}} \equiv \frac{4G}{\sqrt{q}}\frac{\delta S_{\mathrm{JM}}}{\delta \lambda_+} = \left(q^{AB} - 4\alpha_{\mathrm{GB}}\,\mathcal{G}^{AB}[q]\right) K_{AB}^{(\ell)}.$$
(Note: the pointwise definition of Furugori et al., `arXiv:2507.14105` Eq. (4.9), $\Theta_+^{\mathrm{pt}} = \frac{1}{\sqrt{q}}\mathcal{L}_\ell(\sqrt{q}\,s_{\mathrm{JM}}) = \Theta_+^{\mathrm{JM}} + 4\alpha_{\mathrm{GB}} D_A(D_B K^{(\ell)AB} - D^A\theta_\ell)$, differs by a total divergence on $\mathcal{T}$; the Euler–Lagrange form is 2nd-order elliptic in the radial graph $R(x)$ rather than 4th-order, and both definitions yield the same integrated identity below.)

Define the **JM E-MOTS** $\mathcal{T}[\mathcal{C}] \subset \mathcal{N}_{\mathcal{C}}^-$ by $\Theta_+^{\mathrm{JM}} = 0$, and assign the entropy
$$S_{\mathrm{dyn}}^{\mathrm{E\text{-}MOTS}}[\mathcal{C}] \equiv S_{\mathrm{JM}}[\mathcal{T}[\mathcal{C}]].$$
This prescription uses **no background Killing vector $\xi^a$**, is diffeomorphism-covariant, and is invariant under GNC boost rescalings $v \to f(x)v$, $r \to r/f(x)$ (which keep $\mathcal{C}$ and $\mathcal{N}_{\mathcal{C}}^-$ fixed). In equilibrium, $\mathcal{T}[\mathcal{C}] = \mathcal{C}$ and $S_{\mathrm{dyn}}^{\mathrm{E\text{-}MOTS}}[\mathcal{C}] = S_{\mathrm{JM}}[\mathcal{C}] = S_{\mathrm{Wald}}[\mathcal{C}]$.

### 5.2 Theorem 3 (Second-Order Vacuum E-MOTS Identity in EGB / Lovelock Gravity)

**Assumptions:** Let $g(\epsilon)$ be a smooth 1-parameter family of vacuum solutions of $d \ge 5$ EGB gravity (or more generally any Lovelock theory with intrinsic entropy $S_{\mathrm{L}}[q]$ and divergence-free Euler–Lagrange tensor $E_{\mathrm{L}}^{AB}[q] = \frac{8G}{\sqrt{q}}\frac{\delta S_{\mathrm{L}}}{\delta q_{AB}}$, $D_A E_{\mathrm{L}}^{AB}[q]=0$, so that $\delta q_{AB} = 2K_{AB}^{(\ell)}\delta\lambda_+$ gives $\frac{dS_{\mathrm{L}}}{dv} = \frac{1}{4G}\int\sqrt{q}\,E_{\mathrm{L}}^{AB}K_{AB}^{(\ell)}$ and $\Theta_+^{\mathrm{L}} = E_{\mathrm{L}}^{AB}K_{AB}^{(\ell)}$) such that $g(0)$ is stationary with a smooth bifurcate Killing horizon $\mathcal{H}^+$ and compact cross-sections $\mathcal{C}_v$. Assume $g(\epsilon)$ settles to a stationary state as $v \to +\infty$ (so $\delta^1 \Theta_+^{\mathrm{JM}}|_{v=\infty} = 0$) and that the linearized stability operator $\mathcal{W}_{\mathrm{JM}}$ of $\mathcal{C}_v$ along $\mathcal{N}_{\mathcal{C}_v}^-$ has trivial kernel.

**Claim:** Let $\mathcal{T}_v = \mathcal{T}[\mathcal{C}_v]$ be the unique perturbative JM E-MOTS on $\mathcal{N}_{\mathcal{C}_v}^-$ (for a cross-section $\mathcal{C}_v$ at constant affine parameter $v$ in adapted GNC with bifurcation surface $v=0$). Then
$$S_{\mathrm{JM}}^{(1)}[\mathcal{T}_v] = (1-v\partial_v)S_{\mathrm{JM}}^{(1)}[\mathcal{C}_v] = S_{\mathrm{HWZ}}^{(1)}[\mathcal{C}_v], \qquad S_{\mathrm{JM},[2]}[\mathcal{T}_v] = (1-v\partial_v)S_{\mathrm{JM},[2]}[\mathcal{C}_v].$$

**Proof:** In GNC adapted to $\mathcal{H}^+$ ($r=0$), boost invariance of the stationary background gives $\mu_{AB}^{(0)}(v,r,x) = \mu_{AB}^{(0)}(rv,x)$, $\beta_A^{(0)}(v,r,x) = \beta_A^{(0)}(rv,x)$, $\alpha^{(0)}(v,r,x) = \alpha^{(0)}(rv,x)$. Thus $K_{AB}^{(0)}|_{r=0}=0$, $\Theta_+^{\mathrm{JM}(0)}|_{r=0}=0$, and $(\partial_r K_{AB})^{(0)}|_{r=0} = v^{-1}\bar{K}_{AB}^{(0)}|_{r=0}$.

1. *Vanishing first-order shift:* The linearized $(v,v)$ EGB equation reads $\delta^1 E_{vv} = -\partial_v \delta^1\Theta_+^{\mathrm{JM}}$ pointwise (in EGB, the total divergence $D_A s_{\mathrm{JM}}^A$ with $s_{\mathrm{JM}}^A = 4\alpha_{\mathrm{GB}}(D^A K - D_B K^{AB})$ from `arXiv:2212.09777` Eq. (46) cancels the divergence arising from $\frac{1}{\sqrt{\mu}}\partial_v(\sqrt{\mu}\,s_{\mathrm{JM}})$, leaving the purely algebraic Euler–Lagrange expansion $\Theta_+^{\mathrm{JM}}$). Since $\delta^1 E_{vv}=0$ and future stationarity imposes $\delta^1\Theta_+^{\mathrm{JM}}(\infty,x)=0$, we obtain $\delta^1\Theta_+^{\mathrm{JM}}(v,x) = 0$. By trivial kernel of $\mathcal{W}_{\mathrm{JM}}$, the first-order E-MOTS shift vanishes identically: $R_1(v,x) \equiv 0$.
2. *Second-order surface geometry:* Write $\mathcal{T}_v$ as $r = \epsilon^2 R_2(v,x) + O(\epsilon^3)$. The tangent vectors are $e_A = \partial_A + \epsilon^2 (\partial_A R_2)\partial_r$, and the outgoing null normal normalized by $\ell\cdot\partial_r = 1$ is $\ell^a = (\partial_v)^a - \epsilon^2 c^A(\partial_A)^a + O(\epsilon^4)$ with $c_B \equiv R_2\beta_B^{(0)} + D_B^{(0)} R_2$. Its extrinsic curvature is
   $$K_{AB}^{(\ell)}\big|_{\mathcal{T}_v} = K_{AB}\big|_{\mathcal{C}_v} + \epsilon^2\left(\frac{R_2}{v}\bar{K}_{AB}^{(0)} - D_{(A}^{(0)} c_{B)}\right) + O(\epsilon^3),$$
   (using $g(\nabla_{e_A}\ell, e_B) = \frac{1}{2}\partial_v\mu_{AB} - r D_{(A}\beta_{B)} - D_A D_B R - \beta_{(A}D_{B)}R + O(r^2, rR, R^2)$, where $\Gamma_{V,rB} = \frac{1}{2}\beta_B$ supplies the $-\beta_{(A}D_{B)}R$ term that combines with $-r D_{(A}\beta_{B)}$ into $-D_{(A}(R\beta_{B)})$!).
3. *Integration over compact $\mathcal{C}_v$ and Bianchi cancellation:* Expanding $\Theta_+^{\mathrm{JM}}|_{\mathcal{T}_v} = 0$ to $O(\epsilon^2)$ (noting $K_{AB}^{(0)}|_{r=0}=0$) yields
   $$0 = \Theta_{+,[2]}^{\mathrm{JM}}\big|_{\mathcal{C}_v} + \left(\mu^{(0)AB} - 4\alpha_{\mathrm{GB}}\mathcal{G}^{(0)AB}\right)\left(\frac{R_2}{v}\bar{K}_{AB}^{(0)} - D_{(A}^{(0)} c_{B)}\right).$$
   Integrating over the compact cross-section $\mathcal{C}_v$ with measure $\sqrt{\mu^{(0)}} d^{d-2}x$, the entire $c_B$ term (containing both $\beta_A^{(0)} R_2$ and $D_A^{(0)} R_2$) vanishes identically by metric compatibility and the contracted Bianchi identity $D_A^{(0)}\mathcal{G}^{(0)AB} = 0$. Hence
   $$\frac{1}{v}\int_{\mathcal{C}_v}\sqrt{\mu^{(0)}}\,R_2\,\Theta_-^{\mathrm{JM}(0)} = -\int_{\mathcal{C}_v}\sqrt{\mu^{(0)}}\,\Theta_{+,[2]}^{\mathrm{JM}}\big|_{\mathcal{C}_v},$$
   where $\Theta_-^{\mathrm{JM}(0)} = (\mu^{(0)AB} - 4\alpha_{\mathrm{GB}}\mathcal{G}^{(0)AB})\bar{K}_{AB}^{(0)}$ (note $v^{-1}\Theta_-^{\mathrm{JM}(0)}$ is smooth as $v\to 0$).
4. *Relation to $\partial_v S_{\mathrm{JM},[2]}[\mathcal{C}_v]$:* Since $\int_{\mathcal{C}_v}\sqrt{\mu}\,\Theta_+^{\mathrm{JM}} = 4G\frac{d}{dv}S_{\mathrm{JM}}[\mathcal{C}_v]$ identically (all orders in $\epsilon$) and both $\Theta_+^{\mathrm{JM}(0)} = 0$ and $\delta^1\Theta_+^{\mathrm{JM}} = 0$, the coefficient of $\epsilon^2$ gives $\int_{\mathcal{C}_v}\sqrt{\mu^{(0)}}\Theta_{+,[2]}^{\mathrm{JM}}|_{\mathcal{C}_v} = 4G\frac{d}{dv}S_{\mathrm{JM},[2]}[\mathcal{C}_v]$. (The same identity holds if $\Theta_+^{\mathrm{JM}}$ is replaced by $\Theta_+^{\mathrm{pt}}$, since their difference is a total divergence.)
5. *Evaluation of $S_{\mathrm{JM}}[\mathcal{T}_v]$:* With $R_1=0$, the induced metric on $\mathcal{T}_v$ is $q_{AB}(x) = \mu_{AB}(v,\epsilon^2 R_2(x),x) = \mu_{AB}|_{\mathcal{C}_v} + 2\epsilon^2 R_2\bar{K}_{AB}^{(0)} + O(\epsilon^3)$. By first variation of $S_{\mathrm{JM}}[q]$ (boundary divergences vanish on compact $\mathcal{C}_v$),
   $$S_{\mathrm{JM},[2]}[\mathcal{T}_v] = S_{\mathrm{JM},[2]}[\mathcal{C}_v] + \frac{1}{4G}\int_{\mathcal{C}_v}\sqrt{\mu^{(0)}}\,R_2\,\Theta_-^{\mathrm{JM}(0)} = (1 - v\partial_v)S_{\mathrm{JM},[2]}[\mathcal{C}_v]. \qquad \square$$

*(Explicit inhomogeneous verification.)* In `reproduce.py`, we test Step 5 directly on a 5D round $S^3$ horizon subjected to an inhomogeneous boost rescaling $v = e^{L(\theta)}V, r = \rho e^{-L(\theta)}$ (generating $\beta_\theta = -2L'(\theta) \ne 0$ and $D_A\beta^A \ne 0$) and a non-constant $R_2(\theta)$: both the EH and GB Euler–Lagrange residuals vanish identically symbolically, and 128-point Gauss–Legendre quadrature matches to $1.39 \times 10^{-13}$.

*(Caveat on non-trivial $\delta^1\Theta_+^{\mathrm{JM}} \ne 0$.)* When $g^{(1)}$ is matter-sourced ($\delta^1\Theta_+^{\mathrm{JM}} \ne 0$), $R_1 \ne 0$, and quadratic $R_1^2$ and cross terms break the identity (see Section 6 for 5D VBD).

### 5.3 Exact All-Orders-in-$\lambda$ Second Law Comparison on 5D BD Triaxial Shear Wave

Evaluating $S_{\mathrm{JM},[2]}[\mathcal{T}_v]$ vs. standard-MOTS $S_{\mathrm{JM},[2]}[\mathcal{A}_v]$ ($\theta_+ = 0$) on the 5D asymptotically flat BD triaxial shear wave of Section 4.2 (`reproduce.py`):
- **E-MOTS vs. standard MOTS shift:**
  $$R_{2,\mathrm{E\text{-}MOTS}}(v) - R_{2,\mathrm{MOTS}}(v) = +\frac{64}{3}\lambda r_h^2\,h_0(v) h_0'(v),$$
  arising from the $O(\epsilon^2)$ contraction $\mathcal{R}^{AB} K_{AB}^{(\ell)}$ between the perturbed Ricci tensor and the shear. Consequently,
  $$S_{\mathrm{JM},[2]}[\mathcal{T}_v] - S_{\mathrm{JM},[2]}[\mathcal{A}_v] = +64\lambda v h_0 h_0' = -v\partial_v(-32\lambda h_0^2),$$
  and $S_{\mathrm{JM},[2]}[\mathcal{T}_v] = (1-v\partial_v)S_{\mathrm{JM},[2]}[\mathcal{C}_v]$ holds identically for all $\lambda \ge 0$ (confirming Theorem 3!).
- **Miraculous cancellation in the rate $\frac{d}{dv}S_{\mathrm{JM},[2]}[\mathcal{T}_v]$:** All $O(\lambda^2) h_0 h_0''$ and $(h_0')^2$ curvature–shear terms cancel identically against $U_0''(v)$, yielding (in units $\Omega_3 r_h^3/(4G)$):
  $$\frac{d}{dv}S_{\mathrm{JM},[2]}[\mathcal{T}_v] = 2v\left[(h_0')^2 + \frac{4\lambda}{1+4\lambda} v h_0' h_0''\right] = 2v\left(h_0' + \frac{2\lambda}{1+4\lambda} v h_0''\right)^2 - 8v\left(\frac{\lambda}{1+4\lambda}\right)^2 (v h_0'')^2.$$
  Compare this with:
  - **Standard MOTS ($S_{\mathrm{JM}}[\mathcal{A}_v]$):** retains $-64\lambda(1+4\lambda)v h_0 h_0''/(1+4\lambda) = -64\lambda v h_0 h_0''$ at $O(\lambda^1)$, violating monotonicity at $O(\lambda^1)$.
  - **HWZ ($S_{\mathrm{HWZ}}[\mathcal{C}_v]$):** retains $8\lambda(r_h^2 h_1 - 4vh_0)h_0''$ at $O(\lambda^1)$, violating monotonicity at $O(\lambda^1)$.
  - **JM E-MOTS ($S_{\mathrm{JM}}[\mathcal{T}_v]$):** strictly non-negative **modulo $O(\lambda^2) = O(\ell_{\mathrm{UV}}^4/r_h^4)$** (EFT second law!).
  - **Exact 5D EGB ($\lambda > 0$ finite):** $\frac{d}{dv}S_{\mathrm{JM},[2]}[\mathcal{T}_v] < 0$ whenever $v h_0''/h_0' < -\frac{1+4\lambda}{4\lambda}$. In Killing time ($v\partial_v = \kappa^{-1}\partial_t$, $\sigma_t = \partial_t h_0$), this reads $\frac{d}{dv}S_{\mathrm{JM},[2]}[\mathcal{T}_v] = \frac{2}{\kappa^2 v}\frac{1}{1+4\lambda}\big(\sigma_t^2 + 4\lambda\kappa^{-1}\sigma_t\partial_t\sigma_t\big)$, which turns negative for any exponentially decaying shear mode $\sigma_t \propto e^{-\gamma\kappa t}$ with $\gamma > \frac{1}{4\lambda} = \frac{r_h^2}{4\alpha_{\mathrm{GB}}}$. (Notice: for $\lambda \ll 1$ this requires $\gamma \gg 1$, outside EFT; for $\lambda = O(1)$ exact EGB, e.g. $\lambda = 1$, it triggers already at $\gamma > 1/4$!)
- **Note on Davies–Reall / HKR (`arXiv:2212.09777`):** Since $S_{\mathrm{DR}} = S_{\mathrm{JM}}$ on $\mathcal{C}_v$ through $O(\lambda^1)$, $\frac{d}{dv}S_{\mathrm{JM},[2]}[\mathcal{C}_v] = \int_v^\infty dv'\big[2(h_0')^2 + \frac{8\lambda}{1+4\lambda}v'h_0'h_0''\big] \ge -O(\lambda^2)$, consistent with the $O(\ell^4)$ completion-of-square structure in `arXiv:2212.09777` Eq. (48).

### 5.4 Deep-EFT Numerical Scaling and Grid-Convergence Verification

We evaluate all rates on the strictly compactly supported $C^4$ double-bump shear pulse $h_0(v) = B((v-1.4)/0.9) + B((v-2.6)/0.9)$ with $B(s)=(1-s^2)^5$ for $|s|<1$ ($0$ otherwise), in units $r_h=1$ (support $[0.5, 3.5]$, positive local minimum at $v=2.0$ with $h_0=0.1058$, $h_0'=0$, $h_0''=12.7013$, so all Killing-time derivatives $v\partial_v$ are $O(1)$ independent of $\lambda$ with no exponential tail). Exact values from `reproduce.py` / `results_data.json`:

**Table 1: Grid-refinement convergence at $\lambda = 0.01$ (running one size beyond relied-on $N=35001$):**

| Grid $N$ | $\min \partial_v S_{\mathrm{HWZ},[2]}$ | $\min \partial_v S_{\mathrm{JM},[2]}[\mathcal{A}_v]$ | $\min \partial_v S_{\mathrm{JM},[2]}[\mathcal{T}_v]$ | $|\Delta S_{\mathrm{HWZ}} - \Delta S_{\mathrm{exact}}|$ |
|---:|---:|---:|---:|---:|
| 8751 | $-5.47865477$ | $-2.98608196$ | $-1.76313266$ | $5.18\times 10^{-7}$ |
| 17501 | $-5.47865438$ | $-2.98609962$ | $-1.76313266$ | $1.29\times 10^{-7}$ |
| 35001 | $-5.47865733$ | $-2.98609962$ | $-1.76313266$ | $3.23\times 10^{-8}$ |
| 70001 | $-5.47865731$ | $-2.98609962$ | $-1.76313322$ | $8.09\times 10^{-9}$ |

The quadrature residual $|\Delta S_{\mathrm{HWZ}} - \Delta S_{\mathrm{exact}}|$ exhibits clean second-order ($4\times$ per doubling) convergence down to $8.09\times 10^{-9}$, and all extrema are converged to 6–7 significant digits.

**Table 2: Deep-EFT coupling scaling ($N=35001$, exact analytical bound $\min\partial_v S_{\mathrm{JM},[2]}[\mathcal{T}_v] \ge -8v(\frac{\lambda}{1+4\lambda})^2(vh_0'')^2$ holds at every grid point):**

| $\lambda$ | $\min \partial_v S_{\mathrm{HWZ},[2]}$ | $\min \partial_v S_{\mathrm{JM},[2]}[\mathcal{A}_v]$ | $\min \partial_v S_{\mathrm{JM},[2]}[\mathcal{T}_v]$ | $\min_{\mathrm{HWZ}}/\lambda$ | $\min_{\mathrm{JM}[\mathcal{T}]}/\lambda^2$ | $\Delta S_{[2]}$ |
|---:|---:|---:|---:|---:|---:|---:|
| $10^{-4}$ | $-4.90496\times 10^{-2}$ | $-1.73045\times 10^{-2}$ | $-2.13705\times 10^{-4}$ | $-490.4956$ | $-21370.51$ | $27.08019$ |
| $3\times 10^{-4}$ | $-1.47500\times 10^{-1}$ | $-5.24989\times 10^{-2}$ | $-1.91901\times 10^{-3}$ | $-491.6682$ | $-21322.30$ | $27.05855$ |
| $10^{-3}$ | $-4.95750\times 10^{-1}$ | $-1.82012\times 10^{-1}$ | $-2.11157\times 10^{-2}$ | $-495.7499$ | $-21115.67$ | $26.98309$ |
| $3\times 10^{-3}$ | $-1.52181$ | $-6.11055\times 10^{-1}$ | $-1.83793\times 10^{-1}$ | $-507.2705$ | $-20421.40$ | $26.76978$ |
| $10^{-2}$ | $-5.47866$ | $-2.98610$ | $-1.76313$ | $-547.8657$ | $-17631.33$ | $26.04906$ |
| $3\times 10^{-2}$ | $-21.8540$ | $-30.3115$ | $-10.0132$ | $-728.4671$ | $-11125.83$ | $24.18841$ |
| $10^{-1}$ | $-158.723$ | $-136.101$ | $-44.5669$ | $-1587.2306$ | $-4456.69$ | $19.35073$ |
| $3\times 10^{-1}$ | $-609.858$ | $-398.295$ | $-99.1179$ | $-2032.8588$ | $-1101.31$ | $12.31410$ |
| $1.0$ | $-1989.91$ | $-1215.81$ | $-153.106$ | $-1989.9053$ | $-153.11$ | $5.41820$ |

As $\lambda \to 0$, $\min\partial_v S_{\mathrm{HWZ},[2]}/\lambda \to -490.5$ ($O(\lambda^1)$ EFT violation) and $\min\partial_v S_{\mathrm{JM},[2]}[\mathcal{A}_v]/\lambda \to -173$ ($O(\lambda^1)$ EFT violation), whereas $\min\partial_v S_{\mathrm{JM},[2]}[\mathcal{T}_v]/\lambda^2 \to -21371$ ($O(\lambda^2)$ only, strictly within the EFT error margin). For comparison, at $\lambda = 0.01$, the analytical lower bound attains $-2.00359$ while $\min\partial_v S_{\mathrm{JM},[2]}[\mathcal{T}_v] = -1.76313$.

**Table 3: 5D spherical VBD $\tanh$ accretion ($r_0=1$, $\Lambda=0$, $v\in[-30,30]$, $m_1 = \frac{1}{2}(1+\tanh v)$, finite test $\Delta m = 5$):**

| $\tilde\alpha$ | $W_1(+\infty)$ (expected) | $d_2(0)$ | Range of $d_2(v)$ | Finite $\min \dot{S}_{\mathrm{JM}}$ | First-law $\max|\kappa_{\mathrm{DH}}\dot{S}_{\mathrm{JM}} - \frac{3}{2}\dot{m}|$ |
|---:|---:|---:|---:|---:|---:|
| $0.0$ | $+0.500000$ ($+0.5$) | $-0.183267$ | $(-0.23164, +0.00000)$ | $-5.68\times 10^{-14}$ | $4.89\times 10^{-6}$ |
| $0.1$ | $+0.400000$ ($+0.4$) | $-0.189039$ | $(-0.26592, -0.00000)$ | $-1.71\times 10^{-13}$ | $4.78\times 10^{-6}$ |
| $0.5$ | $+8.49\times 10^{-8}$ ($0.0$) | $-0.101002$ | $(-0.12830, +0.00000)$ | $-9.09\times 10^{-13}$ | $4.52\times 10^{-6}$ |
| $2.0$ | $-1.497858$ ($-1.5$) | $-0.040308$ | $(-0.16874, +0.69520)$ | $-1.82\times 10^{-12}$ | $4.32\times 10^{-6}$ |

Here $d_2(v) \equiv \delta^2 S_{\mathrm{HWZ}}[\mathcal{C}_v] - \delta^2 S_{\mathrm{JM}}[\mathcal{T}_v]$. Refinement at $\tilde\alpha = 0.5$ across $N = 16001, 32001, 64001$ gives $d_2(0) = -0.101001837, -0.101001869, -0.101001877$ and first-law finite-difference residual $1.81\times 10^{-5}, 4.52\times 10^{-6}, 1.13\times 10^{-6}$ (exact $4\times$ second-order convergence). (At $\tilde\alpha=2.0$, $\kappa=1/5$, so the residual $0.0021$ in $W_1(30)$ reflects $e^{-6}\approx 2.5\times 10^{-3}$ finite-domain truncation.)

**Table 4: Inhomogeneous $S^3$ E-MOTS quadrature check ($\beta_\theta = -2L'(\theta) \ne 0$, non-constant $R_2(\theta)$):**

| $n_q$ | Actual integral | Expected integral | $|\mathrm{diff}|$ |
|---:|---:|---:|---:|
| 32 | $22.252902148034835$ | $22.252902148034831$ | $3.55\times 10^{-15}$ |
| 64 | $22.252902148034838$ | $22.252902148034828$ | $1.07\times 10^{-14}$ |
| 128 | $22.252902148034824$ | $22.252902148034963$ | $1.39\times 10^{-13}$ |
| 256 | $22.252902148034835$ | $22.252902148034828$ | $7.11\times 10^{-15}$ |

---

## 6. Exact Finite-Departure Test: Spherical Vaidya–Boulware–Deser ($d \ge 5$)

The $d$-dimensional spherical VBD metric
$$ds^2 = -f(v,r)\,dv^2 + 2\,dv\,dr + r^2 d\Omega_{d-2}^2, \qquad f = 1 - X,$$
with $r^{d-3}X + \tilde\alpha r^{d-5}X^2 - \frac{2\Lambda}{(d-1)(d-2)}r^{d-1} = m(v)$ is an **exact** solution of EGB gravity coupled to infalling null dust $T_{vv} = \frac{d-2}{16\pi G r^{d-2}}\dot{m}(v)$ (verified symbolically in full 5D in `reproduce.py`: $E_{vr}=E_{rr}=E_{\theta\theta}=0$ and $E_{vv} = \frac{3\dot{m}}{2r^3}$ identically).

1. **Coincidence of JM E-MOTS and apparent horizon:** On any round sphere of radius $r$ at fixed $v$, $\ell = \partial_v + \frac{f}{2}\partial_r$, $K_{AB}^{(\ell)} = \frac{f}{2r}q_{AB}$, and $\mathcal{G}_{AB}[q] = -\frac{(d-3)(d-4)}{2r^2}q_{AB}$, so
   $$\Theta_+^{\mathrm{JM}} = \frac{(d-2)f}{2r}\left(1 + \frac{2\tilde\alpha}{r^2}\right).$$
   For $\tilde\alpha \ge 0$, $1 + 2\tilde\alpha/r^2 > 0$, so $\mathcal{T}_v$ coincides identically with the apparent horizon $f(v, r_{\mathrm{AH}}(v)) = 0$ (no background generator $\xi^a$ used).

2. **Exact finite-departure first law and second law:** With $S_{\mathrm{JM}}(r) = \frac{\Omega_{d-2}}{4G}r^{d-2}\big(1 + \frac{2(d-2)}{d-4}\frac{\tilde\alpha}{r^2}\big)$ and dynamical-horizon surface gravity $\kappa_{\mathrm{DH}}(v) \equiv \frac{1}{2}\partial_r f|_{r_{\mathrm{AH}}(v)}$, we verify symbolically for $d=5,6,7$ (all $\tilde\alpha, \Lambda$, arbitrary $m(v)$) that
   $$\frac{\kappa_{\mathrm{DH}}(v)}{2\pi}\frac{dS_{\mathrm{JM}}[\mathcal{T}_v]}{dv} = \frac{(d-2)\Omega_{d-2}}{16\pi G}\dot{m}(v) = \frac{dM_{\mathrm{MS}}(v)}{dv} = \int_{\mathcal{T}_v} T_{vv}\,dA.$$
   On the Einstein branch with $\tilde\alpha \ge 0$ and $\kappa_{\mathrm{DH}} > 0$, NEC ($\dot{m} \ge 0$) implies $\frac{dS_{\mathrm{JM}}[\mathcal{T}_v]}{dv} \ge 0$ **non-perturbatively** for arbitrarily large departures from stationarity (verified numerically in `reproduce.py` for $\Delta m = 5$ on $r_0=1$, $\tilde\alpha \in \{0, 0.1, 0.5, 2.0\}$, with first-law residual $\sim 4.5 \times 10^{-6}$ limited solely by finite-difference step in $\nabla S_{\mathrm{JM}}$).

3. **Exact $O(\epsilon^2)$ VBD comparison ($d=5$, matter-sourced $\delta^1\theta \ne 0$):** Perturbing $m(v) = m_0 + \epsilon m_1(v) + \frac{1}{2}\epsilon^2 m_2(v)$ with event horizon $r_{\mathrm{EH}}(v) = r_0 + \epsilon r_1 + \frac{1}{2}\epsilon^2 r_2$ and exact affine parameter satisfying $W(v) \equiv V/(dV/dv)$, $W'(v) = 1 - W\kappa_{\mathrm{EH}}(v)$ ($\kappa_{\mathrm{EH}} = \frac{1}{2}\partial_r f|_{r_{\mathrm{EH}}}$):
   - At $O(\epsilon)$: $S_{\mathrm{HWZ}}^{(1)}[\mathcal{C}_v] = S_{\mathrm{JM}}^{(1)}[\mathcal{T}_v]$ identically (for all $\tilde\alpha, \Lambda$), and $\kappa_0 \frac{d S_{\mathrm{HWZ}}^{(1)}}{dv} = \frac{3}{2}m_1'(v)$ (normalized by $\Omega_3/(4G)$).
   - At $O(\epsilon^2)$ ($\Lambda=0$):
     $$\delta^2 S_{\mathrm{HWZ}}[\mathcal{C}_v] - \delta^2 S_{\mathrm{JM}}[\mathcal{T}_v]\Big|_{\tilde\alpha=0} = -3r_0^2 \dot{r}_1\big(r_0\dot{r}_1 + 2W_1 - 2r_1\big),$$
     which is nonzero during dynamical accretion even in Einstein gravity (vanishing in stationary eras where $\dot{r}_1=0$), with the full $\tilde\alpha$-dependent closed form stored in `results_data.json`. Moreover, the second-order balance law in GR satisfies $\delta^2\big(\frac{dS_{\mathrm{HWZ}}}{dv} - \frac{3}{2}W\dot{m}\big)\big|_{\tilde\alpha=0} = \frac{18 r_0^2 \dot{r}_1^2}{\Lambda r_0^2 - 3}$ (at $\Lambda=0$: $-6r_0^2\dot{r}_1^2 = -\frac{2}{3}r_0^4\theta_1^2$), reflecting the non-vanishing $\delta^1\theta$ Raychaudhuri term (in contrast to vacuum perturbations where $\delta^1\theta=0$).

---

## 7. Cut Bending and Relation to the Suryaatmadja–Mann (`arXiv:2611.03970`) Obstruction

Consider a sheared 5D planar horizon metric $ds^2|_{\mathcal{H}} = e^{2\epsilon h(v)}dx^2 + e^{-2\epsilon h(v)}dy^2 + dz^2$ and a cut $\mathcal{C}_\psi: v = \psi(z)$ bent along the un-sheared direction $z$. The induced metric is $q_\psi = \mathrm{diag}(e^{2\epsilon h(\psi)}, e^{-2\epsilon h(\psi)}, 1)$ with unit determinant and exact (all-orders in $\epsilon$) intrinsic scalar curvature
$$\mathcal{R}[q_\psi] = -2\epsilon^2\,(h'(\psi))^2 (\psi'(z))^2.$$
The Euler–Lagrange variation of $S_{\mathrm{JM}}[\mathcal{C}_\psi] = \frac{1}{4G}\int\big[1 + \epsilon^2 U_0(\psi) - 4\alpha_{\mathrm{GB}}\epsilon^2 (h'(\psi))^2(\psi')^2\big]\,dz$ contains $+8\alpha_{\mathrm{GB}}\epsilon^2 (h'(\psi))^2 \psi''(z)$, which becomes arbitrarily negative when $\psi''(z) \to -\infty$ at fixed $\psi(z)$ (with $h'(\psi)\ne 0$), reproducing directly the shear–bending obstruction mechanism proved rigorously for $S^3$ horizons in `arXiv:2611.03970`.

Furthermore, for the generator-free E-MOTS prescription $\mathcal{T}[\mathcal{C}_\psi]$ on a bent cut $\mathcal{C}_\psi: v = \psi(z)$, the past-directed ingoing null normal orthogonal to $\mathcal{C}_\psi$ is *tilted*: $n = \partial_r - \psi'(z)\partial_z - \frac{1}{2}(\psi'(z))^2\partial_v$. Its background extrinsic curvature is $\bar{K}_{AB}^{(n)} = \mathrm{diag}(c_0\psi, c_0\psi, c_0\psi - \psi'')$, so $\bar{\theta}_0^{(n)} = 3c_0\psi - \psi''$. Thus, for unrestricted cut bending $\psi''(z) \ge 3c_0\psi(z)$, the ingoing null congruence develops a focal point/caustic immediately at the cut ($r \to 0^+$), breaking the perturbative existence of a smooth $\mathcal{T}[\mathcal{C}_\psi]$ near $\mathcal{H}^+$. The E-MOTS prescription therefore evades the jet-domain hypotheses of `arXiv:2611.03970` (it is nonlocal via solving an elliptic PDE on $\mathcal{N}_{\mathcal{C}}^-$ and requires cut-bending bounds preventing immediate caustics), while still failing local monotonicity in exact 5D EGB even on homogeneous cuts ($R_2 = \mathrm{const}$) for sufficiently fast shear decay ($\gamma > \frac{1}{4\lambda}$).

---

## 8. Scope, Assumptions, Weakest Steps, and What Remains Open

**Exact scope.** All explicit calculations are in $d=5$ Einstein–Gauss–Bonnet gravity (with the finite-departure VBD first law also verified for $d=6,7$ and Theorem 3 extending structurally to Lovelock gravity), signature $(-,+,+,+,+)$. The non-spherical vacuum tests use cohomogeneity-1 symmetries (planar anisotropic and triaxial Bianchi-IX $S^3$).

**Weakest steps / limitations.**
1. In Theorem 3, the proof assumes future stationarity ($\delta^1\Theta_+^{\mathrm{JM}}(\infty)=0$), trivial kernel of $\mathcal{W}_{\mathrm{JM}}$, and strictly perturbative amplitude around a stationary bifurcate Killing horizon; for Step 1 ($\delta^1 E_{vv} = -\partial_v \delta^1\Theta_+^{\mathrm{JM}}$), we relied on the linearized identity from `arXiv:2212.09777` Eq. (46)–(47) and verified it on our symmetric families and inhomogeneous $S^3$ boost rescaling, rather than writing an independent tensorial SymPy proof in full generic 5D inhomogeneous GNC with $\delta^1\beta_A \ne 0$ and $\delta^1\mathcal{R}_{ABCD} \ne 0$ simultaneously.
2. Theorem 2 demonstrates $O(\lambda^1)$ local negativity of $e_G^{\mathrm{EGB}}$ for a fixed HWZ gauge choice $\xi = \kappa(v\partial_v - r\partial_r)$ in GNC; we did **not** exhaustively prove that *no* allowed $O(\epsilon^2)$ ambiguity in $\mathbf{B}_{\mathcal{H}}$ (HWZ Appendix C.3) can restore EFT-level positivity (indeed, replacing $S_{\mathrm{HWZ}}$ by $(1-v\partial_v)S_{\mathrm{JM}}$ via an $O(\epsilon^2)$ shift *does* restore EFT-level positivity on the Bianchi-IX shear wave!).
3. In the planar AdS–EGB calculation, we checked $\lambda_{\mathrm{AdS}} \in [0,1]$ without checking whether $\lambda_{\mathrm{AdS}}$ obeys any additional holographic causality bounds (and for non-zero $\lambda_{\mathrm{AdS}}$, turning-point negativity holds for all $\lambda_{\mathrm{AdS}} \in (0,1)$ anyway).
4. All numerical tests of E-MOTS on the Bianchi-IX shear wave are perturbative ($O(\epsilon^2)$); nonlinear numerical evolution of a triaxial Bianchi-IX EGB horizon (finite $\epsilon$ with shear) was not performed.

**What remains open.**
- Whether a covariant, generator-free dynamical entropy exists for **general** (non-Lovelock) higher-curvature theories (e.g. Riemann-squared, $f(\mathrm{Riemann})$, or curvature-derivative terms) that recovers HWZ beyond linear order.
- Existence, uniqueness, slicing dependence, and monotonicity of the E-MOTS functional $S_{\mathrm{JM}}[\mathcal{T}[\mathcal{C}]]$ for finite-amplitude, non-spherical dynamical black holes (far from equilibrium, with shear, mergers, or caustics on $\mathcal{N}_{\mathcal{C}}^-$).
- Whether the $O(\epsilon^2)$ HWZ ambiguity $\mathbf{B}_{\mathcal{H}}$ can be uniquely fixed in general higher-curvature gravity by requiring EFT-level positivity of $\mathbf{e}_G$ (and whether that selects $S_{\mathrm{JM}}[\mathcal{T}[\mathcal{C}]]$ in EGB/Lovelock gravity).

---

## 9. References (All Directly Opened)

1. S. Hollands, R. M. Wald, and V. G. Zhang, *The Entropy of Dynamical Black Holes*, `arXiv:2402.00818v2` [gr-qc] (31 Mar 2024).
2. I. Davies and H. S. Reall, *Dynamical Black Hole Entropy in Effective Field Theory*, JHEP **05** (2023) 006, `arXiv:2212.09777` [hep-th].
3. I. Davies and H. S. Reall, *A non-perturbative second law of black hole mechanics in effective field theory*, Phys. Rev. Lett. (2024), `arXiv:2312.07659v2` [hep-th] (15 Apr 2024).
4. R. M. Wald contribution in *Black Holes Inside and Out 2024* proceedings, `arXiv:2410.14414` [gr-qc] (2024).
5. H. Furugori, K. Nishii, D. Yoshida, and K. Yoshimura, *Apparent Horizons Associated with Dynamical Black Hole Entropy*, Phys. Rev. D **112**, 104049 (2025), `arXiv:2507.14105` [gr-qc].
6. S. Bhattacharyya, P. Biswas, and N. Kundu, *A comparison of two constructions for dynamical corrections to Wald entropy*, `arXiv:2607.27732v2` [hep-th] (03 Sep 2026).
7. C. Suryaatmadja and R. B. Mann, *Obstruction to local entropy laws on arbitrary black-hole cuts in five-dimensional Einstein–Gauss–Bonnet gravity*, `arXiv:2611.03970v3` [hep-th] (28 Nov 2026).
8. W.-T. Fu, M.-F. Ji, Y.-S. Zhou, and L.-M. Cao, *The entropy of black hole under second-order deviation from equilibrium*, `arXiv:2606.16757v4` [gr-qc] (24 Sep 2026).
9. W.-T. Fu, M.-F. Ji, Y.-S. Zhou, and L.-M. Cao, *The entropy of dynamical black holes deviating from electrovacuum in second order*, `arXiv:2607.12794v2` [gr-qc] (08 Oct 2026) (abstract opened).
10. M. R. Visser and Z. Yan, *Properties of Dynamical Black Hole Entropy*, JHEP **10** (2024) 029, `arXiv:2403.07140v2` [hep-th] (15 Feb 2025) (abstract opened).
11. D. Kong, Y. Tian, H. Zhang, and J. Zhao, *Dynamical black hole entropy beyond general relativity from the Einstein frame*, `arXiv:2412.00647v4` [gr-qc] (24 Mar 2025) (abstract opened).
12. W. Jia, Q. Qi, and C. Gao, *Entanglement Entropy and Thermodynamics of Dynamical Black Holes*, `arXiv:2509.05700v3` [hep-th] (19 May 2026) (abstract opened).
13. M. R. Visser and Z. Yan, *Dynamical entropy of charged black objects*, JHEP **02** (2026) 003, `arXiv:2510.20747v2` [hep-th] (27 Mar 2026) (abstract opened).
14. A. Ashtekar, D. E. Paraizo, and J. Shu, *Thermodynamics of Black Holes, far from Equilibrium*, `arXiv:2512.11659v3` [gr-qc] (24 May 2026) (abstract opened).
15. A. Ashtekar, D. E. Paraizo, and J. Shu, *Thermodynamics of dynamical black holes beyond perturbation theory*, `arXiv:2604.00170v3` [gr-qc] (04 Jul 2026) (abstract opened).
16. A. Mondal and K. Prabhu, *Perturbative semiclassical entropy of dynamical black holes*, `arXiv:2603.02320` [gr-qc] (02 Mar 2026) (abstract opened).
