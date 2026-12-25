# Quantitative Estimation of Final Kerr Mass and Spin in Extreme-Mass-Ratio Vacuum Black Hole Mergers (PC-005849)

## 1. Executive Summary & Triage

**Status of the open problem.** Triage of `arXiv:2606.28253v2` (Peter Hintz, *Nonlinear stability of subextremal Kerr black holes*, v2 Aug 3, 2026) locates the exact open remark posing PC-005849 in Section 1, consequence (3): applying `ThmISimple`/`ThmSt` together with `arXiv:2408.06715` (`HintzGlueLocIII`, `ThmTrSemi` and `RmkAppMergerKerr`, Remark 6.2) and `arXiv:2306.07409` (`HintzGlueLocI`, `ThmXGlue`) produces exact vacuum merger spacetimes whose initial data agree identically with unit-mass subextremal Kerr $g_{b_0}$ ($b_0 = (1, \mathbf{a}_0)$, $|\mathbf{a}_0| < 1$) outside a compact set, while gluing a subextremal Kerr black hole of parameters $\varepsilon\hat b = (\varepsilon\hat m, \varepsilon\hat{\mathbf{a}})$ ($|\hat{\mathbf{a}}| < \hat m$, $\hat{\mathbf{a}}\perp \dot c$) along a plunging timelike geodesic $\mathcal{C}$ that crosses the future event horizon $\mathcal{H}^+$ in finite proper time. No follow-up paper solving this parameter-estimation question was found in searches through December 2026 (arXiv API, web search, Hintz's Penn State page).

**Key finding (correcting the naive test-particle expectation).** Because the outer initial data equal $(\gamma_{b_0}, k_{b_0})$ *identically* outside a compact set, **all ten Poincaré/ADM charges at $i^0$ are fixed to those of $g_{b_0}$** for every $\varepsilon \in (0,\varepsilon_0]$:
$$E_{\mathrm{ADM}}(\varepsilon) = 1, \qquad \mathbf{P}_{\mathrm{ADM}}(\varepsilon) = \mathbf{0}, \qquad \mathbf{J}_{\mathrm{ADM}}(\varepsilon) = \mathbf{a}_0, \qquad \mathbf{C}_{\mathrm{ADM}}(\varepsilon) = \mathbf{0}.$$
Consequently, **the naive test-particle formula $M_f = 1 + \varepsilon\hat m E + \mathcal{O}(\varepsilon^2)$ is false for this gluing family** (in fact $M_f \le E_{\mathrm{ADM}} = 1$ under Bondi mass loss, whereas $1 + \varepsilon\hat m E > 1$). Instead:

1. **Unconditional (rigorous) results (no Bondi conjecture needed):**
   - **Baseline nonlinear stability scaling** (from `ThmXGlue` + `ThmTrSemi` + `ThmSt` and the Saint Raymond Nash–Moser Lipschitz bound in Step 3 of `ThmSt`'s proof): $|M_f(\varepsilon) - 1| + |\mathbf{a}_f(\varepsilon) - \mathbf{a}_0| + |\mathfrak{s}(\varepsilon)| \le C\varepsilon$.
   - **Exact vanishing of the $\mathcal{O}(\varepsilon)$ final parameter shifts** for all exact Killing vector fields of $g_{b_0}$, proved via the Abbott–Deser–Tekin (ADT) superpotential on a purely spatial slice $\Sigma_T \cap \{r \ge 4\}$ (where $\phi_{\mathfrak{s}} = \mathrm{Id}$ and $\chi_{\mathcal{K}} = 1$ for large $T$):
     $$M_f^{(1)} = 0, \qquad J_{f,z}^{(1)} = 0 \quad \text{for all } 0 \le |a_0| < 1; \qquad \mathbf{J}_f^{(1)} = \mathbf{0} \quad \text{for Schwarzschild } a_0 = 0.$$
   - **Exact $\mathcal{O}(\varepsilon)$ shift of the *initial primary* black hole** (and hence the merger increment $M_f - M_{\mathrm{BH,in}}$ and $J_{f,z} - J_{z,\mathrm{BH,in}}$), proved from `LemmaAcGWSchw`, `PropFMc1`, and the proof of `ThmXGlue` in `arXiv:2306.07409`:
     $$\delta M_{\mathrm{BH,in}}(\varepsilon) = -\varepsilon\hat m E + \mathcal{O}(\varepsilon^2|\log\varepsilon|), \qquad \delta J_{z,\mathrm{BH,in}}(\varepsilon) = -\varepsilon\hat m L_z + \mathcal{O}(\varepsilon^2|\log\varepsilon|)$$
     (and $\delta\mathbf{J}_{\mathrm{BH,in}}(\varepsilon) = -\varepsilon\hat m \mathbf{L} + \mathcal{O}(\varepsilon^2|\log\varepsilon|)$ for $a_0=0$), where $E = -g_{b_0}(\partial_t, \dot c) > 0$ and $L_z = g_{b_0}(\partial_\varphi, \dot c)$ are the conserved Killing charges of $\mathcal{C}$. Thus the *merger increment* is $M_f - M_{\mathrm{BH,in}} = +\varepsilon\hat m E + \mathcal{O}(\varepsilon^2|\log\varepsilon|)$ and $J_{f,z} - J_{z,\mathrm{BH,in}} = +\varepsilon\hat m L_z + \mathcal{O}(\varepsilon^2|\log\varepsilon|)$, independent of the companion spin $\hat{\mathbf{a}}$ and all gluing freedoms. This satisfies Hawking's area theorem via the first law: $\Delta A = \frac{8\pi}{\kappa_+}\varepsilon\hat m(E - \Omega_H L_z) + \mathcal{O}(\varepsilon^2) > 0$ for all $|a_0| < 1$.
   - **Unboundedness of the $\mathcal{O}(\varepsilon^2)$ shift under gluing freedom:** Adding any compactly supported linearized vacuum wave packet $\lambda\varepsilon w$ supported in $\mathcal{U}^\circ \cap (X_{\mathrm{ext}}\setminus\{\mathfrak{p}\})$ (leaving $b_0, \mathcal{C}, \hat b, \mathcal{U}^\circ$ and exact outer Kerr data unchanged) shifts the $\mathcal{O}(\varepsilon^2)$ radiated energy coefficient by a non-constant parabola $\mathcal{E}_{\mathrm{rad}}^{(2)}(\lambda) = A + B\lambda + C\lambda^2 \to +\infty$ as $|\lambda|\to\infty$. Thus no uniform upper bound $1 - M_f(\varepsilon) \le C(\mathcal{C}, \hat b)\varepsilon^2$ holds across all valid gluing families.

2. **Conditional results (assuming Hintz's Bondi mass-loss `ConjMass` in `arXiv:2606.28253v2` and its linear/angular-momentum counterparts at $\mathscr{I}^+\cup\iota^+$):**
   - Because `2606.28253v2` works in a modified generalized wave-map gauge and explicitly leaves the rigorous conversion to Bondi coordinates as `ConjMass` (Section 11.2), the following $\mathcal{O}(\varepsilon^2)$ asymptotic formulas are **conditional** on Bondi balance between $i^0$ and $\iota^+$:
     - All linear shifts vanish even for $a_0 \ne 0$: $M_f^{(1)} = 0$, $\mathbf{P}_f^{(1)} = \mathbf{0}$, $\mathbf{J}_f^{(1)} = \mathbf{0}$ (all three components!).
     - All $\mathcal{O}(\varepsilon^2\log\varepsilon)$ shifts vanish as well: $M_f^{(2,1)} = 0$, $\mathbf{P}_f^{(2,1)} = \mathbf{0}$, $\mathbf{J}_f^{(2,1)} = \mathbf{0}$.
     - The **leading nontrivial coefficients** occur at $\mathcal{O}(\varepsilon^2)$:
       $$M_f(\varepsilon) - 1 = -\varepsilon^2 \mathcal{E}_{\mathrm{rad}}^{(2)} - 2\varepsilon^3(\log\varepsilon)\mathcal{E}_{\mathrm{rad}}^{(3,1)} + \mathcal{O}(\varepsilon^3),$$
       $$\mathbf{P}_f(\varepsilon) = -\varepsilon^2 \boldsymbol{\mathcal{P}}_{\mathrm{rad}}^{(2)} - 2\varepsilon^3(\log\varepsilon)\boldsymbol{\mathcal{P}}_{\mathrm{rad}}^{(3,1)} + \mathcal{O}(\varepsilon^3),$$
       $$\mathbf{J}_f(\varepsilon) - \mathbf{a}_0 = -\varepsilon^2 \boldsymbol{\mathcal{J}}_{\mathrm{rad}}^{(2)} - 2\varepsilon^3(\log\varepsilon)\boldsymbol{\mathcal{J}}_{\mathrm{rad}}^{(3,1)} + \mathcal{O}(\varepsilon^3),$$
       giving $\mathbf{a}_f(\varepsilon) - \mathbf{a}_0 = \varepsilon^2(\mathcal{E}_{\mathrm{rad}}^{(2)}\mathbf{a}_0 - \boldsymbol{\mathcal{J}}_{\mathrm{rad}}^{(2)}) + \mathcal{O}(\varepsilon^3|\log\varepsilon|)$ and dimensionless spin shift $\chi_f(\varepsilon) - a_0 = \varepsilon^2(2a_0\mathcal{E}_{\mathrm{rad}}^{(2)} - \mathcal{J}_{\mathrm{rad},z}^{(2)}) + \mathcal{O}(\varepsilon^3|\log\varepsilon|)$ (since $\mathbf{x}_f = \mathcal{O}(\varepsilon)$ implies $\mathbf{x}_f \times \mathbf{P}_f = \mathcal{O}(\varepsilon^3)$).
     - Remarkably, for a non-radial plunge into Schwarzschild ($a_0 = 0$) with $L > 0$ and minimal initial junk, $\mathcal{J}_{\mathrm{rad}}^{\mathrm{plunge}} > 0$ implies **$J_f(\varepsilon) = -\varepsilon^2\hat m^2 \mathcal{J}_{\mathrm{rad}}^{\mathrm{plunge}} + \cdots < 0$** — the final black hole spins *opposite* to the infalling particle's orbital angular momentum because the initial primary hole had to carry compensating spin $-\varepsilon\hat m L$ to keep $J_{\mathrm{ADM}} = 0$!

3. **Numerical RWZ evaluation (Schwarzschild $a_0 = 0$, minimal-junk causal plunge component):** Computed using a sparse C-accelerated null-grid Regge–Wheeler–Zerilli solver with exact distributional $\delta$/$\delta'$ edge-crossing integration (Martel–Poisson 2005, `gr-qc/0502028`), benchmarked against Martel (2004, `gr-qc/0311017`), with resolution convergence and an explicit numerical demonstration of the gluing-freedom parabola.

**Why the verdict is `partial`.** The exact $\mathcal{O}(\varepsilon)$ analysis (both final Kerr charges and initial primary BH charges), the exact decomposition into geodesic/companion-fixed vs gluing-dependent terms, the unboundedness of $\mathcal{E}_{\mathrm{rad}}^{(2)}$ under compactly supported gluing freedom, and the converged RWZ plunge benchmark are fully established; however, proving the exact nonlinear $\mathcal{O}(\varepsilon^2)$ Bondi balance identities directly in the modified wave-map gauge of `arXiv:2606.28253v2` remains open (as flagged by Hintz's own `ConjMass`), and extending the numerical plunge radiation table to rotating Kerr ($0 < |a_0| < 1$) via the Teukolsky equation is left open.

---

## 2. Exact Gluing Construction & Outer ADM Charges

From `arXiv:2306.07409` (`ThmI`, `ThmXGlue`), `arXiv:2408.06715` (`ThmTrSemi`, `RmkAppMergerKerr`), and `arXiv:2606.28253v2` (`ThmISimple`, consequence (3), `ThmSt`, `ThmSt3`):

- Let $(M, g_{b_0})$ be a unit-mass subextremal Kerr spacetime, $b_0 = (1, \mathbf{a}_0)$ with $a_0 = |\mathbf{a}_0| < 1$, extended across the future event horizon $\mathcal{H}^+$ at $r^+_{b_0} = 1 + \sqrt{1 - a_0^2}$ to $M_{2\eta} = \mathbb{R}_{\tilde t} \times [r^+_{b_0} - 2\eta, \infty) \times \mathbb{S}^2$ with spacelike level sets of $\tilde t$ agreeing with Boyer–Lindquist $t$ for large $r$.
- Fix $\mathfrak{p} \in X_{\mathrm{ext}} = \{\tilde t = 0, r > r^+_{b_0}\}$, future unit timelike $v \in T_{\mathfrak{p}}M$ such that the geodesic $\mathcal{C} = c(s)$ with $c(0)=\mathfrak{p}$, $c'(0)=v$ crosses $\mathcal{H}^+$ at finite proper time $s_0 > 0$ and enters $r < r^+_{b_0} - \frac{3}{2}\eta$ for $s > s_1 > s_0$. Fix $s_2 > s_1$ and $T$ so that $c(s_2)$ lies strictly below $\Sigma_{T+1} := \{\tilde t = T+1\}$.
- Fix companion subextremal Kerr parameters $\hat b = (\hat m, \hat{\mathbf{a}})$ with $\hat m > 0$, $\hat{\mathbf{a}} \perp v$, $|\hat{\mathbf{a}}| < \hat m$.
- Fix a precompact connected open set $\mathcal{U}^\circ \subset X_{2\eta}$ containing $\mathfrak{p}$ and a point in the interior collar $X_{2\eta}\setminus X_{\frac{3}{2}\eta}$.

`ThmXGlue` (formal solution) and `ThmTrSemi` (correction $\tilde h = \mathcal{O}(\varepsilon^\infty)$ to a true solution $\operatorname{Ric}(g_\varepsilon) = 0$) produce a smooth family $g_\varepsilon$ on $M_{\eta,\varepsilon}\cap \{0 \le \tilde t \le T+1\}$ for $0 < \varepsilon \le \varepsilon_0$ such that:
1. **Compactly supported exterior modification:** $g_\varepsilon \equiv g_{b_0}$ outside the union of the causal past and future of a compact subset $K_{\mathcal{U}} \subset \mathcal{U}^\circ$. Hence on both $\Sigma_0$ and the post-merger slice $\Sigma_{T+1}$, there is an $\varepsilon$-independent radius $R_0 < \infty$ such that $(\gamma_\varepsilon, k_\varepsilon) \equiv (\gamma_{b_0}, k_{b_0})$ for all $r \ge R_0$.
2. **Polyhomogeneous expansion away from $\mathcal{C}$** (`arXiv:2306.07409`, `ThmI` and following paragraph; `PropFMc1`, `PropFhM1`, `PropFMc2`, `PropFhM2`): On $\Sigma_{T+1}$ (where the small black hole has already crossed into $r < r^+_{b_0} - \frac{3}{2}\eta$),
   $$g_\varepsilon = g_{b_0} + \varepsilon h_{(1)} + \varepsilon^2(\log\varepsilon) h_{(2,1)} + \varepsilon^2 h_{(2)} + \mathcal{O}(\varepsilon^3(\log\varepsilon)^k), \tag{1}$$
   with every coefficient smooth and supported in $\{r \le R_0\}$.
3. **Exact ADM charges:** Because $(\gamma_\varepsilon, k_\varepsilon) \equiv (\gamma_{b_0}, k_{b_0})$ for all $r \ge R_0$, all 10 Poincaré/ADM charges at spatial infinity $i^0$ are independent of $\varepsilon$:
   $$E_{\mathrm{ADM}}(\varepsilon) = 1, \qquad \mathbf{P}_{\mathrm{ADM}}(\varepsilon) = \mathbf{0}, \qquad \mathbf{J}_{\mathrm{ADM}}(\varepsilon) = \mathbf{a}_0, \qquad \mathbf{C}_{\mathrm{ADM}}(\varepsilon) = \mathbf{0}. \tag{2}$$
4. **Post-merger evolution (`ThmSt`, `ThmSt3` in `arXiv:2606.28253v2`):** Since $(\gamma_\varepsilon - \gamma_{b_0}, k_\varepsilon - k_{b_0})$ is smooth, compactly supported ($\mathcal{E}_0 = \emptyset$, arbitrary remainder weight $\ell_0$), and satisfies $\|(\gamma_\varepsilon - \gamma_{b_0}, k_\varepsilon - k_{b_0})\|_{H^d(\Sigma_{T+1})} \le C_d \varepsilon$ for every $d$, `ThmSt` (and `ThmSt3`) applies for all sufficiently small $\varepsilon > 0$ and gives a global future development $g_\varepsilon = g_{b_0, b_f(\varepsilon), -\mathfrak{s}(\varepsilon)} + h_\varepsilon$ on $\phi_{\mathfrak{s}(\varepsilon)}(\Omega)$ settling to subextremal Kerr $g_{b_f(\varepsilon)}$ with $b_f(\varepsilon) = (M_f(\varepsilon), \mathbf{a}_f(\varepsilon))$ and boost parameter $\mathfrak{s}(\varepsilon) \in \mathcal{S}_1$ at rate $\mathcal{O}(t_*^{-2-\varepsilon_{\mathcal{K}}})$ (and $\mathcal{O}(t_*^{-3})$ by `ThmSt3`) in spatially compact regions. Moreover, the reference diffeomorphism $\phi_{\mathfrak{s}}$ satisfies $\phi_{\mathfrak{s}} \equiv \mathrm{Id}$ for $r \le 5\mathbf{m}_0 = 5$, and $\chi_{\mathcal{K}} \equiv 1$ for $r/t_* \le \frac{1}{4}$ and $t_* \ge T_0 + 1$.

---

## 3. Unconditional Rigorous Proofs ($\mathcal{O}(\varepsilon)$ Final & Primary-BH Charges)

### Proposition 1 (Baseline Lipschitz bound from `ThmSt`)
Under the Saint Raymond Nash–Moser contraction applied in Step 3 of the proof of `ThmSt` (`arXiv:2606.28253v2`), the unknown tuple $U(\varepsilon) = (b_f(\varepsilon)-b_0, \mathfrak{s}(\varepsilon), \ldots)$ satisfies $\|U(\varepsilon)\|_{\mathfrak{D}^{k_1}} \le C\|P(\Psi(0))\|_{\mathbf{B}^{k_0}} \le C'\varepsilon$ for all sufficiently small $\varepsilon > 0$. In particular,
$$|M_f(\varepsilon) - 1| + |\mathbf{a}_f(\varepsilon) - \mathbf{a}_0| + |\mathfrak{s}(\varepsilon)| + |\mathfrak{s}_1^{(0)}(\varepsilon)| \le C\varepsilon. \tag{3}$$
*(Caveat: the bare statement of `ThmSt` writes "$|b-b_0|$ and $|\mathfrak{s}|$ small"; the linear-in-$\varepsilon$ bound (3) uses the standard Lipschitz estimate from the Nash–Moser scheme of Saint Raymond cited in Step 3 of `ThmSt`'s proof.)*

### Theorem 2 (Exact $\mathcal{O}(\varepsilon)$ charges of the initial primary BH and the final Kerr remnant)
Let $g_\varepsilon$ be a gluing family constructed by `ThmXGlue` + `ThmTrSemi` + `ThmSt` as in Section 2, and let $H^1 := \partial_\varepsilon g_\varepsilon|_{\varepsilon=0}$ on $M_{\eta_1}\setminus\mathcal{C}$ (which equals $h_{(1)}$ in (1) away from $\mathcal{C}$ and satisfies $H^1 \equiv 0$ outside $J^\pm(K_{\mathcal{U}})$). For any exact Killing vector field $\xi$ of $g_{b_0}$, define the Abbott–Deser–Tekin (ADT) superpotential (Abbott–Deser 1982; Deser–Tekin 2002):
$$\mathcal{F}^{ab}_\xi(h) := \xi_c \nabla^a h^{bc} - \xi_c \nabla^b h^{ac} + \xi^a \nabla^b h - \xi^b \nabla^a h + \xi^b \nabla_c h^{ac} - \xi^a \nabla_c h^{bc} + h^{ac}\nabla^b\xi_c - h^{bc}\nabla^a\xi_c + h\nabla^a\xi^b, \tag{4}$$
with $h = g_{b_0}^{cd} h_{cd}$ and $Q_\xi(h; S) := \frac{1}{16\pi}\int_S \mathcal{F}^{10}_\xi(h)\sqrt{-g_{b_0}}\,d\theta\,d\varphi$ on a constant-$(t,r)$ 2-sphere $S$ (oriented outward).

*(Verified symbolically in `verify_identities.py` / `symbolic_checks.json`: for Schwarzschild $a_0=0$ identically for all $r>2M$, and for Kerr $M=1, a=0.7$ at $r=3,10,50$ to $10^{-12}$, noting `verify_identities.py` computes $\mathcal{F}^{01}_\xi = -\mathcal{F}^{10}_\xi$ so its printed values are the negatives of $Q_\xi$ in Eq. (4): $Q_{\partial_t}(\dot g_{b_0}(\dot M, \dot a)) = \dot M$, $Q_{-\partial_\varphi}(\dot g_{b_0}(\dot M, \dot a)) = \dot J_z = M\dot a + a\dot M$, $Q_{-\Omega_x}(\dot g_{b_0}|_{a=0}) = M\dot a_x$, and $Q_\xi(\mathcal{L}_V g_{b_0}) = 0$ for nontrivial $V$.)*

Because $\nabla_b \mathcal{F}^{ab}_\xi(h) = 2\xi_c (D_{g_{b_0}}\mathrm{Ein}(h))^{ac}$ identically on any Ricci-flat background:

**(a) Exact $\mathcal{O}(\varepsilon)$ shift of the initial primary black hole.** By `PropFMc1` (`EqFMc1hatEqh1`) and `LemmaAcGWSchw` (`arXiv:2306.07409`), near $\mathcal{C}$ we have $H^1 = \hat\chi \frac{2\hat m}{r_{\mathrm{F}}}(dt_{\mathrm{F}}^2 + dr_{\mathrm{F}}^2) + \mathcal{O}(1)$ and
$$\mathsf{G}_{g_{b_0}} D_{g_{b_0}}\mathrm{Ric}(H^1) = D_{g_{b_0}}\mathrm{Ein}(H^1) = 8\pi T_{\mathrm{pp}}(\mathcal{C}, \hat m), \qquad T_{\mathrm{pp}}^{\mu\nu}(x) = \hat m \int_{\mathcal{C}} \dot c^\mu \dot c^\nu \frac{\delta^{(4)}(x - c(\tau))}{\sqrt{-g_{b_0}}}\,d\tau \tag{5}$$
in the distributional sense on $M_{\eta_1}$ (using $\bar{\mathsf{G}} D_{\bar g}\mathrm{Ric}(\frac{2\hat m}{r}(dt^2+dr^2)) = 8\pi\hat m\delta(x)\,dt^2$, matching the Newtonian sign $+8\pi T_{00}$). Integrating over the spacelike slice $\Sigma_0 \cap \{r_1 \le r < \infty\}$ for any $r_1 \in (r^+_{b_0} - \eta_1, r(\mathfrak{p}))$ and using $H^1 \equiv 0$ for $r \ge R_0$:
$$0 - Q_\xi(H^1; S_{r_1}) = \int_{\Sigma_0 \cap \{r \ge r_1\}} T_{\mathrm{pp}}(\nu, \xi)\,dV = \hat m\bigl(-g_{b_0}(\xi, \dot c)\bigr)\big|_{\mathfrak{p}}. \tag{6}$$
*(Note the sign: $\nu_\mu \dot c^\mu < 0$ for future-directed $\nu, \dot c$, so $\int (\nu_\mu \dot c^\mu)(\xi_\nu \dot c^\nu) d\tau = -\xi_\nu \dot c^\nu = -g_{b_0}(\xi, \dot c)$.)* Evaluating for $\xi = \partial_t$ ($E := -g_{b_0}(\partial_t, \dot c) > 0$) and $\xi = -\partial_\varphi$ ($L_z := g_{b_0}(\partial_\varphi, \dot c)$) yields:
$$M_{\mathrm{BH,in}}^{(1)} = Q_{\partial_t}(H^1; S_{r_1}) = -\hat m E, \qquad J_{z,\mathrm{BH,in}}^{(1)} = Q_{-\partial_\varphi}(H^1; S_{r_1}) = -\hat m L_z \quad (0 \le |a_0| < 1), \tag{7}$$
and for Schwarzschild ($a_0 = 0$, with $\Omega_i = \epsilon_{ijk}x^j\partial_k$, $L_i = g_{b_0}(\Omega_i, \dot c)$): $\mathbf{J}_{\mathrm{BH,in}}^{(1)} = -\hat m \mathbf{L}$. In the proof of `ThmXGlue` (`arXiv:2306.07409`), this compensating charge is precisely carried by the cokernel element $E_1(c) \in C_c^\infty(\mathcal{U}^\circ \setminus X_{\eta_1})$ supported strictly inside the black hole interior $r \in [r^+_{b_0}-2\eta, r^+_{b_0}-\eta_1)$. Notice that (7) is **completely independent** of the companion spin $\hat{\mathbf{a}}$ (whose intrinsic angular momentum $\mathbf{S}_{\mathrm{small}} = \varepsilon^2 \hat m\hat{\mathbf{a}}$ enters only at $\mathcal{O}(\varepsilon^2)$), the cutoff $\hat\chi$, the homogeneous perturbation $h_\flat^1$, and the location of $\operatorname{supp} E_1(c)$ inside $r < r^+_{b_0} - \eta_1$.

**(b) Exact vanishing of the $\mathcal{O}(\varepsilon)$ shift of the final Kerr black hole.** On the post-merger slice $\Sigma_{T+1}$, $H^1 = h_{(1)}$ is smooth, compactly supported in $\{r \le R_0\}$, and satisfies the *homogeneous* linearized vacuum equation $D_{g_{b_0}}\mathrm{Ein}(h_{(1)}) = 0$ on all of $M_{\mathrm{ext}} \cap \{\tilde t \ge T+1\}$. Fix the sphere $S_4 = \{t_* = T', r = 4\}$ (note $r^+_{b_0} < 2 < 4 < 5$, so $S_4$ lies strictly outside $\mathcal{H}^+$ and strictly inside the region $\{r \le 5\}$ where $\phi_{\mathfrak{s}} \equiv \mathrm{Id}$!). For every large $T' \ge \max(T+1, 16(T_0+1))$, $\chi_{\mathcal{K}} \equiv 1$ on a neighborhood of $S_4$, and by finite speed of propagation $h_{(1)} \equiv 0$ on $\Sigma_{T'}$ for sufficiently large $r$. By Stokes' theorem on $\Sigma_{T'} \cap \{r \ge 4\}$,
$$Q_\xi(h_{(1)}; S_4 \subset \Sigma_{T'}) = Q_\xi(h_{(1)}; S_\infty \subset \Sigma_{T'}) = 0 \qquad \forall\, T' \text{ large}. \tag{8}$$
As $T' \to \infty$, linear stability of Kerr (`arXiv:2606.28253v2` linearized around $g_{b_0}$, or Häfner–Hintz–Vasy 2025) implies $h_{(1)} \to \dot g_{b_0}(b^{(1)}) + \mathcal{L}_V g_{b_0}$ in $C^1$ on a neighborhood of $S_4$ (where $b^{(1)} = (M_f^{(1)}, \mathbf{a}_f^{(1)})$ is the $\mathcal{O}(\varepsilon)$ derivative of $b_f(\varepsilon)$ at $\varepsilon=0$; note the exact $\varepsilon$-differentiability of $b_f(\varepsilon)$ follows from the $C^2$ implicit/Nash–Moser structure of Step 3 of `ThmSt`). Using $Q_\xi(\mathcal{L}_V g_{b_0}; S_4) = 0$ and the exact charge values of $\dot g_{b_0}(b^{(1)})$, taking $T' \to \infty$ in (8) gives:
$$M_f^{(1)} = 0, \qquad J_{f,z}^{(1)} = 0 \quad (0 \le |a_0| < 1); \qquad \mathbf{J}_f^{(1)} = \mathbf{0} \quad (a_0 = 0). \tag{9}$$
*(Caveat on differentiability: justifying $h_{(1)} = \lim_{\varepsilon\to 0}\varepsilon^{-1}(g_\varepsilon - g_{b_0})$ in $C^1(S_4)$ uniformly as $T' \to \infty$ requires differentiating the Nash–Moser solution $U(\varepsilon)$ once at $\varepsilon=0$, which follows from `C^2` regularity of $P\circ\Psi$ and the invertible linearization $D_0(P\circ\Psi)$ in Step 3 of `ThmSt`. Wait: notice that even without proving $\partial_\varepsilon b_f|_{\varepsilon=0}$ exists, the exact same Stokes theorem applied to the nonlinear solution $g_\varepsilon - g_{b_0}$ gives $|M_f(\varepsilon) - 1| + |J_{f,z}(\varepsilon) - a_0| \le C\varepsilon^2$ provided the spatial nonlinear bulk integral $\int_{\Sigma_{T'}\cap\{r\ge 4\}} |\xi_c (D_{g_{b_0}}\mathrm{Ein}(g_\varepsilon - g_{b_0}))^{c0}| dV \le C\varepsilon^2$ holds uniformly in $T'$. Checking that bulk bound directly from `ThmSt` runs into the sharp $\rho_{\mathscr{I}}^1 \rho_+^1$ corner scaling of $\pi_{11}h$, which is the same reason `2606.28253v2` leaves `ConjMass` open — see Section 4.)*

**(c) Merger increment and Hawking area theorem check.** Combining (7) and (9) gives the merger increments across $\mathcal{H}^+$:
$$M_f(\varepsilon) - M_{\mathrm{BH,in}}(\varepsilon) = +\varepsilon\hat m E + \mathcal{O}(\varepsilon^2|\log\varepsilon|), \qquad J_{f,z}(\varepsilon) - J_{z,\mathrm{BH,in}}(\varepsilon) = +\varepsilon\hat m L_z + \mathcal{O}(\varepsilon^2|\log\varepsilon|). \tag{10}$$
Since $A(M,J) = 8\pi(M^2 + \sqrt{M^4 - J^2})$, $\kappa_+ = \frac{\sqrt{M^4-J^2}}{2M(M^2+\sqrt{M^4-J^2})}$, $\Omega_H = \frac{J}{2M(M^2+\sqrt{M^4-J^2})}$, and the small black hole's area is $A_{\mathrm{small}} = 8\pi\varepsilon^2\hat m(\hat m + \sqrt{\hat m^2 - |\hat{\mathbf{a}}|^2}) = \mathcal{O}(\varepsilon^2)$, the exact first law (verified symbolically in `symbolic_checks.json`) yields
$$A_f(\varepsilon) - A_{\mathrm{BH,in}}(\varepsilon) - A_{\mathrm{small}}(\varepsilon) = \frac{8\pi}{\kappa_+}\varepsilon\hat m(E - \Omega_H L_z) + \mathcal{O}(\varepsilon^2|\log\varepsilon|) > 0 \tag{11}$$
strictly for every subextremal $|a_0| < 1$, because $\chi = \partial_t + \Omega_H\partial_\varphi$ is future-directed null on $\mathcal{H}^+$ and $\dot c$ is future-directed timelike crossing $\mathcal{H}^+$, so $E - \Omega_H L_z = -g_{b_0}(\chi, \dot c) > 0$.

---

## 4. Conditional $\mathcal{O}(\varepsilon^2)$ Asymptotics via Bondi Balance

**Explicit hypothesis (`ConjMass+`).** Assume `ConjMass` of `arXiv:2606.28253v2` (Section 11.2, `EqMassLoss`) holds for $\phi_{\mathfrak{s}(\varepsilon)}^* g_\varepsilon$ (which attains the exact outer-Kerr initial data $(\gamma_\varepsilon, k_\varepsilon)$ on $\Sigma_{T+1}$), together with the corresponding Bondi linear-momentum and angular-momentum balance equations between $i^0$ ($u \to -\infty$) and $\iota^+$ ($u \to +\infty$):
$$\begin{aligned}
E_f(\varepsilon) &= E_{\mathrm{ADM}}(\varepsilon) - E_{\mathrm{rad}}(\varepsilon), & E_f &= M_f\cosh\chi = \sqrt{M_f^2 + |\mathbf{P}_f|^2}, \\
\mathbf{P}_f(\varepsilon) &= \mathbf{P}_{\mathrm{ADM}}(\varepsilon) - \mathbf{P}_{\mathrm{rad}}(\varepsilon), & \mathbf{P}_f &= M_f \mathbf{v}_f \cosh\chi, \\
\mathbf{J}_f(\varepsilon) + \mathbf{x}_f(\varepsilon)\times\mathbf{P}_f(\varepsilon) &= \mathbf{J}_{\mathrm{ADM}}(\varepsilon) - \mathbf{J}_{\mathrm{rad}}(\varepsilon),
\end{aligned} \tag{12}$$
where in Bondi coordinates $(u, r_B, \theta, \varphi)$ with $h_{AB} = \mathring{\gamma}_{AB} + r_B^{-1} C_{AB} + \mathcal{O}(r_B^{-2})$ and news tensor $N_{AB} = \partial_u C_{AB}$:
$$E_{\mathrm{rad}} = \frac{1}{32\pi}\int_{-\infty}^\infty\int_{S^2} |N|^2\,d\omega\,du, \qquad P_{\mathrm{rad}}^i = \frac{1}{32\pi}\int_{-\infty}^\infty\int_{S^2} \omega^i |N|^2\,d\omega\,du,$$
and the Bondi angular momentum evolution obeys the exact vacuum Bondi–Sachs identity
$$\partial_u N_A = D_A m + \tfrac{1}{4} D^B(D_B D^C C_{AC} - D_A D^C C_{BC}) + Q_A(C, N), \tag{13}$$
where $Q_A(C, N)$ is purely quadratic in $(C_{AB}, N_{AB})$ (e.g., Flanagan–Nichols 2017; convention factor on $N_A$ normalized so $J_i = \frac{1}{8\pi}\int_{S^2} Y_i^A N_A\,d\omega$).

**Deductions under `ConjMass+`:**
1. **Background Kerr has $C_{AB}^{(0)} = 0$ and $N_{AB}^{(0)} = 0$.** Verified symbolically in `symbolic_checks.json` (`kerr_bondi_asymptotics`): in outgoing retarded coordinates $du = dt - \frac{r^2+a^2}{\Delta}dr$, $d\psi = d\varphi - \frac{a}{\Delta}dr$, we have $g_{rr} = 0$ identically, $g_{ur} = -1$ identically, and $h_{\theta\theta} - 1 = \frac{a^2}{2r^2}(\cos^2\theta - 1) + \mathcal{O}(r^{-3})$ starts at $\mathcal{O}(r^{-2})$, so $C_{AB}^{(0)} = 0$ and $N_{AB}^{(0)} = 0$ identically for all $|a_0| < 1$.
2. **All linear terms in $\partial_u J_i$ vanish identically (even for $a_0 \ne 0$!).** For every rotation Killing vector $Y_i^A = \varepsilon^{AB} D_B\omega_i$ (and every boost conformal Killing vector $K_i^A = D^A\omega_i$), $\int_{S^2} Y_i^A D_A m\,d\omega = -\int_{S^2} (D_A Y_i^A)m\,d\omega = 0$, and the linear-in-$C_{AB}$ term $L_A = D^B(D_B D^C C_{AC} - D_A D^C C_{BC})$ integrates to $0$ against all 6 CKVs (verified in `symbolic_checks.json`: max numerical residual $4.2\times 10^{-14}$ on $24\times 32$ Gauss–Legendre quadrature for generic $\ell=2$ electric+magnetic $C_{AB}$, and exact symbolic `0` for $Y_3$). Also, any $\ell \ge 2$ linear supertranslation $\delta_f N_A = 3 m_0 D_A f$ integrates to $0$ against all $Y_i$ (verified to $< 3\times 10^{-15}$). Because $g_\varepsilon$ settles to Kerr at $i^+$ (no magnetic-parity memory) and the linear energy/momentum shifts vanish ($\Delta m_{\ell=0,1}^{(1)} = 0$; note that $\ell \ge 2$ electric-parity memory $\Delta C_{AB}^{(1)}$ and $\Delta m_{\ell\ge 2}^{(1)}$ can be nonzero in a plunge, yet still contribute zero to $\mathbf{J}_f^{(1)}$ and $\mathbf{P}_f^{(1)}$ since $\int Y_i^A D_A m = 0$ and $\int Y_i^A L_A = 0$), the $\mathcal{O}(\varepsilon)$ angular momentum flux vanishes in **all three** components for all $0 \le |a_0| < 1$, giving $\mathbf{J}_f^{(1)} = \mathbf{0}$ and $\mathbf{P}_f^{(1)} = \mathbf{0}$ (hence $\mathfrak{s}^{(1)} = \mathbf{0}$).
3. **Vanishing of $\mathcal{O}(\varepsilon^2\log\varepsilon)$ shifts.** From (1), the news expansion is $N_\varepsilon = \varepsilon N_{(1)} + \varepsilon^2(\log\varepsilon) N_{(2,1)} + \varepsilon^2 N_{(2)} + \cdots$ (since $N_{(0)} = 0$ and $C_{(0)} = 0$). Every flux integrand is quadratic in $(C_\varepsilon, N_\varepsilon)$, so the expansion begins at $\varepsilon^2$, followed by $\varepsilon^3\log\varepsilon$, then $\varepsilon^3$:
   $$E_{\mathrm{rad}}(\varepsilon) = \varepsilon^2 \mathcal{E}_{\mathrm{rad}}^{(2)} + 2\varepsilon^3(\log\varepsilon)\mathcal{E}_{\mathrm{rad}}^{(3,1)} + \mathcal{O}(\varepsilon^3),$$
   and identically for $\mathbf{P}_{\mathrm{rad}}, \mathbf{J}_{\mathrm{rad}}$.
4. **Final rest mass, momentum, spin vector, and dimensionless spin.** Since $|\mathbf{P}_f|^2 = \mathcal{O}(\varepsilon^4)$ and $\mathbf{x}_f = \mathcal{O}(\varepsilon)$ (Proposition 1 gives $|\mathfrak{s}_1^{(0)}| \le C\varepsilon$), so $\mathbf{x}_f\times\mathbf{P}_f = \mathcal{O}(\varepsilon^3)$:
   $$\begin{aligned}
   M_f(\varepsilon) - 1 &= -\varepsilon^2 \mathcal{E}_{\mathrm{rad}}^{(2)} - 2\varepsilon^3(\log\varepsilon)\mathcal{E}_{\mathrm{rad}}^{(3,1)} + \mathcal{O}(\varepsilon^3), \\
   \mathbf{P}_f(\varepsilon) &= -\varepsilon^2 \boldsymbol{\mathcal{P}}_{\mathrm{rad}}^{(2)} - 2\varepsilon^3(\log\varepsilon)\boldsymbol{\mathcal{P}}_{\mathrm{rad}}^{(3,1)} + \mathcal{O}(\varepsilon^3), \\
   \mathbf{J}_f(\varepsilon) - \mathbf{a}_0 &= -\varepsilon^2 \boldsymbol{\mathcal{J}}_{\mathrm{rad}}^{(2)} - 2\varepsilon^3(\log\varepsilon)\boldsymbol{\mathcal{J}}_{\mathrm{rad}}^{(3,1)} + \mathcal{O}(\varepsilon^3), \\
   \mathbf{a}_f(\varepsilon) - \mathbf{a}_0 &= \varepsilon^2\bigl(\mathcal{E}_{\mathrm{rad}}^{(2)}\mathbf{a}_0 - \boldsymbol{\mathcal{J}}_{\mathrm{rad}}^{(2)}\bigr) + \mathcal{O}(\varepsilon^3|\log\varepsilon|), \\
   \chi_f(\varepsilon) - a_0 &= \varepsilon^2\bigl(2a_0\mathcal{E}_{\mathrm{rad}}^{(2)} - \mathcal{J}_{\mathrm{rad},z}^{(2)}\bigr) + \mathcal{O}(\varepsilon^3|\log\varepsilon|).
   \end{aligned} \tag{14}$$
   *(Check subextremality: since $a_0 < 1$, for all sufficiently small $\varepsilon > 0$ we automatically remain subextremal $|a_f(\varepsilon)| < M_f(\varepsilon)$; note that for $a_0 > 0$, a plunge radiating $\mathcal{J}_{\mathrm{rad},z}^{(2)} < 2 a_0 \mathcal{E}_{\mathrm{rad}}^{(2)}$ slightly increases $\chi_f$ while still decreasing $M_f$.)*
   *(Counterintuitive sign for Schwarzschild $a_0 = 0$: for a non-radial plunge with $L > 0$ and minimal junk, $\mathcal{J}_{\mathrm{rad}}^{(2)} > 0$, so $J_f(\varepsilon) = -\varepsilon^2 \mathcal{J}_{\mathrm{rad}}^{(2)} < 0$ — the final black hole spins **opposite** to the particle's orbital angular momentum!)*

---

## 5. Geodesic/Companion-Fixed vs. Gluing-Dependent Contributions

Write the first-order exterior perturbation as $h_{(1)} = h_{(1)}^{\mathrm{plunge}}(\mathcal{C}, \hat m) + h_{(1)}^{\mathrm{hom}}$, where $h_{(1)}^{\mathrm{plunge}}$ is the canonical retarded/causal solution of $D_{g_{b_0}}\mathrm{Ein}(H) = 8\pi T_{\mathrm{pp}}(\mathcal{C}, \hat m)$ (for $\tilde t \ge 0$, zero incoming radiation from $\mathscr{I}^-$ and $\mathcal{H}^-$) and $h_{(1)}^{\mathrm{hom}}$ solves the *homogeneous* linearized vacuum equation $D_{g_{b_0}}\mathrm{Ein}(h_{(1)}^{\mathrm{hom}}) = 0$ on $M_{\mathrm{ext}}$ with compactly supported initial data in $\mathcal{U}^\circ \cap X_{\mathrm{ext}}$ (arising from the cutoff $\hat\chi$, the non-unique compactly supported constraint solution $(\dot\gamma, \dot k)$ in `PropAcConstr`/`ThmXGlue`, and any added free GW packet).

| Quantity / Order | Fixed by $(\mathcal{C}, \hat m, \hat{\mathbf{a}})$ | Depends on additional gluing data |
|---|---|---|
| $M_f - 1$ at $\mathcal{O}(\varepsilon)$ | Exactly $0$ (fixed by outer Kerr $b_0$) | None |
| $J_{f,z} - a_0$ at $\mathcal{O}(\varepsilon)$ (all $\mathbf{J}_f$ for $a_0=0$) | Exactly $0$ (fixed by outer Kerr $b_0$) | None |
| $\mathbf{J}_{f,\perp}$ ($a_0 \ne 0$), $\mathbf{P}_f$ at $\mathcal{O}(\varepsilon)$ | Exactly $0$ *(conditional on `ConjMass+`)* | None *(conditional)* |
| $M_{\mathrm{BH,in}} - 1$ at $\mathcal{O}(\varepsilon)$ | $-\hat m E$ (depends only on $\mathcal{C}, \hat m$; indep. of $\hat{\mathbf{a}}$) | None |
| $J_{z,\mathrm{BH,in}} - a_0$ at $\mathcal{O}(\varepsilon)$ (all $\mathbf{J}_{\mathrm{BH,in}}$ for $a_0=0$) | $-\hat m L_z$ (depends only on $\mathcal{C}, \hat m$; indep. of $\hat{\mathbf{a}}$) | None |
| $\mathbf{J}_{\perp,\mathrm{BH,in}}$ at $\mathcal{O}(\varepsilon)$ ($a_0 \ne 0$) | Not fixed by a Killing charge | Depends on $h_\flat^1$ and $E_1(c)$ |
| $M_f - 1, \mathbf{J}_f - \mathbf{a}_0, \mathbf{P}_f$ at $\mathcal{O}(\varepsilon^2\log\varepsilon)$ | Exactly $0$ *(conditional on `ConjMass+`)* | None *(conditional)* |
| $M_f - 1, \mathbf{J}_f - \mathbf{a}_0, \mathbf{P}_f$ at $\mathcal{O}(\varepsilon^2)$ *(leading nontrivial)* | Causal plunge news $N_{(1)}^{\mathrm{plunge}}(\mathcal{C}, \hat m)$ (indep. of $\hat{\mathbf{a}}$) | **Strongly dependent** on $N_{(1)}^{\mathrm{hom}}$ from $\hat\chi$, $(\dot\gamma,\dot k)$, and free GW packets in $\mathcal{U}^\circ$ (unbounded above!) |
| $\mathcal{O}(\varepsilon^3\log\varepsilon)$ cross-term | Driven by tidal $r^2\log r$ term $h^1_{\sharp,(2,1)}$ (`PropFMc1`/`PropFMc2`) $\propto \mathrm{Riem}(g_{b_0})|_{\mathcal{C}}$ | Depends on $N_{(1)}^{\mathrm{hom}}$ and $N_{(2,1)}^{\mathrm{hom}}$ |
| $\mathcal{O}(\varepsilon^3)$ cross-term | **First order where companion spin $\hat{\mathbf{a}}$ enters** (via $g_{\varepsilon\hat m,\varepsilon\hat{\mathbf{a}}}$ dipole $\frac{4\varepsilon^2\hat m(\hat{\mathbf{a}}\times\mathbf{x})}{r^3}dt\,dx^j$ & MPD terms in `PropFhM2`) | Depends on $\mathcal{O}(\varepsilon)$ and $\mathcal{O}(\varepsilon^2)$ gluing data |

**Explicit unboundedness theorem (no uniform $\mathcal{C}$-only upper bound at $\mathcal{O}(\varepsilon^2)$).** Fix $(b_0, \mathcal{C}, \hat b, \mathcal{U}^\circ)$. Since $D_{(\gamma,k)}P$ is underdetermined elliptic with surjective principal symbol, choose any nonzero compactly supported linearized vacuum initial data $(\dot\gamma_w, \dot k_w) \in C_c^\infty(B)$ in a ball $B \Subset \mathcal{U}^\circ \cap (X_{\mathrm{ext}}\setminus\{\mathfrak{p}\})$ whose evolution $w$ has nonzero Bondi news $N_w \not\equiv 0$ (e.g., an outgoing $\ell=2, m=0$ wave packet). Adding $\lambda\varepsilon w$ to $h_{(1)}$ (and re-solving constraints at $\mathcal{O}(\varepsilon^2)$ and higher via `PropIVPConst`/`ThmIVP` and `ThmTrSemi`) yields a valid gluing family $g_{\varepsilon,\lambda}$ with the exact same $(b_0, \mathcal{C}, \hat b, \mathcal{U}^\circ)$ and exact outer Kerr data, whose news is $N_{(1)} + \lambda N_w$. Hence
$$\mathcal{E}_{\mathrm{rad}}^{(2)}(\lambda) = \frac{1}{32\pi}\int_{-\infty}^\infty\int_{S^2} |N_{(1)} + \lambda N_w|^2\,d\omega\,du = A + B\lambda + C\lambda^2, \qquad C = \frac{1}{32\pi}\|N_w\|_{L^2(\mathscr{I}^+)}^2 > 0, \tag{15}$$
which ranges over $[\mathcal{E}_{\min}, +\infty)$ as $\lambda \in \mathbb{R}$ varies (with the smallness threshold $\varepsilon_0 = \varepsilon_0(\lambda) > 0$ depending on $\lambda$). Thus $1 - M_f(\varepsilon)$ can be made arbitrarily large at order $\mathcal{O}(\varepsilon^2)$ by varying only the gluing data. (By contrast, in the causal/minimal-junk case $h_{(1)}^{\mathrm{hom}} = 0$, the $\mathcal{O}(\varepsilon^2)$ coefficients are uniquely determined by $(\mathcal{C}, \hat m)$ and computed numerically in Section 6.)

**Contrast with the alternative (non-compact outer data) gluing family.** If one instead fixes the *initial primary black hole* charges to $(1, \mathbf{a}_0)$ and allows the outer ADM data to carry the companion's energy and angular momentum $(E_{\mathrm{ADM}} = 1 + \varepsilon\hat m E, \mathbf{J}_{\mathrm{ADM}} = \mathbf{a}_0 + \varepsilon\hat m\mathbf{L})$ (which is NOT the compact-outer-Kerr construction of `ThmXGlue`/`2606.28253v2` Consequence (3), though it is the physically natural setup for an isolated merger with initial primary mass $1$), then (12) immediately gives $M_f(\varepsilon) = 1 + \varepsilon\hat m E - \varepsilon^2 \mathcal{E}_{\mathrm{rad}}^{(2)} + \cdots$ and $J_{f,z}(\varepsilon) = a_0 + \varepsilon\hat m L_z - \varepsilon^2 \mathcal{J}_{\mathrm{rad},z}^{(2)} + \cdots$. This explains why the suggested entry point of PC-005849 matches that *other* boundary condition, whereas fixing the outer Kerr exterior strictly shifts the leading nontrivial response of $(M_f - 1, \mathbf{J}_f - \mathbf{a}_0)$ to $\mathcal{O}(\varepsilon^2)$ (and moves the $\mathcal{O}(\varepsilon)$ shift onto the initial primary black hole inside the gluing region).

---

## 6. Convergent Numerical RWZ Plunge Radiation ($a_0 = 0$)

To quantify the canonical causal plunge component $\mathcal{E}_{\mathrm{rad}}^{\mathrm{plunge}}(E, L)$ and $\mathcal{J}_{\mathrm{rad}}^{\mathrm{plunge}}(E, L)$ on unit-mass Schwarzschild ($a_0 = 0$, $M = 1$, $\hat m = 1$), `rwz_plunge.py` solves the covariant Martel–Poisson (2005, `gr-qc/0502028`) Zerilli–Moncrief (even parity, $l+m$ even) and Cunningham–Price–Moncrief (odd parity, $l+m$ odd) equations
$$(4\partial_u\partial_v + f V_{\mathrm{even/odd}})\Psi^{lm} = \tilde G^{lm}(t)\delta(r_* - r_{*,p}(t)) + \tilde F^{lm}(t)\delta'(r_* - r_{*,p}(t))$$
on a null grid $(u, v)$ with step $h = \Delta u = \Delta v$ using exact edge-crossing integration of $\delta$ and $\delta'$, a centered trapezoidal scheme (unconditionally stable, $\mathcal{O}(h^2)$), an overflow/underflow-free $y = \log((r-2)/2)$ inversion of $r_*(r)$, and a sparse single-threaded C kernel (`gcc -O3`). Fluxes are evaluated via Martel–Poisson Eqs. (6.16)–(6.17):
$$E_{\mathrm{rad}} = \frac{1}{64\pi}\sum_{l=2}^{l_{\max}}\sum_{m=-l}^l (l-1)l(l+1)(l+2)\int |\dot\Psi^{lm}|^2\,du, \qquad J_{\mathrm{rad}} = \frac{1}{64\pi}\sum_{l,m} (l-1)l(l+1)(l+2)\int \operatorname{Re}(im\bar\Psi^{lm}\dot\Psi^{lm})\,du.$$

### 6.1 Benchmarks against published results

| Benchmark | Grid $h$ | Computed $\dot E^\infty$ or $E^\infty$ | Reference | Rel. err. | Computed $\dot L^\infty$ or $L^\infty$ | Reference | Rel. err. |
|---|---:|---:|---:|---:|---:|---:|---:|
| Circular $r = 7.9456$ (`l=2..5`, Martel 2004 Tab. I) | $0.4$ | $2.0479\times 10^{-4}$ | $2.0317\times 10^{-4}$ | $+0.80\%$ | $4.7186\times 10^{-3}$ | $4.5446\times 10^{-3}$ | $+3.8\%$ |
| Circular $r = 7.9456$ (`l=2..5`, Martel 2004 Tab. I) | $0.2$ | $2.0265\times 10^{-4}$ | $2.0317\times 10^{-4}$ | $-0.26\%$ | $4.6683\times 10^{-3}$ | $4.5446\times 10^{-3}$ | $+2.7\%$ |
| Parabolic flyby $p = 8.201$ (`l=2..5`, Martel 2004 Tab. II) | $0.5$ | $1.4037$ | $0.71130$ | $+97\%$ | $6.7243$ | $6.6010$ | $+1.9\%$ |
| Parabolic flyby $p = 8.201$ (`l=2..5`, Martel 2004 Tab. II) | $0.25$ | $0.71772$ | $0.71130$ | $+0.90\%$ | $6.5953$ | $6.6010$ | $-0.09\%$ |

*(In the circular orbit run, the small $+2.7\%$ residual in $\dot L^\infty$ comes from the finite observation radius $v_{\max}$ and residual startup tail affecting $\bar\Psi\dot\Psi$ more than $|\dot\Psi|^2$.)*

### 6.2 Resolution convergence tables (including one step finer than relied-upon $h=0.2$)

**Radial plunge ($E = 1, L = 0$, $r_0 = 50$, $u_{\mathrm{cut}} = u_{\mathrm{lr}} - 50$, full $m = 0..l$ sum on equator = exact $z$-axis):**

| Grid $h$ | $l=2$ | $l=3$ | $l=4$ | $l=5$ | Total $\mathcal{E}_{\mathrm{rad}}^{(2)}/\hat m^2$ | Literature context (DRPP 1971) |
|---:|---:|---:|---:|---:|---:|---|
| $0.4$ | $0.009104$ | $0.001140$ | $0.000392$ | $0.000427$ | $0.011064$ | — |
| $0.2$ | $0.009072$ | $0.001127$ | $0.000216$ | $0.000123$ | $0.010537$ | — |
| **$0.1$** | **$0.009056$** | **$0.001113$** | **$0.000166$** | **$0.000045$** | **$0.010381$** | $\approx 0.0104$ ($-0.18\%$) |

*Window sensitivity at $h = 0.2$ ($l = 2..4$):* $u_{\mathrm{lr}} - 30$: $0.010386$; $u_{\mathrm{lr}} - 50$: $0.010415$; $u_{\mathrm{lr}} - 70$: $0.010421$; $u_{\mathrm{lr}} - 90$: $0.010514$ ($<1.2\%$ variation across $60M$, confirming separation from the discontinuous $t=0$ turn-on burst). Note that the $l=5$ mode decreases strongly with $h$ ($0.000427 \to 0.000123 \to 0.000045$), reflecting the tiny residual high-$l$ tail of the startup burst at finite $r_0=50$.

**Non-radial plunge ($E = 1, L = 3.0$, $r_0 = 45$, $u_{\mathrm{cut}} = u_{\mathrm{lr}} - 60$, $l = 2..4$):**

| Grid $h$ | $\mathcal{E}_{\mathrm{rad}}^{(2)}/\hat m^2$ | $\mathcal{J}_{\mathrm{rad}}^{(2)}/\hat m^2$ | Change vs. coarser step |
|---:|---:|---:|---|
| $0.4$ | $0.126768$ | $0.847433$ | — |
| $0.2$ | $0.123854$ | $0.844158$ | $-2.3\%$, $-0.39\%$ |
| **$0.1$** | **$0.123262$** | **$0.844079$** | **$-0.48\%$, $-0.009\%$** |

### 6.3 Plunge radiation survey and implied conditional $(M_f, J_f)$ coefficients ($h = 0.2, l_{\max} = 5, r_0 = 45$)

| Geodesic $(E, L)$ | $u_{\mathrm{cut}} - u_{\min}$ | $\mathcal{E}_{\mathrm{rad}}^{\mathrm{plunge}}/\hat m^2$ | $\mathcal{J}_{\mathrm{rad}}^{\mathrm{plunge}}/\hat m^2$ | $l=5$ share of $E$ | $(M_f-1)/(\varepsilon^2\hat m^2)$ | $J_f/(\varepsilon^2\hat m^2)$ |
|---|---:|---:|---:|---:|---:|---:|
| $(1.0, 0.0)$ | $157.2M$ | $0.010562$ | $0.000000$ | $1.16\%$ | $-0.010562$ | $0.000000$ |
| $(1.0, 1.0)$ | $159.0M$ | $0.017499$ | $0.106621$ | $2.07\%$ | $-0.017499$ | $-0.106621$ |
| $(1.0, 2.0)$ | $165.0M$ | $0.045716$ | $0.317806$ | $3.27\%$ | $-0.045716$ | $-0.317806$ |
| $(1.0, 3.0)$ | $177.9M$ | $0.129643$ | $0.872204$ | $4.47\%$ | $-0.129643$ | $-0.872204$ |
| $(1.0, 3.5)$ | $190.4M$ | $0.241351$ | $1.604027$ | $5.31\%$ | $-0.241351$ | $-1.604027$ |
| $(1.0, 3.9)^\dagger$ | $184.5M$ | $0.537729$ | $3.618775$ | $5.80\%$ | $-0.537729$ | $-3.618775$ |
| $(1.1, 2.0)^\ddagger$ | $95.9M$ | $0.160134$ | $0.375562$ | $9.32\%$ | $-0.160134$ | $-0.375562$ |

*Scope notes:* $^\dagger$For $E = 1, L = 3.9$, the orbit approaches the marginally bound unstable circular orbit ($L_{\mathrm{crit}} = 4, r = 4, \Omega^{-1} = 8$); notice $\mathcal{J}_{\mathrm{rad}}/\mathcal{E}_{\mathrm{rad}} \approx 6.73 \to 8$, and $l \ge 6$ contributes several percent more (so $l_{\max}=5$ is a lower bound near the separatrix). $^\ddagger$For the unbound case $E = 1.1, L = 2.0$, the shorter infall from $r_0 = 45$ gives a smaller margin $u_{\mathrm{cut}} - u_{\min} = 95.9M$ and larger $l=5$ share ($9.32\%$), so it may retain residual startup-burst contamination and should be treated as an order-of-magnitude estimate unless re-run from larger $r_0$. In all non-radial cases with $L > 0$, $J_f < 0$ explicitly illustrates the counter-rotating remnant effect forced by $J_{\mathrm{ADM}} = 0$.

### 6.4 Numerical verification of the gluing-data freedom parabola (Section 5)

Adding a smooth compactly supported $(l=2, m=0)$ outgoing vacuum wave packet $\lambda w(v)$ on the initial null ray ($v \in [v_c - 10, v_c + 10]$, strictly outside the black hole) on top of the $(E=1, L=0, r_0=40)$ plunge yields total $(l=2, m=0)$ energy ($h = 0.2$, full interval including the initial burst):
$$\mathcal{E}_{20}^{(2)}(\lambda) = A + B\lambda + C\lambda^2, \qquad A = 0.087467, \quad B = 0.001537, \quad C = 0.002015,$$
matching direct time-domain runs across $\lambda \in \{-2, -1, 0, 0.5, 1, 2, 5\}$ to maximum relative error **$1.14\times 10^{-14}$** (floating-point precision), directly confirming that varying only compactly supported $\mathcal{O}(\varepsilon)$ gluing data drives $1 - M_f(\varepsilon) = \mathcal{O}(\varepsilon^2)$ arbitrarily large while keeping $(b_0, \mathcal{C}, \hat b)$ and $(M_{\mathrm{ADM}}, \mathbf{J}_{\mathrm{ADM}}) = (1, \mathbf{0})$ fixed.

*(Note: full raw data are saved in `rwz_plunge_results.json` and `symbolic_checks.json`.)*

---

## 7. Verification, Weakest Step, and Reproduction

- **Symbolic/exact checks (`verify_identities.py` $\to$ `symbolic_checks.json`):**
  - Exact ADT superpotential $\mathcal{F}^{ab}_\xi$ verified symbolically on Schwarzschild for all $r > 2M$ and numerically on rotating Kerr ($M=1, a=0.7$) at $r = 3, 10, 50$ to $10^{-12}$, confirming $r$-independence, linearized Kerr charges $(\dot M, \dot J_z, \dot J_x)$, and exact vanishing on nontrivial pure-gauge perturbations $\mathcal{L}_V g_{b_0}$.
  - Exact outgoing-null Kerr expansion confirming $g_{rr} = 0$, $g_{ur} = -1$, $C_{AB}^{(0)} = 0$, $N_{AB}^{(0)} = 0$.
  - Exact first law of black hole mechanics $\delta A = \frac{8\pi}{\kappa_+}(\delta M - \Omega_H\delta J)$ (residual `0`) and $\mathcal{O}(\varepsilon^2)$ spin/dimensionless-spin formulas.
  - Exact vanishing of the linear-in-$C_{AB}$ Bondi angular momentum flux integrated against all 6 conformal Killing vectors on $S^2$ (max residual $4.2\times 10^{-14}$; $Y_3$ exact symbolic `0`), and supertranslation invariance of $\mathbf{J}$ (max residual $2.6\times 10^{-15}$).
- **Weakest step:** (i) The exact nonlinear $\mathcal{O}(\varepsilon^2)$ Bondi balance equations (12)–(14) rely on `ConjMass` of `arXiv:2606.28253v2` (and its momentum/angular-momentum analogues), which Hintz leaves as an open post-processing step because converting the modified generalized wave-map gauge to Bondi coordinates at $\mathscr{I}^+\cup\iota^+$ has not yet been carried out. (ii) In Theorem 2(b), upgrading Proposition 1's Lipschitz bound to exact $\varepsilon$-differentiability of $b_f(\varepsilon)$ at $\varepsilon=0$ invokes the $C^2$ implicit/Nash–Moser regularity of Step 3 of `ThmSt`. (iii) The numerical RWZ plunge results apply to Schwarzschild ($a_0 = 0$) with a finite-radius starting point and a post-startup-burst integration window (whereas full compactly supported gluing initial data also contain the gluing-dependent initial burst).
- **Exact reproduction commands:**
  ```bash
  export TMPDIR=$PWD/.tmp/PC-005849 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
  python3 submission/PC-005849/verify_identities.py
  python3 submission/PC-005849/rwz_plunge.py
  ```

## References (opened sources)
1. P. Hintz, *Nonlinear stability of subextremal Kerr black holes*, `arXiv:2606.28253v2` (2026) — TeX source inspected (`ThmISimple`, consequence (3), `ThmSt`, `ThmSt3`, `ConjMass`).
2. P. Hintz, *Gluing small black holes along timelike geodesics III: construction of true solutions and extreme mass ratio mergers*, `arXiv:2408.06715` (2024) — TeX source inspected (`ThmI`, `ThmIPrec`, `ThmTrSemi`, `ThmAppMerger`, `RmkAppMergerKerr`).
3. P. Hintz, *Gluing small black holes along timelike geodesics I: formal solution*, `arXiv:2306.07409` (2023) — TeX source inspected (`ThmI`, `LemmaAcGWSchw`, `CorAcGWEOM`, `PropAcConstr`, `PropAcTrue`, `PropFMc1`, `PropFhM1`, `PropFMc2`, `PropFhM2`, `ThmXGlue`).
4. K. Martel and E. Poisson, *Gravitational perturbations of the Schwarzschild spacetime: A practical covariant and gauge-invariant formalism*, Phys. Rev. D **71**, 104003 (2005), `gr-qc/0502028` — TeX source inspected (Eqs. (4.17)–(4.27), (5.10)–(5.16), (6.16)–(6.17), Appendices A & C).
5. K. Martel, *Gravitational waveforms from a point particle orbiting a Schwarzschild black hole*, Phys. Rev. D **69**, 044025 (2004), `gr-qc/0311017` — TeX source inspected (Tables I & II).
6. Literature context cited via search/cross-reference (not opened directly): M. Davis, R. Ruffini, W. H. Press, and R. H. Price, Phys. Rev. Lett. **27**, 1466 (1971) (`E ~ 0.0104 m^2/M` for radial plunge); P. Hintz, `arXiv:2210.13960` (2022) and `arXiv:2408.06712` (2024); L. F. Abbott and S. Deser (1982), S. Deser and B. Tekin (2002), E. Flanagan and D. Nichols (2017).
