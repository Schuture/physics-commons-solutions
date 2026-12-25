# PC-003575: Critical Jamming in Diluted $S^1$ Continuous Coloring and Structural Separation from Dense Mean-Field Universality

## 1. Summary and Verdict (`partial`)

We investigate **PC-003575**: (i) which structural properties of nonconvex continuous constraint satisfaction problems (cCSPs) yield identical critical jamming exponents (separating extended vs. localized weak forces), and (ii) for circular angular-separation constraints $d_{S^1}(x_i, x_j) \ge \theta$ on Erdős–Rényi graphs $G(N, c/N)$ at fixed finite mean degree $c$ and fixed $\theta$ in the collective-transition regime, determine the threshold in $c$, the small positive edge-gap and weak-force laws under the quadratic penalty $H = \frac{1}{2}\sum_{e \in E} [(\theta - d_e)_+]^2$, and compare against dense mean-field (MF) jamming exponents ($\gamma \approx 0.41269$, $\theta_e \approx 0.42311$, $\theta_\ell \simeq 0.17$).

Following `arXiv:2109.13645` (Sec. II.1; note $\alpha = M/N = c/2$), we study both:
- **Model H (homogeneous, $\omega_{ij} = 0$):** literally $d_{S^1}(x_i, x_j) \ge \theta$.
- **Model R (quenched random shifts, $\omega_{ij} \stackrel{\text{i.i.d.}}{\sim} \mathrm{Unif}[0, 2\pi)$):** $d_{S^1}(x_i - x_j - \omega_{ij}) \ge \theta$, the 1D Mari–Krzakala–Kurchan (MKK) model that suppresses crystallization.

**Core analytical results (proven in Sec. 3):**
1. **Structural separation criterion (zero transverse prestress in $d=1$):** For any harmonic cCSP $H = \frac{1}{2}\sum_e [(\theta - g_e(x))_+]^2$, the Hessian is $\mathcal{H} = \mathcal{S} - \mathcal{P}$ with stiffness $\mathcal{S} = \sum_e (\nabla g_e)(\nabla g_e)^T \succeq 0$ and prestress $\mathcal{P} = \sum_e f_e \nabla^2 g_e$ (plus $-\mu I_{T_x S^{N-1}}$ for spherical normalization). On $S^1$ ($d=1$), we prove unconditionally that no local minimum can contain an active edge at the cusp $d_{S^1}=0$; hence $\mathcal{P} \equiv 0$ and $\mathcal{H} = L(G_{\text{act}}) \succeq 0$ (unweighted graph Laplacian). Even smooth $S^1$ potentials (e.g., cosine) shift only the scalar longitudinal bond stiffness by $1 - O(f_e)$ and lack the transverse subspace orthogonal to $\nabla g_e$ required for buckling/marginal-stability prestress instabilities as $f_e \to 0^+$.
2. **Exact degree-2 reduction & resistor-network response:** Every local minimum with $H > 0$ has $z_i^{\text{act}} \ne 1$ ($G_{\text{act}} \subseteq \text{2-core}(G)$), and every $z_i^{\text{act}} = 2$ vertex enforces exact force equality $f_{e_1} = f_{e_2}$ along bare chains of stiffness $k_P = 1/\ell_P$. Independent force variables are chain forces $f_P$ (not raw edges $f_e$). Deleting a repulsive active edge lowers $H$ (before any contact change) by $-f_e^2/[2(1-R_{\text{eff}}(e))]$ and deepens its overlap by $\Delta d_e = -f_e R_{\text{eff}}(e)/[1-R_{\text{eff}}(e)] < 0$, with effective resistance $R_{\text{eff}}(e) = b_e^T L^+ b_e \in (0,1]$.
3. **Collective-transition regime:** For $\theta \in (0, 2\pi/3]$, every tree and cycle $C_\ell$ ($\ell \ge 3$) is satisfiable for *all* shift realizations $\omega_e$, so $c_s(\theta) \ge 1$ and finite excess-$\ge 1$ subgraphs occur with probability $O(1/N)\to 0$ (strictly collective transition). For $\theta \in (2\pi/3, \pi)$, triangles are UNSAT with probability $3\theta/\pi - 2 > 0$ in Model R (and probability $1$ in Model H), making the threshold non-collective.
4. **Exact Model H threshold theorem:** By a 3-line interval-partition proof, for any finite graph $G$ and integer $q \ge 2$, $G$ is $(2\pi/q)$-colorable iff $G$ is properly $q$-colorable. Thus $c_s^{\text{H}}(2\pi/q) = c_s^{\text{disc}}(q)$ exactly (from Zdeborová & Krzakala 2007, `arXiv:0704.1269`, Table II: $c_s^{\text{disc}}(3) = 4.687(2)$, $c_s^{\text{disc}}(4) = 8.901(2)$, $c_s^{\text{disc}}(5) = 13.669(2)$, $c_s^{\text{disc}}(6) = 18.880(2)$). For non-integer $r \in (q-1, q)$, $c_s^{\text{disc}}(q-1) \le c_s^{\text{H}}(2\pi/r) \le c_s^{\text{disc}}(q)$.
5. **Exact Model R Kesten–Stigum (KS) threshold:** The uniform BP fixed point has Fourier Jacobian eigenvalues $\lambda_k(\theta) = -\frac{\sin(k\theta)}{k(\pi-\theta)}$, maximized at $k=1$, giving $c_{\text{KS}}(\theta) = \big(\frac{\pi-\theta}{\sin\theta}\big)^2$ (and discrete clock $p=qd$ formula $c_{\text{KS}}(q,d) = \big[\frac{(p-2d+1)\sin(\pi/p)}{\sin(\pi(2d-1)/p)}\big]^2$, reducing to $(q-1)^2$ at $d=1$).

**Core numerical results (Sec. 4–5):**
- **Different universality class from dense MF in *all* tested protocols and *both* models, including $c \to \infty$:** Truncated power-law MLE and Kolmogorov–Smirnov (KS) tests on independent chain forces (`F_chain`) and active-network gaps (`G_actv`, both endpoints in $G_{\text{act}}$) yield **$\theta_F \approx 0$ and $\gamma \approx 0$** (strongly rejecting $\gamma_{\text{MF}} = 0.4126932$, $\theta_e = 0.4231075$, and $\theta_\ell \simeq 0.17$ at $6\sigma$–$40\sigma$ across large-$n$ datasets):
  - *Rapid-quench GD (Model R & H identical):* $c_J^{\text{GD}}(\pi/2) \approx 1.60\text{--}1.65$ (FSS $N=2000$ to $64000$, strictly inside the macroscopic ER 2-core $N_2/N \approx 0.25\text{--}0.30$ and far below $c_{\text{KS}}=2.467$), scaling as $c_J^{\text{GD}}(\theta) \approx (0.80\text{--}0.82)\pi/\theta = O(\theta^{-1})$ across $q=3\text{--}40$. Excess active degree scales linearly as $\delta z = z_{\text{act}} - 2 \approx 0.281(c - 1.578)^{1.013}$ ($\chi^2=0.14$, dof 3; `fit_gd_scaling.py` grid gives $c_J = 1.5780$, exp $= 1.0137$). At $q=4, c=3.50, N=16000$: `F_chain` ($[10^{-3},10^{-1}]$) $\theta_F = -0.0142\pm 0.0167$ (`KS*sqrt(n)` $=1.31$ vs $9.62$ for $\theta_e$, $5.02$ for $\theta_\ell$), `G_actv` ($[10^{-3},10^{-1}]$) $\gamma = +0.0021\pm 0.0188$ (`KS` $=1.19$ vs $10.09$ for $\gamma_{\text{MF}}$), and `G_actv` ($[3\times 10^{-3},2\times 10^{-1}]$) $\gamma = -0.0008\pm 0.0140$ (`KS` $=0.74$ vs $13.83$). Bond-opening Laplacian participation ratio is strictly $O(1)$ in $N$ (`PR` $= 15.34\pm 0.58 \to 14.69\pm 0.48 \to 14.98\pm 0.46$ at $c=2.50$, $N=2\text{k},8\text{k},32\text{k}$).
  - *Large graph-degree limit $c \to \infty, \theta \to 0$ at fixed $\hat{c} = c\theta/\pi$:* All observables (`Na/N`, `dz`, `E/(N\theta^2)`, `F_chain(0.1)`) collapse unchanged up to $c=200$ (with active degree remaining $O(1)$ while graph degree $c\to\infty$), and `G_actv(0.1)` tracks the exact uniform law $0.1\theta/(\pi-\theta)$. Thus **dilution is not what removes the dense MF exponents in this model**; the $d=1$ Laplacian ($\mathcal{P}\equiv 0$) geometry persists at $c \to \infty$.
  - *1RSB $m=1$ BP & quietly-planted RFOT state-following AQS ($q=20$):* Population dynamics reproduces `2109.13645`'s $q=20, d=10$ dynamic transition ($c_d \in (68,70)$ vs $2\alpha_d^{\text{flat}} = 69.26(4)$), with two-point heuristic $1/d\to 0$ extrapolations $c_d(20,\infty)\approx 65.5$, $c_c(20,\infty)\approx 66.5\text{--}67.0$. In the strictly quietly-planted window $c=62 < c_d(20,\infty)$ ($N=2000, 4000$), AQS $\theta$-compression gives `F_chain` $\theta_F = +0.0112\pm 0.0626$ and `G_actv` $\gamma = -0.0648\pm 0.0337$ ($N=4000$, `[1e-3,1e-1]`; `KS` $=0.56$ vs $2.33$ and $1.12$ vs $6.71$).
  - *Model R thermodynamic ground states above $c_s^{\text{R}}$ (exact 1-site SA):* Algorithmic lower bounds $c_s^{\text{R}}(2\pi/3) \ge 2.70$ ($N=200$), $c_s^{\text{R}}(\pi/2) \ge 5.00$ ($N=400$; $5.80$ on $N=200$), $c_s^{\text{R}}(\pi/10) \ge 62.0$ ($N=200$). Ground states strictly above $c_s^{\text{R}}$ also give $\theta_F \approx 0, \gamma \approx 0$.
  - *Model H crystal branch (Potts SA $\to$ FIRE):* `F_chain` gives $\theta_F = -0.0341\pm 0.0277$ ($q=3, c=4.95$) and $-0.0340\pm 0.0296$ ($q=4, c=9.50$). Active-network gaps `G_actv` follow a **finite-density half-Gaussian crystal peak** on $[0, 0.12]$ ($\sigma = 0.0909, \text{KS}=1.12$ at $q=3$; $\sigma = 0.0867, \text{KS}=0.72$ at $q=4$), giving $\gamma \approx 0$ once restricted below $\sigma$ (`+0.0113±0.0237` at $q=3$, `+0.0024±0.0470` at $q=4$). Naive wider windows mimic $\gamma \approx 0.41$ solely from the Gaussian roll-off.
  - *Slider/rattler artifact diagnosed:* In global `G_all`, overdamped GD puts $24.4\%$ of inactive edges at $h < 10^{-8}$ ($q=4, c=2.5$) and $0.974\%$ in planted $q=20, c=68$; FIRE inertia smears this atom into a spurious apparent $\gamma \approx 0.55$, while zero-energy hard-core MC solely on `deg_act == 0` vertices removes it completely ($G(10^{-8}): 0.00974 \to 0.00000$).

**Why verdict is `partial`:** We settle the diluted $S^1$ continuous coloring problem analytically (structural criterion, degree-2 reduction, collective regime, exact Model H integer-$\theta$ thresholds, exact Model R KS thresholds) and numerically with FSS/convergence/KS audits across four protocols (finding $\gamma \approx 0, \theta_F \approx 0$ throughout, distinct from dense MF). What remains open: (i) a rigorous mathematical proof of $\gamma=0, \theta_F=0$ on $G(N,c/N)$ and of a *sufficient* structural universality criterion covering *all* nonconvex cCSPs (e.g., $d \ge 2$ diluted MKK or higher-dimensional continuous coloring where transverse prestress exists), and (ii) exact asymptotic thermodynamic thresholds $c_s^{\text{R}}(\theta)$ and non-integer $c_s^{\text{H}}(\theta)$ (plus converged $d\to\infty$ $c_d, c_c$ for Model R).

---

## 2. Literature Verification and Scope

All cited prior works were opened and verified directly:
1. **Berthier, Biroli, Charbonneau, Corwin, Franz, Zamponi**, *J. Chem. Phys.* **151**, 010901 (2019), `arXiv:1902.10494`: Sec. VIII explicitly states that jamming in diluted random-graph cCSPs had not yet been tackled.
2. **Charbonneau, Corwin, Dennis, Díaz Hernández Rojas, Ikeda, Parisi, Ricci-Tersenghi**, *Phys. Rev. E* **104**, 014102 (2021), `arXiv:2011.10899` *(note: `files/problems.json` misattributes this paper to "Arceri, Corwin, and Charbonneau (2021)"; the PDF author list is Charbonneau et al.)*: Establishes $\gamma = 0.41269\ldots$ *(Table I has a digit typo `0.41629` vs. `0.41269` in the text)*, $\theta_e = 0.42311\ldots$, and $\theta_\ell \simeq 0.17$ for hard spheres in amorphous packings, while showing polydisperse FCC crystals have $\gamma_{\text{FCC}} \simeq 0.33$ and non-power-law $f_\ell$, and Mari–Kurchan packings have no localized buckler tail ($\theta_{\ell,\text{MK}} = 0$). (In `analyze_raw.py`, we test against $\theta_\ell = 0.17462 = 1 - 2\gamma_{\text{MF}}$, as well as $\gamma_{\text{MF}} = 0.4126932$ and $\theta_e = 0.4231075$.)
3. **Cavaliere, Lesieur, Ricci-Tersenghi**, *J. Stat. Mech.* **113302** (2021), `arXiv:2109.13645`: Studies the uniform flat measure on ER random-shift continuous coloring (1D MKK) using clock discretization $p = qd$. At $q=20, d=10$ reports $\alpha_d^{\text{flat}} = 34.63(2)$ ($c_d = 69.26(4)$) and $\alpha_d^{\text{opt}} = 37.71(1)$, and finds the continuous-to-RFOT transition just below $q = 14$. Does not compute SAT–UNSAT thresholds, gap/force laws, or jamming exponents.
4. **OpenAI**, *Microscopic jamming in the negative spherical perceptron* (September 24, 2026 preprint, GitHub PDF listed in `files/problems.json`): Proves a sharp feasibility threshold and limiting gap/force laws $G_J(u) = u^{1-\gamma+o(1)}$, $F_J(s) = s^{1+\theta+o(1)}$ with $\gamma = (2+\theta)^{-1}$, $0.4126930 < \gamma < 0.4126934$, and $0.4231063 < \theta < 0.4231088$ for the dense spherical perceptron with margin $-1$ and quadratic penalty. Does not treat diluted random graphs or $S^1$ continuous coloring.
5. **Zdeborová and Krzakala**, *Phys. Rev. E* **76**, 031131 (2007), `arXiv:0704.1269`, Table II: Cavity-method phase transitions for discrete $q$-coloring on $G(N, c/N)$: $q=3$: $(c_d, c_r, c_c, c_s) = (4, 4.66(1), 4, 4.687(2))$; $q=4$: $(8.353(3), 8.83(2), 8.46(1), 8.901(2))$; $q=5$: $(12.837(3), 13.55(2), 13.23(1), 13.669(2))$; $q=6$: $(17.645(5), 18.68(2), 18.44(1), 18.880(2))$.

Additional web searches up to December 2026 (`"continuous coloring" "jamming" "Erdos-Renyi" OR "sparse" OR "diluted" 2025 OR 2026`; `"Microscopic jamming" "perceptron" OR "continuous constraint satisfaction" "universality" 2025 OR 2026`; plus earlier searches on circular chromatic number, MKK $d=1$ jamming, and bucklers) found no prior solution to PC-003575.

---

## 3. Exact Analytical Results

Define the circular distance $d_{S^1}(\Delta) = \min_{n \in \mathbb{Z}} |\Delta - 2\pi n| \in [0, \pi]$, the violation $f_e = (\theta - d_{S^1}(x_u - x_v - \omega_e))_+$, the positive gap $h_e = \max(0, d_{S^1}(x_u - x_v - \omega_e) - \theta)/\theta$, and the quadratic penalty
$$H(x) = \frac{1}{2} \sum_{e=(u,v) \in E} f_e^2.$$

### 3.1 Structural Criterion: Transverse Prestress vs. $d=1$ Graph Laplacian

For a general cCSP with smooth inequality constraints $g_e(x) \ge \theta$ and quadratic penalty $H = \frac{1}{2}\sum_e [(\theta - g_e(x))_+]^2$ (possibly restricted to a manifold $\mathcal{M}$ such as $S^{N-1}$ with Lagrange multiplier $\mu$ via $\mathcal{L} = H - \frac{\mu}{2}(\|x\|^2 - 1)$), the Riemannian Hessian on active constraints $E_{\text{act}} = \{e : f_e > 0\}$ is
$$\mathcal{H} = \underbrace{\sum_{e \in E_{\text{act}}} (\nabla g_e)(\nabla g_e)^T}_{\mathcal{S} \succeq 0} - \underbrace{\sum_{e \in E_{\text{act}}} f_e \nabla^2 g_e}_{\mathcal{P}} - \mu I_{T_x S^{N-1}} \quad (\text{if } x \in S^{N-1}).$$
In both $d \ge 2$ sphere packings ($g_e = \|x_i - x_j\| - \sigma$, where $\nabla^2 g_e = r^{-1} P_\perp^{(e)} \otimes \begin{pmatrix}1&-1\\-1&1\end{pmatrix}$ acts on the $(d-1)$-dimensional transverse subspace orthogonal to $\nabla g_e$) and the negative spherical perceptron ($g_e = \xi_e \cdot x - \kappa$ with $\kappa < 0$, where $\mu = x \cdot \nabla H = |\kappa|\sum f_e + \sum f_e^2 > 0$ shifts the entire tangent space including $\ker(\mathcal{S})$), **negative curvature acts in directions orthogonal to $\mathcal{S}$**, enabling marginal stability and the nontrivial MF exponents $\gamma \approx 0.41269$, $\theta_e \approx 0.42311$.

**Proposition 1 (No cusps and zero prestress on $S^1$).** Let $\theta \in (0, \pi)$ and let $x^*$ be any local minimum of $H(x)$ on $(S^1)^N$ (for arbitrary shift choices $\omega_e$). Then:
1. No active edge sits at the cusp $d_{S^1}(x^*_u - x^*_v - \omega_e) = 0$.
2. On the active edge set $E_{\text{act}} = \{e : 0 < d_e < \theta\}$, $H$ is locally quadratic with exact Hessian $\mathcal{H} = L(G_{\text{act}}) \succeq 0$ (the unweighted graph Laplacian of $G_{\text{act}}$) and prestress $\mathcal{P} \equiv 0$.

*Proof.* (1) Suppose vertex $i$ is incident to $k \ge 1$ edges at $d_{S^1} = 0$, and let $g_i^{\text{smooth}} = \sum_{e \in \partial_{\text{act}}^{\text{smooth}}(i)} s_e f_e$ be the gradient from all smooth active edges at $i$ (where $s_e = \pm 1$). Perturbing only $x_i \to x_i \pm \epsilon$ for sufficiently small $\epsilon > 0$ changes every cusp edge from $\frac{1}{2}\theta^2$ to $\frac{1}{2}(\theta - \epsilon)^2 = \frac{1}{2}\theta^2 - \theta\epsilon + \frac{1}{2}\epsilon^2$, giving
$$\Delta H(\pm\epsilon) = \pm g_i^{\text{smooth}}\epsilon - k\theta\epsilon + O(\epsilon^2).$$
Choosing the sign opposite to $g_i^{\text{smooth}}$ yields $\min(\Delta H(+\epsilon), \Delta H(-\epsilon)) = -(|g_i^{\text{smooth}}| + k\theta)\epsilon + O(\epsilon^2) \le -k\theta\epsilon + O(\epsilon^2) < 0$, contradicting local minimality for every $k \ge 1$ and arbitrary $g_i^{\text{smooth}}$. Since $d_{S^1}=\pi > \theta$ is inactive, every active edge lies in the open interval $(0, \theta)$. (2) On $(0, \theta)$, $d_e = s_e(x_u - x_v - \omega_e)$ is affine ($\nabla^2 d_e = 0$), so $\mathcal{P} \equiv 0$ and $\mathcal{H} = \sum_{e \in E_{\text{act}}} b_e b_e^T = L(G_{\text{act}}) \succeq 0$, where $b_e = \hat{e}_u - \hat{e}_v$. $\square$

*Remark (Smooth $S^1$ potentials).* For any smooth pair potential $V_e(\Delta) = \frac{1}{2}[(\phi(\theta) - \phi(\Delta))_+]^2$ on $S^1$ (e.g., cosine penalty $\phi(\Delta) = -\cos\Delta$, $\theta \in (0, \pi/2)$), the pair relative coordinate is 1-dimensional, so $\nabla^2 V_e = [\phi'(\Delta)^2 - f_e \phi''(\Delta)] b_e b_e^T$ is strictly collinear with $\mathcal{S}_e$. Near jamming ($f_e \to 0^+$), $\phi'(\Delta)^2 - f_e \phi''(\Delta) = \phi'(\theta)^2(1 - O(f_e)) > 0$, so there is still **no transverse subspace** and no buckling instability. This predicts identical $\theta_F \approx 0, \gamma \approx 0$ exponents for the cosine penalty (confirmed numerically in Sec. 4.4).

### 3.2 Exact Degree-2 Reduction and Resistor-Network Bond Opening

At any local minimum with $H > 0$, force balance reads $\sum_{e \in \partial_{\text{act}}(i)} s_{ie} f_e = 0$ with $f_e > 0$ for every vertex $i$ (where $s_{ie} \in \{+1,-1\}$ is the sign of the force from edge $e$ on $i$). Therefore:
- **No $z_i^{\text{act}} = 1$ vertices exist:** A single positive term cannot sum to zero, so $G_{\text{act}} \subseteq \text{2-core}(G)$.
- **Exact force propagation along degree-2 chains:** At every $z_i^{\text{act}} = 2$ vertex, $s_{ie_1} f_{e_1} + s_{ie_2} f_{e_2} = 0$ implies $s_{ie_1} = -s_{ie_2}$ and **$f_{e_1} = f_{e_2}$ exactly**. Collapsing all degree-2 chains yields the reduced multigraph $G_{\text{red}}$ of branch nodes ($z_i^{\text{act}} \ge 3$) connected by bare chains $P$ of length $\ell_P$ (series spring stiffness $k_P = 1/\ell_P$, uniform force $f_P$), plus isolated pure cycles ($s_C = m_C - n_C + 1 = 1$, delta-spike force). Because a single chain repeats $f_P$ exactly $\ell_P$ times and longer (softer) chains carry smaller mean force (confirmed in Sec. 4.4), the raw edge force CDF `F_all` overweights soft chains relative to the independent chain-force CDF `F_chain`.
- **Linear-response opening identity:** Since $\mathcal{H} = L(G_{\text{act}})$, removing a repulsive active edge $e = (u,v)$ with $d_e = s_e(x_u^* - x_v^* - \omega_e) = \theta - f_e > 0$ ($s_e = \mathrm{sgn}(x_u^* - x_v^* - \omega_e)$) leaves remaining energy $H' = H - \frac{1}{2}f_e^2$ with gradient $\nabla H'(x^*) = +s_e f_e b_e$ ($b_e = \hat{e}_u - \hat{e}_v$) and Laplacian $L' = L - b_e b_e^T$. In a component with cyclomatic number $s_C \ge 2$, the linear relaxation is $\Delta x = -(L')^+(s_e f_e b_e)$ (exact as long as no other edge enters/leaves contact). By Sherman–Morrison, defining the effective resistance $R_{\text{eff}}(e) = b_e^T L^+ b_e \in (0, 1]$, we have $(L')^+ b_e = L^+ b_e / (1 - R_{\text{eff}}(e))$, so deleting $e$ **deepens** its overlap ($\Delta d_e = s_e b_e^T \Delta x < 0$) and lowers the total energy by:
  $$\Delta H_e = -\frac{1}{2}f_e^2 + \frac{1}{2}\nabla H'(x^*)^T \Delta x = -\frac{f_e^2}{2(1 - R_{\text{eff}}(e))}, \qquad \Delta d_e = -\frac{f_e R_{\text{eff}}(e)}{1 - R_{\text{eff}}(e)} < 0,$$
  giving linearized new violation $f_e^{\text{new}} = f_e/(1 - R_{\text{eff}}(e))$. On isolated $s_C = 1$ components (pure cycles), $R_{\text{eff}}(e) = 1$ and removing $e$ relaxes the entire component to $H = 0$ (strictly localized defect).

### 3.3 Collective-Transition Regime

**Proposition 2.** On simple Erdős–Rényi graphs $G(N, c/N)$ at fixed finite $c$:
- For $\theta \in (0, 2\pi/3]$, every tree and every unicyclic component is satisfiable for *all* shift realizations $\omega_e$ (both Model H and Model R). Because fixed finite connected subgraphs with excess $\ge 1$ occur with probability $O(1/N) \to 0$, $c_s(\theta) \ge 1$ and any SAT–UNSAT transition is strictly collective.
- For $\theta \in (2\pi/3, \pi)$, triangles $C_3$ are UNSAT with probability $1$ in Model H and probability $3\theta/\pi - 2 > 0$ in Model R. Since $G(N, c/N)$ contains $\mathrm{Poisson}(c^3/6)$ triangles, $P(\text{SAT}) \to \exp(-c^3 p_\triangle/6) < 1$ for every $c > 0$ (non-collective).

*Proof.* Recursively peel degree-1 vertices: given any $x_j$, the allowed arc for a leaf $i$ has length $2\pi - 2\theta > 0$. On the remaining 2-core, any component of excess $0$ is a simple cycle $C_\ell$ ($\ell \ge 3$). Going around $C_\ell$, the edge separations $d_e \in [\theta, 2\pi-\theta]$ must satisfy $\sum_{e=1}^\ell d_e \equiv -\sum \omega_e \pmod{2\pi}$. Each interval has length $2\pi - 2\theta$, so the $\ell$-fold Minkowski sum has length $\ell(2\pi - 2\theta) \ge 3(2\pi/3) = 2\pi$ whenever $\theta \le 2\pi/3$, covering $S^1$. For $\theta > 2\pi/3$, the 3-fold sum has length $6\pi - 6\theta < 2\pi$, leaving an infeasible arc of fraction $(2\pi - (6\pi - 6\theta))/(2\pi) = 3\theta/\pi - 2 > 0$ for Model R (and containing $0$ for Model H, since $3\theta > 2\pi$ and $3(2\pi-\theta) < 4\pi$). $\square$

### 3.4 Exact Model H Threshold at $\theta = 2\pi/q$

**Proposition 3.** For any finite graph $G$ and any integer $q \ge 2$, $G$ satisfies $d_{S^1}(x_i, x_j) \ge 2\pi/q$ on all edges iff $G$ is properly $q$-colorable.

*Proof.* ($\Leftarrow$) Map discrete color $k \in \{0, \dots, q-1\}$ to $x_i = 2\pi k/q$; distinct colors satisfy $d_{S^1} \ge 2\pi/q$. ($\Rightarrow$) Given a feasible $x : V \to [0, 2\pi)$, partition $[0, 2\pi)$ into $q$ half-open arcs $I_k = [2\pi k/q, 2\pi(k+1)/q)$ of length $2\pi/q$. Any two vertices in the same $I_k$ satisfy $d_{S^1}(x_i, x_j) \le |x_i - x_j| < 2\pi/q$, so they cannot be adjacent. Thus $c(i) = k$ for $x_i \in I_k$ is a proper $q$-coloring. $\square$

By monotonicity in $\theta$, it follows immediately that for integer $q \ge 3$,
$$c_s^{\text{H}}(2\pi/q) = c_s^{\text{disc}}(q),$$
and for non-integer $r \in (q-1, q)$,
$$c_s^{\text{disc}}(q-1) \le c_s^{\text{H}}(2\pi/r) \le c_s^{\text{disc}}(q).$$
From `arXiv:0704.1269` Table II: $c_s^{\text{H}}(2\pi/3) = 4.687(2)$, $c_s^{\text{H}}(\pi/2) = 8.901(2)$, $c_s^{\text{H}}(2\pi/5) = 13.669(2)$, $c_s^{\text{H}}(\pi/3) = 18.880(2)$.

### 3.5 Exact Model R Kesten–Stigum Threshold

In Model R on a locally tree-like graph, linearizing the BP message recursion around the uniform paramagnetic fixed point $m(\phi) = (2\pi)^{-1}$ yields Fourier-mode multipliers
$$\lambda_k(\theta) = -\frac{\int_{-\theta}^{\theta} e^{ik\Delta}\,d\Delta}{2\pi - 2\theta} = -\frac{\sin(k\theta)}{k(\pi - \theta)} \qquad (k \ge 1).$$
Since $|\sin(k\theta)| \le k\sin\theta$ for $\theta \in (0, \pi)$ and $k \ge 1$, the leading instability is at $k=1$, giving the exact continuous Kesten–Stigum threshold
$$c_{\text{KS}}(\theta) = \lambda_1(\theta)^{-2} = \left(\frac{\pi - \theta}{\sin\theta}\right)^2, \qquad \alpha_{\text{KS}}(\theta) = \frac{1}{2} c_{\text{KS}}(\theta).$$
For the discrete clock approximation $p = qd$ (forbidden $|a-b|_p < d$, $n_{\text{allow}} = p - (2d-1)$) used in `bp_prod.cpp` and `2109.13645`, the Dirichlet kernel gives
$$\lambda_1(q,d) = -\frac{\sin(\pi(2d-1)/p)}{n_{\text{allow}}\sin(\pi/p)}, \qquad c_{\text{KS}}(q,d) = \lambda_1(q,d)^{-2}.$$
As a sanity check, at $d=1$ ($p=q$), $c_{\text{KS}}(q,1) = (q-1)^2$, recovering the exact discrete $q$-coloring KS threshold. Key values (`check_theory.py`):
- $q=3$ ($\theta=2\pi/3$): $c_{\text{KS}} = 4\pi^2/27 = 1.4622$
- $q=4$ ($\theta=\pi/2$): $c_{\text{KS}} = \pi^2/4 = 2.4674$ ($d=10$: $2.7315$)
- $q=6$ ($\theta=\pi/3$): $c_{\text{KS}} = 5.8487$
- $q=14$ ($\theta=\pi/7$): $c_{\text{KS}} = 38.5176$ ($d=5$: $48.4877$)
- $q=20$ ($\theta=\pi/10$): $c_{\text{KS}} = 83.7182$ ($d=5$: $104.9685$, $d=10$: $93.4862$, $d=20$: $88.4100$)

As $\theta \to 0$, $c_{\text{KS}}(\theta) \sim \pi^2/\theta^2 = O(\theta^{-2})$.

---

## 4. Numerical Results

All C++ solvers use `OMP_NUM_THREADS=1`, double precision, FIRE minimization with `dt_max = 0.35`, `gtol = 1e-12`, and strict active-edge threshold `f_thr = max(1e-10*theta, 100*gmax*theta)` (yielding `z1 = 0` on all converged production graphs). Exact truncated power-law MLE for $\text{pdf}(x) \propto x^\beta$ on $[x_{\min}, x_{\max}]$, Fisher standard errors, and Kolmogorov–Smirnov statistics `KS*sqrt(n)` are computed by `analyze_raw.py` (where $\beta = \theta_F$ for forces and $\beta = -\gamma$ for gaps).

### 4.1 1RSB $m=1$ BP Population Dynamics (Model R)

Using modulo-free $O(p)$ circular convolution and Rao-Blackwellized complexity SE (`bp_prod.cpp`, `logs/task-247.log`):

| $q$ | $d$ | $p=qd$ | $U$ | $c_{\text{KS}}(q,d)$ | $c$ scan highlights (`qov`, $\Sigma \pm \text{SE}$) | $c_d$ bracket | $c_c$ bracket |
|---:|---:|---:|---:|---:|---|---|---|
| 4 | 10 | 40 | 5000 | 2.73 | $2.60$: $0.00027$; $2.80$: $0.03713$; $3.20$: $0.18145$ | $\approx c_{\text{KS},d}$ (continuous) | $\approx c_{\text{KS},d}$ |
| 14 | 5 | 70 | 5000 | 48.49 | $42$: $0.00009$; $45$: $0.81680$ ($+0.0321\pm 0.0395$); $48$: $0.92996$ ($-0.1108\pm 0.0427$) | $(42, 45)$ | $(45, 48)$ |
| 20 | 5 | 100 | 5000 | 104.97 | $72$: $0.00008$; $74$: $0.84054$ ($+0.0292\pm 0.0555$); $78$: $0.94909$ ($+0.0516\pm 0.0554$); $80$: $0.96205$ ($-0.1880\pm 0.0579$) | $(72, 74)$ | $(78, 80)$ |
| 20 | 10 | 200 | 4000 | 93.49 | $68$: $0.00009$; $70$: $0.87798$ ($+0.0918\pm 0.0586$); $72$: $0.92792$ ($-0.0623\pm 0.0647$); $74$: $0.95547$ ($-0.0482\pm 0.0590$); $76$: $0.96592$ ($-0.1509\pm 0.0623$) | $(68, 70)$ | $(70, 76)$ |

At $q=20, d=10$, our $c_d \in (68, 70)$ agrees directly with `arXiv:2109.13645`'s $2\alpha_d^{\text{flat}} = 69.26(4)$, while $q=4, d=10$ confirms a continuous transition right at $c_{\text{KS},d} = 2.73$. A heuristic two-point linear $1/d \to 0$ extrapolation from $d=5, 10$ gives $c_d(20, \infty) \approx 65.5$ and $c_c(20, \infty) \approx 66.5$ (in `check_theory.py:104`, using $78.5, 72.5$; using the exact bracket midpoints $79.0, 73.0$ of $(78,80)$ and $(70,76)$ gives $67.0$ — rough estimates given $\Sigma$ SE $\approx 0.06$ and only two $d$ values; we therefore run quietly-planted state-following at $c = 62.0$ strictly below $65.5$ in Sec. 4.5).

### 4.2 Rapid-Quench GD Jamming: FSS ($N = 2000$ to $64000$), Scaling, and Dense Limit

From `gd_prod.cpp` (`logs/task-211.log` and `logs/task-336.log`), random-initial-condition GD gives **identical jamming behavior for Model H and Model R** (e.g., at $q=4, c=3.50, N=32000$: Model R has $N_{\text{act}}/N = 0.43146\pm 0.00114$, $\delta z = 0.54438\pm 0.00154$, $mf/\theta = 0.16815\pm 0.00048$, $E/(N\theta^2) = 1.2877\times 10^{-2}$; Model H has $0.43248\pm 0.00166$, $0.54897\pm 0.00238$, $0.16885\pm 0.00048$, $1.3043\times 10^{-2}$).

**Finite-size scaling near $c_J^{\text{GD}}(\pi/2)$ (Model R, $q=4$; $20$ seeds for $N\le 32000$ except $c=1.60$ with $10$ seeds; $10$ seeds for $N=64000$).** *Convention:* `Na/N` and `E/(N\theta^2)` average over *all* seeds (counting SAT seeds as $0$), whereas `dz`, `mf/th`, and `gv/N` condition on *jammed* runs only (which is why `gv/N` exceeds `Na/N` at $c=1.55, 1.60, N=64\text{k}$). The `dz = 0` states just below/at $c_J^{\text{GD}}$ are metastable wound-up pure cycles (globally SAT by Proposition 2; e.g., independent check at $c=1.60, N=2000$ found 3/10 jammed instances including pure cycles of lengths $L=11, 17$ with $\sum d_e/(2\pi) = 2.680, 4.018$).

| $c$ | 2-core $N_2/N$ | $N=2000$ $N_a/N$ | $N=8000$ $N_a/N$ | $N=32000$ $N_a/N$ ($\delta z$) | $N=64000$ $N_a/N$ ($\delta z$, $P_{\text{jam}}$) |
|---:|---:|---:|---:|---|---|
| 1.55 | 0.2464 | $0.00223\pm 0.00091$ | $0.00157\pm 0.00046$ | $0.00011\pm 0.00008$ ($0.0163$) | $0.00015\pm 0.00012$ ($0.0000$, $0.30$) |
| 1.60 | 0.2742 | — | — | $0.00049\pm 0.00029$ ($0.0000$) | $0.00026\pm 0.00012$ ($0.0000$, $0.60$) |
| 1.65 | 0.3016 | $0.00320\pm 0.00118$ | $0.00289\pm 0.00085$ | $0.00178\pm 0.00045$ ($0.0152$) | $0.00170\pm 0.00070$ ($0.0121$, $0.80$) |
| 1.75 | 0.3544 | $0.01053\pm 0.00347$ | $0.00914\pm 0.00167$ | $0.01004\pm 0.00110$ ($0.0461\pm 0.0051$) | $0.00860\pm 0.00114$ ($0.0392\pm 0.0042$, $1.00$) |
| 2.00 | 0.4730 | $0.05347\pm 0.00518$ | $0.04825\pm 0.00290$ | $0.05247\pm 0.00152$ ($0.1175\pm 0.0026$) | $0.05212\pm 0.00135$ ($0.1155\pm 0.0027$, $1.00$) |
| 2.30 | 0.5895 | $0.12540\pm 0.00476$ | $0.12757\pm 0.00241$ | $0.12863\pm 0.00102$ ($0.2021\pm 0.0023$) | — |
| 2.80 | 0.7307 | $0.25678\pm 0.00531$ | $0.26267\pm 0.00213$ | $0.26304\pm 0.00127$ ($0.3435\pm 0.0021$) | — |
| 3.50 | 0.8510 | $0.43048\pm 0.00468$ | $0.42689\pm 0.00249$ | $0.43146\pm 0.00114$ ($0.5444\pm 0.0015$) | — |

Thus **$c_J^{\text{GD}}(\pi/2) \approx 1.60\text{--}1.65$** — strictly far above the ER 2-core threshold ($c_{2\text{-core}} = 1.0$, where $N_2/N = 0.25\text{--}0.30$ already at $c=1.55\text{--}1.65$) and strictly far below $c_{\text{KS}}(\pi/2) = 2.467$ and $c_s^{\text{R}}(\pi/2) \ge 5.0$. Weighted power-law fits on $N=32000$ (`check_theory.py` / inline fit from `task-211.log`):
- `dz` on $c \in [1.75, 2.30]$: $c_J = 1.5930$, exp $= 0.9823\pm 0.0299$, $\chi^2 = 0.00$ (dof 1); on $[1.75, 2.80]$: $c_J = 1.5875$, exp $= 0.9966\pm 0.0142$, $\chi^2 = 0.01$ (dof 2); on $[1.75, 3.50]$: $c_J = 1.5785$, exp $= 1.0132\pm 0.0076$, $\chi^2 = 0.14$ (dof 3; on `fit_gd_scaling.py`'s coarser `221`-point grid, $c_J = 1.5780$, exp $= 1.0137$, $A = 0.2807$, $\chi^2 = 0.14$).
- `Na/N`, `mf/th`, and `E/(N\theta^2)` curve due to upper-range saturation ($N_a/N \le 1$); near threshold ($c \in [1.75, 2.30]$), $N_a/N$ vanishes with exponent $\approx 1.54$ ($\chi^2=0.02$, dof 1), causing $E/(N\theta^2)$ to vanish much faster than dense $(c - c_J)^2$ (apparent exponent $\approx 2.4\text{--}3.7$ depending on fit window).

**Scaling with $\theta$ and large graph-degree limit $c \to \infty, \theta \to 0$ (`gd_theta_scan.cpp`, `logs/task-259.log`):**
- Across $q = 3, 4, 6, 10, 20, 40$ ($N=4000, 8$ seeds), rescaling $\hat{c} = c\theta/\pi = 2c/q$ collapses all observables cleanly: at $\hat{c} = 0.800$, $N_a/N = 0.0015\text{--}0.0041$; at $\hat{c} = 1.200$, $N_a/N = 0.1457\text{--}0.1551$ and $\delta z = 0.2129\text{--}0.2270$; at $\hat{c} = 2.000$, $N_a/N = 0.5233\text{--}0.5308$ and $\delta z = 0.6887\text{--}0.7073$. Thus $c_J^{\text{GD}}(\theta) = \hat{c}_J^{\text{GD}}\pi/\theta$ with $\hat{c}_J^{\text{GD}} \approx 0.80\text{--}0.82$ ($O(\theta^{-1})$, vs. $c_{\text{KS}} = O(\theta^{-2})$).
- At fixed $\hat{c} = 2.500$ ($N=2000, 5$ seeds) as the *graph* mean degree $c$ increases $20\times$ ($c = 10, 25, 50, 100, 200$; $q = 8, 20, 40, 80, 160$, keeping the *active* degree $O(1)$):
  - $N_a/N$: `0.6824, 0.6827, 0.6946, 0.6703, 0.6931`
  - $\delta z$: `1.0323, 1.0171, 1.0401, 1.0502, 1.0209`
  - $E/(N\theta^2)$: `0.04148, 0.04255, 0.04212, 0.04191, 0.04259`
  - `F_chain(0.1)`: `0.0654, 0.0649, 0.0605, 0.0601, 0.0678`
  - `G_actv(0.1)`: `0.03144, 0.01161, 0.00555, 0.00252, 0.00119` vs. exact uniform $0.1\theta/(\pi-\theta)$: `0.03333, 0.01111, 0.00526, 0.00256, 0.00127`.
  Same collapse holds at $\hat{c} = 1.600$. **Dilution does not cause the departure from dense MF exponents; the $d=1$ Laplacian geometry ($\mathcal{P}\equiv 0$) persists at $c \to \infty$** (indeed, Proposition 1 holds identically even at fixed $\theta$ as $c \to \infty$).

**Quasi-localized bond-opening response (`gd_prod pr`, `logs/task-211.log`):**
- $q=4, c=2.50$ ($\langle N_g \rangle = 359.6 \to 1444.4 \to 5653.6$ for $N=2\text{k}, 8\text{k}, 32\text{k}$): weak ($f<0.1$) `PR` $= 15.34\pm 0.58 \to 14.69\pm 0.48 \to 14.98\pm 0.46$ ($R_{\text{eff}} = 0.895\pm 0.003$); typical ($0.5<f<2$) `PR` $= 16.05\pm 0.61 \to 16.15\pm 0.53 \to 16.13\pm 0.52$.
- $q=4, c=2.15$ ($\langle N_g \rangle = 318.9 \to 1415.7 \to 2764.9$ for $N=4\text{k}, 16\text{k}, 32\text{k}$): weak `PR` $= 19.93\pm 0.70 \to 21.50\pm 0.66 \to 22.93\pm 0.73$ ($R_{\text{eff}} = 0.933\pm 0.002$); typical `PR` $= 26.13\pm 0.83 \to 24.73\pm 0.80 \to 24.44\pm 0.73$.
Both weak and typical excitations are strictly $O(1)$ (localized) in $N$ and grow only with bare chain length $\sim 1/\delta z$.

### 4.3 Exact Truncated Power-Law MLE and KS Tests Across All Four Regimes

Summary from `analyze_raw.py` (`logs/task-224.log` and `logs/task-336.log`). Hypothesis tests compare against $\gamma_{\text{MF}} = 0.4126932$, $\theta_e = 0.4231075$, and $\theta_\ell = 0.17462$ (note KS $p=0.05$ threshold is `KS*sqrt(n) = 1.36`):

| Regime & dataset | Observable | Window $[x_{\min}, x_{\max}]$ | $n$ | MLE exponent $\pm$ SE | $z$ vs. MF | `KS*sqrt(n)` ($0$ vs. MF) |
|---|---|---|---:|---:|---:|---|
| GD, R $q=4, c=3.50, N=16\text{k}$ | `F_chain` | $[10^{-3}, 10^{-1}]$ | 4481 | $\theta_F = -0.0142 \pm 0.0167$ | $-26.1\sigma$ ($\theta_e$), $-11.3\sigma$ ($\theta_\ell$) | `1.31` vs. `9.62` ($\theta_e$), `5.02` ($\theta_\ell$) |
| GD, R $q=4, c=3.50, N=16\text{k}$ | `F_z33` | $[10^{-3}, 10^{-1}]$ | 1975 | $\theta_F = +0.0242 \pm 0.0258$ | $-15.5\sigma$ ($\theta_e$), $-5.8\sigma$ ($\theta_\ell$) | `0.77` vs. `6.03` ($\theta_e$), `2.98` ($\theta_\ell$) |
| GD, R $q=4, c=3.50, N=16\text{k}$ | `G_actv` | $[3\times 10^{-3}, 2\times 10^{-1}]$ | 7048 | $\gamma = -0.0008 \pm 0.0140$ | $-29.6\sigma$ | `0.74` vs. `13.83` |
| GD, R $q=4, c=2.40, N=16\text{k}$ | `F_chain` | $[3\times 10^{-3}, 2\times 10^{-1}]$ | 1586 | $\theta_F = +0.0006 \pm 0.0294$ | $-14.3\sigma$ ($\theta_e$), $-5.9\sigma$ ($\theta_\ell$) | `0.55` vs. `5.14` ($\theta_e$), `2.54` ($\theta_\ell$) |
| GD, R $q=4, c=2.40, N=16\text{k}$ | `G_actv` | $[3\times 10^{-3}, 2\times 10^{-1}]$ | 530 | $\gamma = +0.0108 \pm 0.0506$ | $-7.9\sigma$ | `0.53` vs. `3.92` |
| GD, R $q=20, c=16, N=4\text{k}$ | `F_chain` | $[3\times 10^{-3}, 2\times 10^{-1}]$ | 1090 | $\theta_F = +0.0043 \pm 0.0356$ | $-11.8\sigma$ ($\theta_e$), $-4.8\sigma$ ($\theta_\ell$) | `0.66` vs. `4.50` ($\theta_e$), `2.27` ($\theta_\ell$) |
| GD, R $q=20, c=16, N=4\text{k}$ | `G_actv` | $[3\times 10^{-3}, 2\times 10^{-1}]$ | 796 | $\gamma = -0.0076 \pm 0.0417$ | $-10.1\sigma$ | `0.51` vs. `4.53` |
| Planted AQS, R $q=20, c=62, N=2\text{k}, \epsilon=0.1$ | `F_chain` | $[10^{-3}, 10^{-1}]$ | 272 | $\theta_F = -0.0526 \pm 0.0663$ | $-7.2\sigma$ ($\theta_e$), $-3.4\sigma$ ($\theta_\ell$) | `1.18` vs. `3.12` ($\theta_e$), `2.03` ($\theta_\ell$) |
| Planted AQS, R $q=20, c=62, N=2\text{k}, \epsilon=0.1$ | `G_actv` | $[10^{-3}, 10^{-1}]$ | 1021 | $\gamma = +0.0091 \pm 0.0351$ | $-11.5\sigma$ | `0.76` vs. `5.93` |
| Planted AQS, R $q=20, c=62, N=4\text{k}, \epsilon=0.1$ | `F_chain` | $[3\times 10^{-3}, 2\times 10^{-1}]$ | 662 | $\theta_F = -0.0015 \pm 0.0455$ | $-9.3\sigma$ ($\theta_e$), $-3.9\sigma$ ($\theta_\ell$) | `0.38` vs. `3.32` ($\theta_e$), `1.60` ($\theta_\ell$) |
| Planted AQS, R $q=20, c=62, N=4\text{k}, \epsilon=0.1$ | `G_actv` | $[10^{-3}, 5\times 10^{-2}]$ | 574 | $\gamma = -0.0478 \pm 0.0518$ | $-8.9\sigma$ | `0.91` vs. `4.41` |
| GS (1-site SA), R $q=3, c=3.60, N=400$ | `F_chain` | $[3\times 10^{-3}, 2\times 10^{-1}]$ | 169 | $\theta_F = +0.0722 \pm 0.0939$ | $-3.7\sigma$ ($\theta_e$) | `0.58` vs. `2.04` ($\theta_e$) |
| GS (1-site SA), R $q=4, c=6.50, N=400$ | `F_chain` | $[10^{-3}, 10^{-1}]$ | 104 | $\theta_F = -0.0376 \pm 0.1082$ | $-4.3\sigma$ ($\theta_e$) | `0.64` vs. `1.80` ($\theta_e$) |
| GS (1-site SA), R $q=4, c=6.50, N=400$ | `G_actv` | $[10^{-3}, 10^{-1}]$ | 238 | $\gamma = -0.0146 \pm 0.0739$ | $-5.8\sigma$ | `0.69` vs. `2.74` |
| GS (1-site SA), R $q=20, c=72, N=200$ | `G_actv` | $[3\times 10^{-3}, 2\times 10^{-1}]$ | 388 | $\gamma = -0.0344 \pm 0.0607$ | $-7.4\sigma$ | `0.97` vs. `3.92` |
| Model H crystal, $q=3, c=4.95, N=2\text{k}$ | `F_chain` | $[10^{-3}, 10^{-1}]$ | 1594 | $\theta_F = -0.0341 \pm 0.0277$ | $-16.5\sigma$ ($\theta_e$), $-7.5\sigma$ ($\theta_\ell$) | `1.02` vs. `5.79` ($\theta_e$), `3.22` ($\theta_\ell$) |
| Model H crystal, $q=3, c=4.95, N=2\text{k}$ | `G_actv` | $[3\times 10^{-4}, 3\times 10^{-2}]$ | 2234 | $\gamma = +0.0113 \pm 0.0237$ | $-17.0\sigma$ | `0.80` vs. `8.30` |
| Model H crystal, $q=4, c=9.50, N=1\text{k}$ | `F_chain` | $[10^{-3}, 10^{-1}]$ | 1396 | $\theta_F = -0.0340 \pm 0.0296$ | $-15.4\sigma$ ($\theta_e$), $-7.1\sigma$ ($\theta_\ell$) | `1.67` vs. `5.97` ($\theta_e$), `3.51` ($\theta_\ell$) |
| Model H crystal, $q=4, c=9.50, N=1\text{k}$ | `G_actv` | $[3\times 10^{-4}, 10^{-2}]$ | 743 | $\gamma = +0.0024 \pm 0.0470$ | $-8.7\sigma$ | `0.54` vs. `4.11` |

*Notes on apparent small negative drifts:*
1. For `raw_R_q4_c3.50_F_chain.txt` (`check_theory.py`), a pure exponential density $p_F(f) \propto e^{-0.357 f}$ fits $[10^{-3}, 0.3]$ ($n=13135$) with **`KS*sqrt(n) = 0.49`**, and predicts apparent truncated power-law slopes $-0.0104$ ($[10^{-3}, 10^{-1}]$), $-0.0216$ ($[3\times 10^{-3}, 2\times 10^{-1}]$), and $-0.0360$ ($[10^{-2}, 3\times 10^{-1}]$) — matching observed $-0.0142$, $-0.0304$, and $-0.0392$ within $<1\sigma$.
2. For `F_all`, repeated forces along bare chains inflate `KS*sqrt(n)` (e.g., at $q=4, c=2.40$, $[10^{-3}, 10^{-1}]$: `3.01` on `F_all` vs. `0.79` on `F_chain`).
3. At `q=20, c=62, N=4000, eps=0.1`, `G_actv` drifts slightly negative on wider windows (`-0.0686±0.0242` on $[3\times 10^{-3}, 2\times 10^{-1}]$, `KS=1.80` vs. `9.20` for MF), reflecting slight finite-$\epsilon$ cage enhancement (`G_actv(0.3)=0.0404` vs. global uniform `0.0381`).

### 4.4 Mechanism Diagnostics: Slider Artifact, Chain-Length Bias, and Cosine Penalty

1. **Slider/rattler artifact in `G_all` (`diag_mechanisms.cpp`, `logs/task-178.log`; `check_od_dt.cpp`, `logs/task-197.log`; `eq_pt_conv_and_slider.cpp`, `logs/task-266.log`):**
   - At $q=4, c=2.5, N=2000$: Overdamped GD places **24.4%** of all inactive edges (`39.7%` of `0-active-end` edges) at $h < 10^{-8}$; FIRE inertia smears this delta atom over $10^{-8}\text{--}10^{-2}$ (`G_all`: `7.52e-4` at $10^{-8}$, `2.91e-3` at $10^{-6}$, `1.17e-2` at $10^{-4}$, `3.45e-2` at $10^{-3}$), mimicking a fake $\gamma_{\text{fake}} \approx 0.55$. In contrast, `G_actv` has `0.0000` at $10^{-8}, 10^{-6}, 10^{-4}$ in both FIRE and OD.
   - On planted $q=20, c=68, \theta = 1.10\theta_0, N=2000$, OD converges identically at `dt=0.005` and `dt=0.001` (`G(1e-8) = 0.00974`; excess counts `2,6,24,61,143,331,891` at $10^{-5}\text{--}10^{-1}$). Running 200 sweeps of **zero-energy hard-core MC exclusively on `deg_act == 0` vertices** (`n_free = 1951/2000`, `E_before = E_after = 1.122e-12`) drops **`G(1e-8)` from `0.00974` to `0.00000`**, leaving counts `0, 3, 20, 54, 183, 480, 1358` ($\approx 0.27 u^{0.9\text{--}1.0}$, $\gamma \approx 0$, enhanced over global uniform $0.1236 u$ due to tight RFOT cages).
2. **Chain-length vs. force correlation (`logs/task-178.log`, $q=4, c=2.5, N=4000$):** Mean force $\langle f/\bar{f} \mid \ell_P \rangle$ decreases monotonically with bare chain length $\ell_P$ ($L=1$: `1.3122`, $L=2$: `1.3115`, $L=3$: `1.0109`, $L=6$: `0.9238`, $L=8$: `0.5890`, $L=11$: `0.5110`), matching the series-spring stiffness $k_P = 1/\ell_P$ and explaining why `F_all` biases weak-force statistics relative to `F_chain`.
3. **Cosine vs. arc-length penalty (`logs/task-178.log`, $q=6, \theta=\pi/3, c=4.0, N=4000$):** Both give $\theta_F \approx 0$ (`ARC F(0.1)=0.0800`, `COS F(0.1)=0.0690`) and $\gamma \approx 0$ (`ARC G_act(0.1)=0.0538`, `COS G_act(0.1)=0.0479`, exact uniform `0.0500`), confirming Proposition 1's remark that smooth $S^1$ curvature does not induce buckling.

### 4.5 Quietly-Planted RFOT State-Following (`planted_aqs.cpp`, `q=20`)

At $c = 62.0 < c_d(20, \infty) \approx 65.5$ (`logs/task-336.log`), configurations stay inside the planted cage (`q_planted = 0.9943`, stable under `hc_sw = 200` vs. `1000`, giving `thJ/th0 = 1.1176` vs. `1.1247`, `Fc(0.1) = 0.0636` vs. `0.0629`, `Ga(0.1) = 0.01257` vs. `0.01233`). Doubling $N = 2000 \to 4000$ leaves `thJ/th0 = 1.1176 -> 1.1267`, `E/(N\theta^2) = 4.135e-4 -> 4.475e-4`, and `G_actv(0.1) = 0.01257 -> 0.01282` (global uniform $0.1\theta_J/(\pi-\theta_J) = 0.01270$) invariant. At fixed minimal circuit ($\epsilon = 10^{-3} \to 3\times 10^{-3}$), $E \propto \epsilon^2$ (`3.807e-9 -> 3.853e-8`); as new active edges join ($\epsilon \ge 10^{-2}$), $E$ steepens to $\sim \epsilon^{2.5\text{--}3}$. Raw MLE at $\epsilon = 0.1$ (Table 4.3) gives $\theta_F \approx 0$ and $\gamma \approx 0$. (Same behavior holds at $c=66, 68, 74$.)

### 4.6 Model R Threshold Brackets and Convergence Audit (`exact_1site_sat.cpp`)

**PT swap-freezeout catch (`logs/task-266.log`):** At $N=400$, parallel tempering with `nrep=10, sw=1500` suffered swap freezeout (`swap_min = 0.000, swap_mean = 0.022`) and falsely reported `P_sat = 0.00` at $q=3, c=2.4$ and $q=4, c=4.3$. Increasing to `nrep=24, sw=3000` jumped `P_sat` to `0.90 (9/10)` at $q=3, c=2.4$, `1.00 (10/10)` at $q=4, c=4.3$, `0.90 (9/10)` at $q=4, c=4.7$, and `0.10 (1/10)` at $q=4, c=5.5$.

**Exact $O(k \log k)$ 1-site piecewise-quadratic SA (`logs/task-288.log`, `logs/task-336.log`; note `exact_1site_sat.cpp` does not echo `sweeps`/`restarts` to stdout, so those are recorded from the run invocations):**
- Convergence check reveals strong algorithmic hardness near $c_s^{\text{R}}$: increasing `sweeps=1000, restarts=3` to `sweeps=4000, restarts=6` raises `P_sat` from `0.300 (3/10)` to `0.600 (6/10)` at $q=3, c=2.70, N=200$, and from `0.200 (2/10)` to `0.900 (9/10)` at $q=4, c=5.00, N=400$.
- Accordingly, we report **honest algorithmic lower bounds** on $c_s^{\text{R}}$ (NOT exact thresholds):
  - $c_s^{\text{R}}(2\pi/3) \ge 2.70$ ($N=200$: `6/10` SAT at `4000 sw`; $N=400$: `1/10` SAT at `2000 sw`; `0/15` at $c=3.00$)
  - $c_s^{\text{R}}(\pi/2) \ge 5.00$ ($N=400$: `9/10` SAT at `4000 sw`; $N=200$: `1/15` SAT at $c=5.40, 5.80$; `0/15` at $c=6.20$)
  - $c_s^{\text{R}}(\pi/10) \ge 62.0$ ($N=200$: `3/5` SAT at $c=60.0$, `2/5` SAT at $c=62.0$, `0/5` at $c=64.0, 66.0, 68.0, 72.0$) — exact 1-site moves bypass the RFOT kinetic trap that stopped random-IC PT at $c=50$!

### 4.7 Model H Crystal Branch and Non-Integer $q = 3.5$

Using discrete Potts SA followed by continuous FIRE (`modelH_exact.cpp`, `logs/task-259.log`, `logs/task-336.log`, plus earlier `logs/task-164.log` and `logs/task-170.log`):
- On the $q=3$ crystal branch ($N=2000, c=4.40\text{--}5.80$, order parameter $\psi = 0.877 \to 0.676$, `logs/task-259.log`), energies are **$2.68\times$ lower** than random-IC 1-site SA (`1.8299e-3` vs. `4.905e-3` at $c=4.40$, `logs/task-288.log`; at $N=1000$, Potts+FIRE in `logs/task-164.log` gives `1.5130e-3`).
- **Half-Gaussian crystal peak in `G_actv` (`check_modelH_peak.py`):** While `F_chain` is flat ($\theta_F = -0.034\pm 0.028$, Table 4.3), `G_actv` exhibits a finite-density half-Gaussian peak around $h = 0$ from distinct-color crystal pairs:
  - $q=3, c=4.95$ (`n=11662`): linear density on $[0, 0.12]$ (bin $0.01$) is `6.29, 6.84, 6.22, 6.05, 6.01, 5.15, 4.66, 4.53, 3.93, 3.39, 3.22, 3.44`; Half-Normal MLE gives $\sigma = 0.0909$, **`KS*sqrt(n) = 1.12`** (vs. Uniform `9.51`, MF power law `11.06`).
  - $q=4, c=9.50$ (`n=22210`): linear density on $[0, 0.12]$ is `3.42, 3.50, 3.19, 3.16, 3.17, 2.76, 2.41, 2.34, 2.08, 1.82, 1.65, 1.51` (half the $q=3$ amplitude, since only $2/3$ of distinct color pairs sit at angular distance $\pi/2$); Half-Normal MLE gives $\sigma = 0.0867$, **`KS*sqrt(n) = 0.72`** (vs. Uniform `10.10`, MF power law `10.88`).
  - **Pitfall warning:** Naive wide-window power-law fits on Model H `G_actv` yield `+0.3776±0.0103` ($q=3$) and `+0.4100±0.0103` ($q=4$) on $[3\times 10^{-3}, 2\times 10^{-1}]$, spuriously mimicking $\gamma_{\text{MF}} = 0.4127$ (yet failing KS: `gMF = 4.89` and `6.31`). Shrinking below $\sigma$ exposes $\gamma \approx 0$ (`+0.0113±0.0237` and `+0.0024±0.0470`).
- **Non-integer $q = 3.5$ ($\theta = 4\pi/7$):** Consistent with $4.687 \le c_s^{\text{H}}(4\pi/7) \le 8.901$, exact 1-site SA on $N=200$ finds `3/10` exact $E=0$ colorings at $c=4.40$ (`0/10` at $c\ge 4.80$); on $N=1000$, seeding from a 3-coloring at $c=4.40$ gives $E/(N\theta^2) = 9.894\times 10^{-5}$, $10.5\times$ lower than the amorphous PT branch (`1.043\times 10^{-3}$ at $c=4.50$, `logs/task-170.log`), with `G_all(0.3) = 0.848` from the $h/\theta = 1/6$ 3-coloring slack.

---

## 5. Comparison with Dense Mean-Field Models

| Property | Dense spheres ($d\ge 2$) / neg. spherical perceptron (`sep2026`, `2011.10899`) | Diluted ER $S^1$ continuous coloring (Models H & R, this work) |
|---|---|---|
| Hessian structure | $\mathcal{S} - \mathcal{P}$ (or $-\mu I_{T_x S^{N-1}}$); transverse negative curvature | $\mathcal{H} = L(G_{\text{act}}) \succeq 0$; **$\mathcal{P}\equiv 0$**, no transverse subspace |
| Isostaticity / active excess | Isostatic ($\delta z \to 0^+$ at $c_J^+$) | $z_1 = 0$, $G_{\text{act}} \subseteq \text{2-core}$; $\delta z \approx 0.281(c-1.578)^{1.013}$ |
| Small positive gaps (`G_actv`) | $\gamma = 0.412693\ldots$ (`FCC`: $\simeq 0.33$) | **$\gamma \approx 0$** (disagrees, $6\sigma$–$30\sigma$); half-Gaussian peak in Model H |
| Weak independent forces (`F_chain`) | $\theta_e = 0.423108\ldots$ (ext.), $\theta_\ell \simeq 0.17$ (loc.; MK: $0$) | **$\theta_F \approx 0$** (disagrees, $4\sigma$–$26\sigma$); $p_F \propto e^{-0.357 f}$ fits `KS=0.49` |
| Weak-force modes | Extended + localized bucklers | Strictly $O(1)$ localized in $N$ (`PR` $\approx 15$ at $c=2.50$, $\approx 22$ at $c=2.15$) |
| Energy scaling above $c_J$ | $E/N \sim (c - c_J)^2$ | Fixed minimal circuit $\sim \epsilon^2$; GD $N_a/N$ vanishes $\implies E/N \sim (c-c_J)^{2.4\text{--}3.7}$ |
| Role of dilution ($c \to \infty, \theta \to 0$) | Dense MF limit | Same $\gamma \approx 0, \theta_F \approx 0$ up to $c=200$ (fixed $\hat{c}=c\theta/\pi$) |

---

## 6. Reproducibility

All source files, compact stdout logs (`logs/`), and `run_reproduce.sh` reside in `submission/PC-003575/`. Every command runs strictly single-threaded (`OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1`, $<1$ GB RAM).

- **Quick smoke test (~15 s):**
  ```bash
  OUT_DIR=.tmp/PC-003575/smoke_test bash submission/PC-003575/run_reproduce.sh --smoke
  ```
- **Full reproduction (~25 min on 1 CPU core):**
  ```bash
  OUT_DIR=.tmp/PC-003575/full_repro bash submission/PC-003575/run_reproduce.sh full
  ```
- **Standalone Python checks on existing raw dumps (instant):**
  ```bash
  python3 submission/PC-003575/analyze_raw.py .tmp/PC-003575/raw_R_q4_c3.50_*.txt
  python3 submission/PC-003575/check_theory.py .tmp/PC-003575/raw_R_q4_c3.50_F_chain.txt
  python3 submission/PC-003575/check_modelH_peak.py .tmp/PC-003575/raw_H_q3_c4.95_G_actv.txt .tmp/PC-003575/raw_H_q4_c9.50_G_actv.txt
  ```

---

## 7. Limitations and Open Questions

1. **Weakest step:** Thermodynamic ground-state thresholds $c_s^{\text{R}}(\theta)$ are only bounded from below (`exact_1site_sat.cpp` shows `P_sat` rising substantially between `1000` and `4000` sweeps), and the continuum $q=20$ BP extrapolation ($c_d \approx 65.5, c_c \approx 66.5\text{--}67.0$) uses only two discretizations ($d=5, 10$) with $\Sigma$ SE $\approx 0.06$. Consequently, `GS` MLE samples have smaller statistics ($n=104\text{--}388$), though still rejecting $\gamma_{\text{MF}}, \theta_e$ at $3.7\sigma$–$7.4\sigma$ and agreeing with the high-statistics GD ($n=4481, 7048$) and planted AQS ($n=662, 1021$) runs.
2. **Remaining open problems:** (a) A rigorous proof of $\gamma = 0, \theta_F = 0$ on $G(N, c/N)$ under the quadratic penalty; (b) a *sufficient* structural criterion identifying which nonconvex cCSPs share the exact dense MF exponents ($\gamma \approx 0.41269, \theta_e \approx 0.42311$) — testing diluted $d \ge 2$ vector coloring ($S^{d-1}$), where transverse prestress re-enters, is the natural next step; (c) converged thermodynamic $c_s^{\text{R}}(\theta)$, non-integer $c_s^{\text{H}}(\theta)$ (especially checking exact $E=0$ at $q=3.5, c \in [4.4, 4.7]$ on larger $N$), and finer $d \ge 20$ 1RSB BP populations.
