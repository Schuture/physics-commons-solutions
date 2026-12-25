# All-Order Renormalization Constraints for a 2D Malthusian Flock with Directional Angular Diffusion (PC-008150)

## Summary of Results

Consider the two-dimensional spin-wave hydrodynamics of a reflection-symmetric dry polar Malthusian flock (heading angle $\theta(t,\mathbf{x}) \in \mathbb{R}$, fast density relaxed) with distinct microscopic orientational diffusivities $D_\parallel, D_\perp > 0$ along $\hat{\mathbf{n}}(\theta)=(\cos\theta,\sin\theta)$ and $\hat{\mathbf{n}}_\perp(\theta)=(-\sin\theta,\cos\theta)$, self-advection $\lambda$, the general anisotropic first-derivative-squared coupling $g_1$ (equivalently $g_a$), and additive Gaussian white noise of variance $2\Delta$. In the Martin–Siggia–Rose–De Dominicis–Janssen (MSRDJ) formulation with response field $\phi$, IR mass regulator $Q_k(0)=m>0$, and an $SO(2)$-invariant, causality-preserving regularization (Itô prescription $\Theta(0)=0$), we answer all three parts of PC-008150 within the perturbative $z=2$ loop expansion (small $\Delta/(\gamma\kappa)$ at fixed dimensionless ratios $D_x/D_y$ and $g_a/\kappa$):

1. **Exact Ward–Takahashi identities (all loop orders, arbitrary $O(2)$-symmetric action with both $T_1$ and $T_2$).** Simultaneous spatial rotation and constant shift $\theta(t,\mathbf{x})\to \theta(t,R(-\psi)\mathbf{x})+\psi$, $\phi(t,\mathbf{x})\to \phi(t,R(-\psi)\mathbf{x})$ enforces the exact all-order soft-limit hierarchy on 1PI vertices $\Gamma^{(m,n)}(p_1,\dots,p_m; q_1,\dots,q_n)$:
   $$\Gamma^{(m,n+1)}(p_1,\dots,p_m; q_1,\dots,q_n,0) = \mathcal{R}_{\mathrm{tot}}\,\Gamma^{(m,n)}(p_1,\dots,p_m; q_1,\dots,q_n) + Q_k(0)\,\delta_{m,1}\delta_{n,0},$$
   where $\mathcal{R}_{\mathrm{tot}} = \sum_{a=1}^m (p_{a,y}\partial_{p_{a,x}} - p_{a,x}\partial_{p_{a,y}}) + \sum_{b=1}^n (q_{b,y}\partial_{q_{b,x}} - q_{b,x}\partial_{q_{b,y}})$, supplemented by finite background-angle covariance, $\mathbb{Z}_2$ reflection symmetry, Itô causality $\Gamma^{(0,n)}\equiv 0$, reality, and Bose symmetry. On the **total-divergence submanifold** $g_{\mathrm{nd}} \equiv g_a + 2\kappa_a = D_x - D_y + g_a = 0$, an additional shift symmetry $\phi \to \phi + c(t)$ yields exact all-order non-renormalization of $\Delta$ and $\gamma$:
   $$\Gamma^{(m+1,n)}((\omega,\mathbf{0}),p_1,\dots,p_m;q_1,\dots,q_n) = -2\Delta\,\delta_{m,1}\delta_{n,0} + (-i\gamma\omega + Q_k(0))\,\delta_{m,0}\delta_{n,1}.$$
   The reduced isotropic recursion of Grosvenor & Patil (`arXiv:2606.20552v3`, Eqs. `\eqref{eq:recursion}` and `\eqref{eq:vr}`, corresponding to Eq. (21)/(43) in earlier versions) breaks at 1-loop UV-log order whenever $\kappa_a\neq 0$ or $g_a\neq 0$, and even at finite $O(\lambda^2)$ order in the strictly isotropic bare model ($\kappa_a=g_a=0,\lambda\neq 0$).

2. **All-order perturbative closure (exact scope stated below).** Unlike the isotropic model (`arXiv:2606.20552`), non-daisy diagrams ($I_{\phi\theta}\ge 1$) are logarithmically UV-divergent at *every* loop order $L\ge 1$. Nevertheless, topological power counting $D_{\mathrm{div}} = 4 - 2E_\phi - d_{\mathrm{ext}} - V_\lambda$, locality of UV counterterms ($m>0$), $\mathbb{Z}_2$ and Itô causality, the master Ward hierarchy, and a polynomial injectivity lemma (whose only kernel at $d_{\mathrm{ext}}=2$ is the 1D $T_2$ operator at $(m,n)=(1,2)$) show that the UV divergences of the leading hydrodynamic sector ($E_\phi=1, d_{\mathrm{ext}}\le 2$ and $E_\phi=2, d_{\mathrm{ext}}=0$) close on **exactly 6 running parameters** $(\gamma, \Delta, \kappa, \kappa_a, g_a, \lambda)$ — i.e., **5 independent physical couplings** after fixing $\gamma_R=1$, or **4** on the protected submanifold $g_{\mathrm{nd}}=0$ where $\beta_\Delta^{\mathrm{(diag)}}=\beta_\gamma^{\mathrm{(diag)}}=0$ to all loop orders. *Caveat:* the all-order Zimmermann forest-formula induction handling $d_{\mathrm{ext}}=0,1$ subdivergences across infinitely many $\theta$-vertices is argued structurally rather than proved diagram-by-diagram, and the $z=2$ loop expansion breaks down in the IR whenever $\lambda$ is relevant ($u_\infty < 1$).

3. **Surviving vs. broken diffusion and noise relations.**
   - *Broken already at 1 loop (general $(D_x,D_y,g_a)$):* $\beta_\Delta$, $\beta_\gamma$, $\beta_{\Delta_{\mathrm{phys}}}/\Delta_{\mathrm{phys}} = \beta_\Delta/\Delta - 2\beta_\gamma/\gamma = \Delta g_a g_{\mathrm{nd}}/(4\pi\gamma D_x^{3/2}D_y^{3/2})$, and $\beta_{\kappa_a}$ are all nonzero generically; $g_a=0$ is not symmetry-protected (even at $\lambda=0$, $T_1$ generates a finite $g_a$ at 1 loop). In particular, the sharp-cutoff fixed point reported by Jentsch & Erzberger (`arXiv:2608.05851`, Supp. Sec. 8) has $g_{\mathrm{nd}}^*\approx -0.08258\neq 0$, where $\partial_\ell D$ and $\partial_\ell\gamma$ do not vanish at 1 loop despite being set to zero there.
   - *Surviving to all loop orders on $g_{\mathrm{nd}}=0$:* $\beta_\Delta = \beta_\gamma = 0$ identically; furthermore, at $O(\kappa_a^2)$ on $g_{\mathrm{nd}}=0$, we prove an exact real-space total-derivative identity implying $\beta_\kappa|_{O(\kappa_a^2)}=0$ to all orders in $u=\Delta/(4\pi\gamma\kappa)$.
   - *Surviving at 1 loop for all $(D_x,D_y,g_a)$, broken at higher loops off $g_{\mathrm{nd}}=0$:* At 1 loop and $\lambda=0$, the ratio $\Delta/(4\pi\gamma\kappa) = \Delta/(2\pi\gamma(D_x+D_y))$ is **exactly conserved** for all $(D_x,D_y,g_a)$, and the 1-loop RG flow drives every trajectory $(u_0>0, d_0, w_0)$ globally to the isotropic QLRO line $(u_\infty, 0, 0)$ with $u_\infty = \Delta_0/(2\pi\gamma_0(D_{x,0}+D_{y,0})) \le u_0$, shifting the 1-loop relevance threshold of $\lambda$ to $u_\infty = 1$. Beyond 1 loop off $g_{\mathrm{nd}}=0$, taking $\kappa_a=0, g_a\neq 0, \lambda=0$ ($w=g_a/\kappa$), we find at $O(g_a^2)$:
     - 1-loop (universal): $N_1 = K_1 = 1$, $G_1 = 0$, $D_1 = 0$ (and $N_1(d)-K_1(d)=0$ for all $d$).
     - 2-loop (proper-time schemes): $\gamma$ still has $G_2 = 0$, while $\Delta/(\gamma\kappa)$ acquires a nonzero running: $c_2^{(t)} = 16(\tfrac{1}{3}-\ln\tfrac{4}{3}) \approx +0.730420$ ($t$-fixed) and $c_2^{(r)} = 16(\tfrac{1}{12}-\ln\tfrac{4}{3}) \approx -3.269580$ ($r$-fixed); the scheme-independent 2-loop connected noise integral $W_3 = -16\ln\tfrac{4}{3} \approx -4.602913$ is confirmed directly in momentum space via Poisson's integral.
     - 3-loop (proper-time schemes): $\gamma$ runs with $G_3^{(t)} = 32\ln\tfrac{256}{243} \approx +1.667712$ ($t$-fixed) and $G_3^{(r)} = 96\ln\tfrac{8}{9} \approx -11.307171$ ($r$-fixed).
     Because $\beta_w = -4uw \neq 0$, these individual coefficients shift under finite scheme redefinitions $u'=u(1+a_1 u w^2)$ ($c_2\mapsto c_2-8a_1$) and $\gamma'=\gamma(1+b_1 u^2 w^2)$ ($G_3\mapsto G_3-8b_1$); they demonstrate explicitly that no Ward identity protects $\Delta/(\gamma\kappa)$ beyond 1 loop or $\gamma$ beyond 2 loops off $g_{\mathrm{nd}}=0$.

All symbolic derivations and numerical cross-checks are reproduced in one command on 1 CPU core by [verify_ward_and_rg.py](file://verify_ward_and_rg.py), with outputs recorded in [results_data.json](file://results_data.json).

---

## 1. Model, Operator Basis, Literature Dictionary, and Itô Subtlety

### 1.1 Action and Exact Operator Classification

Let $\theta(t,\mathbf{x}) \in \mathbb{R}$ be the unwrapped smooth heading angle (spin-wave regime; topological defects and amplitude fluctuations excluded), $\hat{\mathbf{n}}(\theta)=(\cos\theta,\sin\theta)^T$, $\hat{\mathbf{n}}_\perp(\theta)=(-\sin\theta,\cos\theta)^T$, $\partial_\parallel = \hat{\mathbf{n}}\cdot\nabla$, and $\partial_\perp = \hat{\mathbf{n}}_\perp\cdot\nabla$. The symmetries are:
- Spacetime translations;
- Combined global rotation and heading shift $SO(2)_\psi$:
  $$\theta(t,\mathbf{x}) \mapsto \theta(t, R(-\psi)\mathbf{x}) + \psi, \qquad \phi(t,\mathbf{x}) \mapsto \phi(t, R(-\psi)\mathbf{x}),$$
  with infinitesimal generator $\mathcal{R} = y\partial_x - x\partial_y$ acting as $\delta_\psi\theta = \psi(1 + \mathcal{R}\theta)$ and $\delta_\psi\phi = \psi\,\mathcal{R}\phi$ (where $R(\psi)=\begin{pmatrix}\cos\psi & -\sin\psi\\ \sin\psi & \cos\psi\end{pmatrix}$ so $R(-\psi)(x,y)=(x+\psi y, y-\psi x)+O(\psi^2)$);
- Reflection (chirality) $\mathbb{Z}_2$: $(x,y)\mapsto (x,-y)$, $\theta\mapsto -\theta$, $\phi\mapsto -\phi$.

Up to two spatial derivatives (and one time derivative), the most general local equation of motion covariant under $SO(2)\rtimes\mathbb{Z}_2$ with additive white noise $\langle f(t,\mathbf{x})f(t',\mathbf{x}')\rangle = 2\Delta\delta(t-t')\delta^2(\mathbf{x}-\mathbf{x}')$ has the MSRDJ action (with causality-preserving IR regulator $\Delta S_k = \int \phi\,Q_k(-\nabla^2)\theta$, $m \equiv Q_k(0) > 0$, and bare $\gamma=1$):
$$S[\phi,\theta] = \int dt\,d^2x\,\Bigl\{ -\Delta\phi^2 + \phi\bigl[\gamma\partial_t\theta + Q_k(-\nabla^2)\theta + \lambda\mathcal{O}_\lambda(\theta) - \kappa\mathcal{O}_{\mathrm{iso}}(\theta) - \kappa_a\mathcal{O}_{T_1}(\theta) - g_a\mathcal{O}_{T_2}(\theta)\bigr]\Bigr\}, \tag{1}$$
where
$$\begin{aligned}
\mathcal{O}_\lambda &= \cos\theta\,\partial_x\theta + \sin\theta\,\partial_y\theta = \partial_\parallel\theta,\\
\mathcal{O}_{\mathrm{iso}} &= \nabla^2\theta,\\
\mathcal{O}_{T_1} &= T_1^{ij}(\theta)\partial_i\partial_j\theta = \cos(2\theta)(\partial_x^2-\partial_y^2)\theta + 2\sin(2\theta)\partial_x\partial_y\theta,\\
\mathcal{O}_{T_2} &= T_2^{ij}(\theta)(\partial_i\theta)(\partial_j\theta) = \sin(2\theta)\bigl[(\partial_x\theta)^2-(\partial_y\theta)^2\bigr] - 2\cos(2\theta)(\partial_x\theta)(\partial_y\theta).
\end{aligned} \tag{2}$$
Note that $\phi$ is real in the convention where $e^{-S}$ weights the path integral (i.e., $\phi = i\tilde\theta$ relative to the standard oscillatory response field $\tilde\theta$), so the bare noise term is $-\Delta\phi^2$ and the quadratic response operator is $A(\omega,\mathbf{k}) = -i\gamma\omega + i\lambda k_x + \Omega(\mathbf{k})$ with $\Omega(\mathbf{k}) = D_x k_x^2 + D_y k_y^2 + Q_k(k^2)$, where
$$D_x \equiv \kappa + \kappa_a, \qquad D_y \equiv \kappa - \kappa_a \qquad (\text{so }\kappa = \tfrac{D_x+D_y}{2},\;\kappa_a = \tfrac{D_x-D_y}{2}). \tag{3}$$
Fourier transforms follow $\Phi(t,\mathbf{x}) = \int_{\omega,\mathbf{k}} \Phi_{\omega,\mathbf{k}} e^{i(\mathbf{k}\cdot\mathbf{x}-\omega t)}$, and 1PI vertices $\Gamma^{(m,n)}(p_1,\dots,p_m; q_1,\dots,q_n)$ carry **all-incoming** momenta $p_a = (\omega_a,\mathbf{p}_a)$ for $\phi$ and $q_b=(\nu_b,\mathbf{q}_b)$ for $\theta$ ($\sum_a p_a + \sum_b q_b = 0$).

In terms of directional derivatives (verified symbolically in Section 1 of `verify_ward_and_rg.py`):
$$\partial_\parallel^2\theta = \tfrac{1}{2}\mathcal{O}_{\mathrm{iso}} + \tfrac{1}{2}\mathcal{O}_{T_1} - \tfrac{1}{2}\mathcal{O}_{T_2},\qquad \partial_\perp^2\theta = \tfrac{1}{2}\mathcal{O}_{\mathrm{iso}} - \tfrac{1}{2}\mathcal{O}_{T_1} + \tfrac{1}{2}\mathcal{O}_{T_2},\qquad (\partial_\parallel\theta)(\partial_\perp\theta) = -\tfrac{1}{2}\mathcal{O}_{T_2},$$
with commutator $[\partial_\parallel,\partial_\perp]f = -(\partial_\parallel\theta)\partial_\parallel f - (\partial_\perp\theta)\partial_\perp f$. Thus $D_\parallel\partial_\parallel^2\theta + D_\perp\partial_\perp^2\theta + g_1(\partial_\parallel\theta)(\partial_\perp\theta)$ maps to Eq. (1) via
$$\kappa = \frac{D_\parallel+D_\perp}{2}, \qquad \kappa_a = \frac{D_\parallel-D_\perp}{2}, \qquad g_a = \frac{D_\perp - D_\parallel - g_1}{2}, \qquad D_x = D_\parallel, \quad D_y = D_\perp. \tag{4}$$

### 1.2 Total-Divergence Decomposition and Non-Divergence Coupling $g_{\mathrm{nd}}$

A crucial identity links $\mathcal{O}_{T_1}$ and $\mathcal{O}_{T_2}$:
$$\partial_i\bigl(T_1^{ij}(\theta)\partial_j\theta\bigr) = \mathcal{O}_{T_1}(\theta) - 2\mathcal{O}_{T_2}(\theta). \tag{5}$$
Equivalently, $\nabla\cdot\bigl[D_\parallel(\partial_\parallel\theta)\hat{\mathbf{n}} + D_\perp(\partial_\perp\theta)\hat{\mathbf{n}}_\perp\bigr] = \kappa\mathcal{O}_{\mathrm{iso}} + \kappa_a\mathcal{O}_{T_1} - 2\kappa_a\mathcal{O}_{T_2}$. Defining the **non-divergence coupling**
$$g_{\mathrm{nd}} \equiv g_a + 2\kappa_a = D_x - D_y + g_a = -\frac{g_1 + D_\perp - D_\parallel}{2}, \tag{6}$$
the deterministic two-gradient force is a pure spatial divergence $\partial_i J^i(\theta,\partial\theta)$ **if and only if** $g_{\mathrm{nd}} = 0$ (i.e., $g_a = -2\kappa_a = D_y - D_x$, or $g_1 = D_\parallel - D_\perp$). Notice that $\mathcal{O}_\lambda(\theta) = \nabla\cdot(\sin\theta, -\cos\theta)$ is *always* a total divergence. Hence, when $g_{\mathrm{nd}} = 0$, the entire equation of motion takes the conservative form $\gamma\partial_t\theta = -\nabla\cdot\mathbf{J}(\theta,\partial\theta) + f$. (Equivalently, $\mathcal{O}_{T_1}$ and $\mathcal{O}_{T_2}$ are independent; setting $g_a = 0$ is *not* the total-divergence condition when $D_x \neq D_y$.)

### 1.3 Dictionary to Opened Literature

All citations below are verified directly against the extracted arXiv e-print sources:

| Reference | Notation mapping to Eq. (1) | Key notes / discrepancies found |
|---|---|---|
| Grosvenor & Patil, `arXiv:2606.20552v3` (Oct 2026) | $\kappa_a = g_a = 0$, $\psi\leftrightarrow\theta$, $V_{n+1}(k)\leftrightarrow \Gamma^{(1,n)}(-k; q_1,\dots,q_n)$ | Eqs. `\eqref{eq:recursion}` & `\eqref{eq:vr}` correspond to Eq. (21)/(43) in earlier versions cited in the problem statement. Sec. III (lines 521, 527, 535) writes $\Delta/(2\pi\kappa)$ in $\gamma_\lambda,[\lambda]$, a factor-of-2 typo relative to its own Appendix `\eqref{eq:anomalousdims}`/`\eqref{eq:lambdadim}` ($\Delta/(4\pi\kappa)$) and $z_c = 1/(1-\Delta/(8\pi\kappa))$ (`\eqref{eq:zc}`). Sec. IV erroneously argues $\langle\mathcal{F}\partial_\mu J^\mu\rangle=0$ because both factors contain one $\phi$ (see §2.2). |
| Sezik & Pruessner, `arXiv:2608.05805` (Aug 2026) | Main Eq. (1) / Supp Sec. I Eq. (24): $D=\kappa$, $\tilde D=\kappa_a$, $\tilde g=g_a$, $\Gamma=\Delta$, $\tilde\lambda = D\lambda_{\mathrm{SP}} = -\lambda$ | SuppMatt lines 2280–2340 (`eq:sum_of_both_moths` / `sum_of_both_moths_again`) symmetrizes $x^2 \to \mathbf{r}^2/2$ inside the expanded moth diagram, producing an *isotropic* $O(\lambda^2)$ $k^2$ correction (masking the true $O(\lambda^2)$ $D_x \neq D_y$ splitting of §4.3); the authors' remark on rotational non-covariance after `eq:invprop_second_order` (line 2353) refers specifically to the $k_x$ drift term (not $k^2$). |
| Jentsch & Erzberger, `arXiv:2608.05851` (Aug 2026) | Main Eq. (1)/(5), Supp Eq. (8): $\mu_1=\kappa$, $\mu_2=-\kappa_a$, $\mu_x=D_x$, $\mu_y=D_y$, $\mu_3=-g_a$, $D=\Delta$; so $g_{\mathrm{nd}}=\mu_x-\mu_y-\mu_3$ | Supp Eq. (5) (`\eqref{eq:eom_theta}`) has extra $1/2$ factors on $\mu_2,\mu_3$ relative to Main Eq. (1), Supp Eq. (8) (`\eqref{eq:action}`), and Supp. Sec. 8. Supp. Sec. 7 (smooth regulator) and Supp. Sec. 8 (sharp regulator) both set $\partial_\ell D = \partial_\ell\gamma = 0$ even off $g_{\mathrm{nd}}=0$ (see §4.4). Supp. Sec. 8 line 650 has a typo $\bar\mu_y$ in place of $\bar\mu_3$ in the first term of $\partial_\ell\bar\mu_3$. |
| Chaté & Solon, `arXiv:2611.07771` (Nov 2026) | $D_\parallel=D_x$, $D_\perp=D_y$, $g_{\mathrm{nd}}=0$, $\lambda_y=\lambda/2$, $\lambda_x=-\lambda/6$, $K=D_\perp-D_\parallel=-2\kappa_a$, $M=K/3$ | Small-angle truncation on the total-divergence submanifold; Eq. `\eqref{eq:renorm}` gives $D_{y,R}=D_y+\rho\lambda_y^2$, $D_{x,R}=D_x+3M\langle\varphi^2\rangle_0$, $K_R=K(1+\mu)-3\rho\lambda_y\lambda_x$ with $\rho=3\Delta/(8\pi m\sqrt{D_x D_y})$ (matched in §4.3). |

### 1.4 Itô vs. Stratonovich Functional Jacobian

For the bare isotropic self-advection vertex $\mathcal{O}_\lambda$, the one-vertex response loop vanishes identically because the integrand is odd in loop momentum $\mathbf{l}$. By contrast, the anisotropic vertices $\mathcal{O}_{T_1}$ and $\mathcal{O}_{T_2}$ are **even** in $\mathbf{l}$:
$$\Gamma_0^{(1,2)}(p; \mathbf{l}, -\mathbf{l}) = 4 g_{\mathrm{nd}}\,l_x l_y, \qquad \Gamma_0^{(1,2)}(p; \mathbf{q}, \mathbf{l}) \supset 2\kappa_a(l_x l_y + q_x q_y) - 2 g_a(l_x q_y + l_y q_x). \tag{7}$$
Consequently, the instantaneous closed response loop $\int_{\omega,\mathbf{l}} G_0(\omega,\mathbf{l})\,\Gamma_0^{(1,n+1)}(-\mathbf{l};\mathbf{l},\dots)$ does *not* cancel by parity. Consistency with the Langevin equation requires the **Itô prescription** ($\Theta(0)=0$, eliminating instantaneous $G_0$ tadpoles so $\Gamma^{(0,n)}\equiv 0$) — or equivalently the Stratonovich prescription accompanied by the exact functional Jacobian $-\frac{1}{2}\mathrm{Tr}(\delta\mathcal{E}/\delta\theta)$, which cancels the $\Theta(0)=\tfrac{1}{2}$ loop contribution identically and preserves the $SO(2)$ Ward identities.

---

## 2. Exact All-Order Ward–Takahashi Identities

### 2.1 Master Functional Identity and Momentum-Space Hierarchy

Let $Z[J,\hat J] = \int\mathcal{D}\phi\,\mathcal{D}\theta\,\exp\bigl(-S[\phi,\theta] + \int(J\theta + \hat J\phi)\bigr)$, where $S = S_{\mathrm{sym}} + \Delta S_k$ and $S_{\mathrm{sym}}$ is invariant under $SO(2)_\psi$ while the isotropic, causality-preserving regulator $\Delta S_k = \int \phi\,Q_k(-\nabla^2)\theta$ transforms linearly:
$$\delta_\psi(\Delta S_k) = \psi\int_{t,\mathbf{x}}\bigl[\phi\,Q_k(-\nabla^2)(1+\mathcal{R}\theta) + (\mathcal{R}\phi)\,Q_k(-\nabla^2)\theta\bigr] = \psi\,Q_k(0)\int_{t,\mathbf{x}}\phi,$$
because $\mathcal{R}$ commutes with $-\nabla^2$ and integrates by parts to zero on the bilinear term. The path-integral measure has unit Jacobian under rigid rotation plus constant shift. Setting $\delta_\psi W[J,\hat J] = 0$ and Legendre-transforming to the effective action $\Gamma[\phi,\theta] = -W + \int(J\theta + \hat J\phi)$ (so $J = \delta\Gamma/\delta\theta$ and $\hat J = \delta\Gamma/\delta\phi$) yields the **exact all-order master Ward–Takahashi identity**:
$$\int_{t,\mathbf{x}}\left[\frac{\delta\Gamma}{\delta\theta(t,\mathbf{x})}\bigl(1 + \mathcal{R}\theta(t,\mathbf{x})\bigr) + \frac{\delta\Gamma}{\delta\phi(t,\mathbf{x})}\,\mathcal{R}\phi(t,\mathbf{x})\right] = Q_k(0)\int_{t,\mathbf{x}}\phi(t,\mathbf{x}). \tag{8}$$
Differentiating Eq. (8) $m$ times with respect to $\phi$ and $n$ times with respect to $\theta$, setting $\phi=\theta=0$, and transforming to momentum space gives the **exact all-$(m,n)$ soft-limit Ward identity** (valid for *every* $SO(2)$-invariant regularization preserving causality, including $T_1, T_2$, and all higher-derivative $SO(2)$-invariant operators):
$$\boxed{\Gamma^{(m,n+1)}(p_1,\dots,p_m;\,q_1,\dots,q_n,0) = \mathcal{R}_{\mathrm{tot}}\,\Gamma^{(m,n)}(p_1,\dots,p_m;\,q_1,\dots,q_n) + Q_k(0)\,\delta_{m,1}\delta_{n,0},} \tag{9}$$
where
$$\mathcal{R}_{\mathrm{tot}} \equiv \sum_{a=1}^{m}\left(p_{a,y}\frac{\partial}{\partial p_{a,x}} - p_{a,x}\frac{\partial}{\partial p_{a,y}}\right) + \sum_{b=1}^{n}\left(q_{b,y}\frac{\partial}{\partial q_{b,x}} - q_{b,x}\frac{\partial}{\partial q_{b,y}}\right). \tag{10}$$
Note carefully the sign and Kronecker delta:
- At $(m,n)=(1,0)$: $\Gamma^{(1,1)}(0;0) = Q_k(0) = m$ (exact mass non-renormalization!).
- At $(m,n)=(1,1)$: $\Gamma^{(1,2)}(-q_1; q_1, 0) = (q_{1y}\partial_{q_{1x}} - q_{1x}\partial_{q_{1y}})\Gamma^{(1,1)}(-q_1; q_1)$ (with **no** $+m$ term, since $\mathcal{R}_{q_1}m = 0$). Here $\Gamma^{(1,1)}(-q_1;q_1)$ is expressed as a function of the independent variable $q_1$ (equivalently, $\mathcal{R}_{\mathrm{tot}}$ acts on the reduced vertex after using translation invariance $p_1 = -\sum q_b - \sum_{a\ge 2} p_a$; because $\mathcal{R}_{\mathrm{tot}}$ is a derivation commuting with $p_1 + \dots + q_n = 0$, acting on all arguments and acting on any $m+n-1$ independent arguments coincide).
- At $(m,n)=(2,0)$: $\Gamma^{(2,1)}(p_1, p_2; 0) = (\mathcal{R}_{p_1} + \mathcal{R}_{p_2})\Gamma^{(2,0)}(p_1, p_2)$. Notice this constrains the **3-point noise vertex** from the anisotropic momentum dependence of the 2-point noise vertex $\Gamma^{(2,0)}$!
- At $(m,n)=(1,2)$: $\Gamma^{(1,3)}(p_1; q_1, q_2, 0) = (\mathcal{R}_{q_1} + \mathcal{R}_{q_2})\Gamma^{(1,2)}(p_1; q_1, q_2)$.

In addition, exact global $SO(2)_\psi$ invariance gives the **finite background-angle covariance** identity:
$$\Gamma^{(m,n)}_{\theta_0}(\{p_a\};\{q_b\}) = \Gamma^{(m,n)}_0(\{R(-\theta_0)p_a\};\{R(-\theta_0)q_b\}) + Q_k(0)\theta_0\,\delta_{m,1}\delta_{n,0}, \tag{11}$$
where $\Gamma^{(m,n)}_{\theta_0}$ denotes derivatives evaluated at constant background $\theta=\theta_0,\phi=0$, supplemented by:
- $\mathbb{Z}_2$ reflection: $\Gamma^{(m,n)}(Pp_1,\dots,Pp_m; Pq_1,\dots,Pq_n) = (-1)^{m+n}\Gamma^{(m,n)}(p_1,\dots,p_m; q_1,\dots,q_n)$, where $P(\omega,k_x,k_y)=(\omega,k_x,-k_y)$;
- Itô causality: $\Gamma^{(0,n)} \equiv 0$ for all $n\ge 0$;
- Reality: $[\Gamma^{(m,n)}(\{p_a\};\{q_b\})]^* = \Gamma^{(m,n)}(\{-p_a\};\{-q_b\})$;
- Bose symmetry under permutations of $\{p_a\}$ and $\{q_b\}$.

For connected correlators $G^{(m,n)}_c = \langle \phi(p_1)\cdots\phi(p_m)\theta(q_1)\cdots\theta(q_n)\rangle_c$ (with momentum-conserving delta stripped), $\delta_\psi W = 0$ gives the dual hierarchy $\mathcal{R}_{\mathrm{tot}} G^{(m,n)}_c = Q_k(0)\,G^{(m,n+1)}_c(\{p_a\};\{q_b\},0)$ (for $(m,n)\neq (0,1)$, while at $(0,1)$ the shift term adds $\delta(q_1)$), which is equivalent to Eq. (9) upon inverting the propagator matrix.

### 2.2 Comparison with `arXiv:2606.20552` and Noether-Current Remark

When $\kappa_a = g_a = 0$ and one restricts to the *one-derivative* linear-in-$q$ part of $\Gamma^{(1,n)}(k; q_1,\dots,q_n)$ (which depends only on $k = -\sum q_b$), $\mathcal{R}_{\mathrm{tot}}$ reduces to $k_y\partial_{k_x}-k_x\partial_{k_y}$ and Eq. (9) recovers the recursion of Grosvenor & Patil (`arXiv:2606.20552v3`, Eqs. `\eqref{eq:recursion}` and `\eqref{eq:vr}`):
$$V_{n+2}(k) = \left(k_y\frac{\partial}{\partial k_x} - k_x\frac{\partial}{\partial k_y}\right)V_{n+1}(k),$$
verified symbolically for $n=1,\dots,4$ in `verify_ward_and_rg.py` (Section 2). **However**, that reduced relation fails as soon as $\Gamma^{(1,n)}$ depends on the individual momenta $q_b$ rather than solely on $k$ — which happens immediately:
1. at 1-loop UV-log order whenever $\kappa_a\neq 0$ or $g_a\neq 0$ (where Eq. (9) with the full $\mathcal{R}_{\mathrm{tot}}$ holds exactly, while the single-momentum recursion fails); and
2. at finite 1-loop $O(\lambda^2)$ order even in the strictly isotropic bare model $\kappa_a=g_a=0,\lambda\neq 0$ (see §4.3).

*Remark on `arXiv:2606.20552v3` Sec. IV:* Their derivation writes $\langle\delta_\theta\mathcal{F}\rangle = \theta\int\langle\mathcal{F}\,\partial_\mu J^\mu\rangle$ and claims the right-hand side vanishes because both $\mathcal{F}$ and $\partial_\mu J^\mu$ contain one $\phi$ field. That rationale is incorrect: in an interacting MSRDJ theory, correlators with two $\phi$ fields and two or more $\theta$ fields do **not** vanish (e.g., $\langle \phi(t_1)\theta(t_2)\phi(t_3)\theta(t_4)\rangle_c \neq 0$ for $t_2>t_1, t_4>t_3$), and $\int\langle\mathcal{F}\,\partial_\mu J^\mu\rangle$ produces the contact term $\langle\delta_\theta\mathcal{F}\rangle$. The valid proof is that $\int\partial_\mu J^\mu = \delta_\psi S_{\mathrm{sym}} = 0$ directly (modulo $Q_k(0)\int\phi$), giving Eq. (8) via the Legendre transform.

### 2.3 Extra All-Order Ward Identity on the Total-Divergence Submanifold ($g_{\mathrm{nd}} = 0$)

When $g_{\mathrm{nd}} = 0$, the interaction action $S_{\mathrm{int}}$ depends on $\phi$ solely through $\nabla\phi$ (after integrating the total-divergence EOM by parts). Therefore $S_{\mathrm{sym}}$ has an extra **time-dependent shift symmetry** $\phi(t,\mathbf{x}) \mapsto \phi(t,\mathbf{x}) + c(t)$, $\theta\mapsto\theta$, under which $\delta S = \int c(t)\bigl[-2\Delta\phi + \gamma\partial_t\theta + Q_k(-\nabla^2)\theta\bigr]$ (up to the constant $c(t)^2$ term that drops out of $\delta\Gamma$). Legendre-transforming gives the exact all-order identity
$$\frac{\delta\Gamma}{\delta\phi(t,\mathbf{x})}\Big|_{\mathbf{k}=\mathbf{0}} = \bigl(-2\Delta\phi + \gamma\partial_t\theta + Q_k(0)\theta\bigr)\Big|_{\mathbf{k}=\mathbf{0}},$$
or in momentum space (for all $(m,n)\ge (0,0)$):
$$\boxed{\Gamma^{(m+1,n)}\bigl((\omega,\mathbf{0}),p_1,\dots,p_m;\,q_1,\dots,q_n\bigr) = -2\Delta\,\delta_{m,1}\delta_{n,0} + \bigl(-i\gamma\omega + Q_k(0)\bigr)\,\delta_{m,0}\delta_{n,1}.} \tag{12}$$
Consequently, on $g_{\mathrm{nd}}=0$ (and for any $SO(2)$-invariant regulator preserving the total-divergence form), **$\beta_\Delta^{\mathrm{(diag)}} = \beta_\gamma^{\mathrm{(diag)}} = 0$ identically to all loop orders** (and all zero-momentum response vertices $\Gamma^{(m+1,n)}((\omega,\mathbf{0}),\dots)$ receive zero loop corrections). Note that Eq. (12) is *not* preserved by small-angle truncations or regulators that break the total-divergence form; it holds for the full nonlinear theory with $g_{\mathrm{nd}}=0$, including the isotropic model and the $O(\lambda^2)$-induced anisotropy of §4.3.

---

## 3. All-Order Perturbative Closure of the Leading Hydrodynamic Sector

### 3.1 Exact Scope and Regularization Assumptions

We state the exact domain of the closure theorem:
- Dimension $d=2$ (with $SO(2)$-invariant UV regularization such as dimensional regularization in $d=2-\epsilon$ keeping the 2D tensor structures $T_1, T_2$ in the $(x,y)$ plane, or an $SO(2)$-invariant momentum cutoff $|\mathbf{l}|\le\Lambda$ for log-divergent parts);
- IR mass regulator $m = Q_k(0) > 0$ so all UV counterterms are local polynomials in external frequencies and momenta;
- Itô prescription $\Theta(0)=0$ (or Stratonovich + Jacobian);
- Expansion around the $z=2$ Gaussian propagator in powers of the dimensionless noise amplitude $u \equiv \Delta/(4\pi\gamma\sqrt{D_x D_y})$ at fixed $O(1)$ ratios $D_x/D_y$ and $g_a/\kappa$ (and fixed $\lambda/\mu$ when treating $\lambda$ perturbatively);
- Smooth spin-wave field $\theta\in\mathbb{R}$ (no vortices/asters, no density field).

*Warning on cutoff shape:* Because $T_1, T_2$ vertices are even in $\mathbf{l}$, a non-$SO(2)$-invariant UV cutoff (such as an elliptic cutoff $D_x l_x^2 + D_y l_y^2 \le \Lambda^2$ or a directional cutoff $|q_y|\ge k$) fails to integrate the pointwise total rotation derivative in §4.1 to zero, generating spurious $O(\Lambda^2)$ mass terms $\delta m \neq 0$ that break Eq. (9).

### 3.2 Topological Power Counting and Non-Daisy Divergences

Assign $z=2$ engineering dimensions: $[x]=-1$, $[t]=-2$, $[\theta]=0$, $[\phi]=2$, $[\gamma]=[\Delta]=[\kappa]=[\kappa_a]=[g_a]=0$, $[\lambda]=1$, $[m]=2$. Every vertex in Eq. (1) has **exactly one** $\phi$ leg, $n\ge 1$ $\theta$ legs, and either:
- $V_\lambda$ advection vertices (1 derivative, coupling $\lambda$ with $[\lambda]=1$), or
- $V_2$ two-gradient vertices (2 derivatives, couplings $\kappa,\kappa_a,g_a$ with dim $0$).

For a connected 1PI diagram with $V = V_\lambda + V_2$ vertices, $E_\phi$ external $\phi$ legs, $E_\theta$ external $\theta$ legs, $I_{\phi\theta}$ internal response propagators $G_0\sim k^{-2}$, and $I_{\theta\theta}$ internal correlators $C_0\sim k^{-2}$ (no $I_{\phi\phi}$ since $G_0^{\phi\phi}=0$):
1. Counting $\phi$ legs gives $I_{\phi\theta} + E_\phi = V$.
2. Loop number gives $L = I_{\phi\theta} + I_{\theta\theta} - V + 1 = I_{\theta\theta} - E_\phi + 1$.
3. Counting integration measures ($4L$), propagators ($-2I_{\phi\theta}-2I_{\theta\theta}$), and internal derivatives ($2V_2 + V_\lambda - d_{\mathrm{ext}}$, where $d_{\mathrm{ext}}$ is the number of external spatial derivatives plus twice the number of external frequency derivatives):
   $$D_{\mathrm{div}} = 4L - 2(I_{\phi\theta}+I_{\theta\theta}) + 2V_2 + V_\lambda - d_{\mathrm{ext}} = 4 - 2E_\phi - d_{\mathrm{ext}} - V_\lambda. \tag{13}$$
Note that $D_{\mathrm{div}}$ is **independent of $E_\theta$ and of the loop order $L$**.

Because $I_{\phi\theta}$ is unconstrained (beyond $I_{\phi\theta} = V - E_\phi$), unlike the isotropic case (`arXiv:2606.20552`, where every vertex acts with derivatives only on $\phi$ or a single $\theta$ so non-daisy diagrams are UV-finite), **non-daisy diagrams with $I_{\phi\theta}\ge 1$ are logarithmically divergent at every loop order $L\ge 1$** whenever $\kappa_a\neq 0$ or $g_a\neq 0$.

By Eq. (13) and $E_\phi \ge 1$ (since $\Gamma^{(0,n)}\equiv 0$ by causality), the UV-divergent leading hydrodynamic sector ($D_{\mathrm{div}}\ge 0$ with $V_\lambda = 0$ or $V_\lambda=1$, excluding irrelevant higher-derivative terms and quadratic/linear UV power divergences removed by $SO(2)$+Itô) consists of:
- $(E_\phi=2, d_{\mathrm{ext}}=0)$: $D_{\mathrm{div}}=0$, $V_\lambda=0$, arbitrary $E_\theta = n\ge 0$ (noise sector);
- $(E_\phi=1, d_{\mathrm{ext}}=0)$: $D_{\mathrm{div}}=2$ ($V_\lambda=0$), $1$ ($V_\lambda=1$), $0$ ($V_\lambda=2$);
- $(E_\phi=1, d_{\mathrm{ext}}=1)$: $D_{\mathrm{div}}=1$ ($V_\lambda=0$), $0$ ($V_\lambda=1$);
- $(E_\phi=1, d_{\mathrm{ext}}=2)$: $D_{\mathrm{div}}=0$ ($V_\lambda=0$), arbitrary $E_\theta = n\ge 1$ (including the $\partial_t\theta$ term, which carries $d_{\mathrm{ext}}=2$ via $z=2$).

*(By Eq. (9) at $(1,0)$ and $(m,n)$ with $d_{\mathrm{ext}}=0$, $\Gamma^{(1,1)}(0;0)=m$ and $\Gamma^{(1,n)}(0;0,\dots,0)=0$ for all $n\ge 2$, while $\mathbb{Z}_2$ parity forbids even $n$ at $m=1$ with $V_\lambda=1$ since $V_\lambda=1$ is odd in $\mathbf{q}$. Thus all $d_{\mathrm{ext}}=0$ counterterms for $(m,n)\notin\{(2,0),(1,1)\}$ vanish identically, including any $(E_\phi=1, d_{\mathrm{ext}}=0, V_\lambda=2)$ term.)*

### 3.3 Polynomial Injectivity Lemma and Closure Proof

**Lemma (Injectivity of the soft-limit map on momentum polynomials).** *Let $\mathcal{P}_{m,n}^{(d_{\mathrm{ext}})}$ denote the vector space of homogeneous polynomials of spatial degree $d_{\mathrm{ext}}$ in the independent incoming $\theta$-momenta $(q_1,\dots,q_n)$ (and $p_2,\dots,p_m$ if $m\ge 2$) that are symmetric under permutations of $\{q_b\}$ and satisfy $\mathbb{Z}_2$ parity $P \mapsto (-1)^{m+n}$. Define the soft-limit map $\mathcal{S}_n : \mathcal{P}_{m,n}^{(d_{\mathrm{ext}})} \to \mathcal{P}_{m,n-1}^{(d_{\mathrm{ext}})}$ by setting $q_n = 0$. Then:*
1. *For $m=1$ and any $n > d_{\mathrm{ext}}$, $\ker(\mathcal{S}_n) = \{0\}$ (every monomial of degree $d_{\mathrm{ext}} < n$ misses at least one variable $q_b$, so by permutation symmetry it survives setting $q_n=0$).*
2. *For $m=1, d_{\mathrm{ext}}=2, n=2$: $\mathcal{P}_{1,2}^{(2)}$ is 2-dimensional (odd in $y$ since $m+n=3$), spanned by $q_{1x}q_{1y}+q_{2x}q_{2y}$ and $q_{1x}q_{2y}+q_{1y}q_{2x}$. Under $q_2\to 0$, the first maps to $q_{1x}q_{1y}\neq 0$ and the second vanishes; hence $\ker(\mathcal{S}_2)$ is **1-dimensional**, spanned solely by $q_{1x}q_{2y}+q_{1y}q_{2x}$ (the $T_2$ operator $\mathcal{O}_{T_2}$).*
3. *For $m=1, d_{\mathrm{ext}}=2, n=3$: $\mathcal{P}_{1,3}^{(2)}$ is 4-dimensional (even in $y$), and $\ker(\mathcal{S}_3)=\{0\}$ (verified symbolically in Section 2 of `verify_ward_and_rg.py`).*
4. *For $m=1, d_{\mathrm{ext}}=1, n=2$: $\mathcal{P}_{1,2}^{(1)}$ is 1-dimensional (spanned by $q_{1y}+q_{2y}$), and $\ker(\mathcal{S}_2)=\{0\}$.*
5. *For $m=1, d_{\mathrm{ext}}=2$ with one time derivative ($\propto i\nu_b$, degree $0$ in space): for $n=1$, $\Gamma^{(1,1)}$ has $-i\gamma\nu_1$ (1 parameter $\gamma$). For $n\ge 2$, $\mathbb{Z}_2$ requires parity $(-1)^{1+n}$ and $\nu_b$ is $\mathbb{Z}_2$-even, so even $n$ is forbidden; for odd $n\ge 3$, the unique permutation-symmetric linear frequency polynomial is $\sum_{b=1}^n \nu_b = -\omega_1$, and setting $q_n=0$ ($\nu_n=0$) maps it to $\sum_{b=1}^{n-1}\nu_b \neq 0$, hence $\ker(\mathcal{S}_n)=\{0\}$ for all $n\ge 2$.*
6. *For $m=2, d_{\mathrm{ext}}=0$: $\mathcal{P}_{2,n}^{(0)}$ is 1D (constants) for $n$ even and $0$ for $n$ odd; for $n\ge 2$ even, setting $q_n=0$ is the identity, so $\ker(\mathcal{S}_n)=\{0\}$.*

**Theorem (All-order perturbative closure of UV counterterms).** *Suppose inductively that up to loop order $L-1$, all UV divergences of the leading hydrodynamic sector ($E_\phi=1, d_{\mathrm{ext}}\le 2$ and $E_\phi=2, d_{\mathrm{ext}}=0$, with $V_\lambda\le 1$) are absorbed by local counterterms built strictly from the 6 operators in Eq. (1): $(\delta\gamma, \delta\Delta, \delta\kappa, \delta\kappa_a, \delta g_a, \delta\lambda)$, preserving the Ward identity Eq. (9). Then at loop order $L$, the divergent part $\Gamma_{\mathrm{div},L}^{(m,n)}$ is a local polynomial satisfying Eq. (9) and is uniquely determined by those same 6 counterterms:*
- **$d_{\mathrm{ext}}=0, m=2$:** $\Gamma_{\mathrm{div},L}^{(2,0)} = -2\,\delta\Delta_L$. By Eq. (9), $\Gamma_{\mathrm{div},L}^{(2,1)}(p_1,p_2;0) = \mathcal{R}_{\mathrm{tot}}(-2\delta\Delta_L)=0$, and by induction $\ker(\mathcal{S}_n)=\{0\}$ gives $\Gamma_{\mathrm{div},L}^{(2,n)}=0$ for all $n\ge 1$.
- **$d_{\mathrm{ext}}=0, m=1$:** $\Gamma_{\mathrm{div},L}^{(1,1)}(0;0)=0$ (since $m=Q_k(0)$ is unrenormalized by Eq. (9) at $(1,0)$); induction gives $\Gamma_{\mathrm{div},L}^{(1,n)}(p;0,\dots,0)=0$ for all $n\ge 1$.
- **$\partial_t\theta$ sector ($m=1$, linear in $\nu_b, \omega_1$):** $\Gamma_{\mathrm{div},L}^{(1,1)}\supset -i\,\delta\gamma_L\,\nu_1$. Since $\mathcal{R}_{\mathrm{tot}}(-i\nu_1)=0$, $\Gamma_{\mathrm{div},L}^{(1,2)}|_{q_2=0}=0$, and by Item 5 above $\Gamma_{\mathrm{div},L}^{(1,n)}|_{\partial_t} = 0$ for all $n\ge 2$.
- **$d_{\mathrm{ext}}=1, m=1$ (odd in $\mathbf{q}$, $V_\lambda$ odd):** $\mathbb{Z}_2$ forces $\Gamma_{\mathrm{div},L}^{(1,1)}\supset i\,\delta\lambda_L\,q_{1x}$ (forbidding $q_{1y}$). Applying Eq. (9) iteratively produces the exact Taylor series of $\delta\lambda_L(\cos\theta\,\partial_x\theta + \sin\theta\,\partial_y\theta)$, and $\ker(\mathcal{S}_n)=\{0\}$ for all $n\ge 2$ forces uniqueness at every $(1,n)$.
- **$d_{\mathrm{ext}}=2, m=1$ (spatial quadratic):** $\mathbb{Z}_2$ forces $\Gamma_{\mathrm{div},L}^{(1,1)}\supset \delta D_{x,L}\,q_{1x}^2 + \delta D_{y,L}\,q_{1y}^2$, fixing $\delta\kappa_L = (\delta D_{x,L}+\delta D_{y,L})/2$ and $\delta\kappa_{a,L} = (\delta D_{x,L}-\delta D_{y,L})/2$. At $(1,2)$, Eq. (9) fixes the coefficient of $q_{1x}q_{1y}+q_{2x}q_{2y}$ to $2(\delta D_{x,L}-\delta D_{y,L}) = 4\delta\kappa_{a,L}$, leaving **one** free coefficient in $\ker(\mathcal{S}_2)$, which is $\delta g_{a,L}$ multiplying $-2(q_{1x}q_{2y}+q_{1y}q_{2x})$ (i.e., $\mathcal{O}_{T_2}$). For all $n\ge 3$, $\ker(\mathcal{S}_n)=\{0\}$ (Items 1 & 3), so Eq. (9) uniquely determines every higher $\Gamma_{\mathrm{div},L}^{(1,n)}$ to match the exact trigonometric expansions of $\delta\kappa_L\mathcal{O}_{\mathrm{iso}} + \delta\kappa_{a,L}\mathcal{O}_{T_1} + \delta g_{a,L}\mathcal{O}_{T_2}$.

*Remark on subtle caveat (weakest step):* The argument above assumes that the UV-divergent part $\Gamma_{\mathrm{div},L}^{(m,n)}$ at $L$ loops (after subtracting lower-loop counterterms) is a **local polynomial** satisfying Eq. (9) — in particular, that no $\ln(q/m)$ nonlocal divergences survive in $d_{\mathrm{ext}}=2$ or $d_{\mathrm{ext}}=1$, and no higher-degree polynomial subdivergences pollute the leading sector via $d_{\mathrm{ext}}=0,1$ subdiagrams. While standard for polynomial theories via the BPHZ/Zimmermann forest formula (and verified here at 1 loop, 2 loops, and 3 loops in explicit sectors), carrying out the complete forest-formula induction with infinitely many derivative $\theta$-vertices (and $m$-dependent finite parts from $d_{\mathrm{ext}}=0$ subdiagrams) is *not* completed diagram-by-diagram in this solution. In addition, the $O(\lambda^2)$ sector with $V_\lambda=2$ yields **UV-finite** nonlocal/massive corrections (such as $\rho\lambda_y^2 \propto \lambda^2/m$ in §4.3) that generate higher powers of $T_1, T_2$ and higher-derivative terms in the IR, while remaining consistent with the 6-parameter **UV** counterterm closure (at $z=2$, $\lambda^2$ contributes only UV-finite terms to $\Gamma^{(1,n)}$).

*Remark on the $\delta$-expansion near $u=1$ (`arXiv:2608.05805`):* Near the QLRO line $\lambda\to 0$, $\cos(2\theta), \sin(2\theta)$ have scaling dimension $4u$ (from $\langle e^{\pm 2i\theta(\mathbf{r})}e^{\mp 2i\theta(0)}\rangle \sim r^{-8u}$), so at $u=1$ ($\delta = 1-u \ll 1$), both $\mathcal{O}_{T_1}$ and $\mathcal{O}_{T_2}$ have scaling dimension $2+4u \approx 6$ (RG eigenvalue $\approx -4$) and are strongly irrelevant near the endpoint. Thus the $z=2$ closure holds at fixed $u \ll 1$, whereas in the $\delta$-expansion of `arXiv:2608.05805` the anisotropic operators are irrelevant perturbations.

---

## 4. Explicit 1-Loop 2-Point, 3-Point, and 4-Point Verification

### 4.1 Pointwise Mass Cancellation and Exact 1-Loop Beta Functions

Using the exact bare vertices $V_0^{(1,n)}$ ($n=1,\dots,5$) generated symbolically in `verify_ward_and_rg.py`, the 1-loop response self-energy $\Sigma^{(1,1)}(-q;q)$ combines the tadpole $\tfrac{1}{2}V_0^{(1,3)}(q,\mathbf{l},-\mathbf{l})I_C(\mathbf{l})$ and bubble $-V_0^{(1,2)}(\mathbf{l}+\mathbf{q},-\mathbf{l})V_0^{(1,2)}(q,\mathbf{l})I_{GC}(\mathbf{l},q)$, where (after shifting $\nu'=\nu-\lambda l_x/\gamma$ and closing in the lower half-plane, with $\Omega(\mathbf{l})=D_x l_x^2 + D_y l_y^2 + m$):
$$I_C(\mathbf{l}) = \frac{\Delta}{\gamma\Omega(\mathbf{l})}, \qquad I_{GC}(\mathbf{l},q) = \frac{\Delta}{\gamma\Omega(\mathbf{l})\bigl[\Omega(\mathbf{l}+\mathbf{q})+\Omega(\mathbf{l})-i\gamma\omega+i\lambda q_x\bigr]}.$$
At $q=0$ and $\lambda=0$, the integrand satisfies the **exact pointwise rotation-derivative identity** (verified symbolically `= 0`):
$$\left.\Sigma^{(1,1)}(0;0)\right|_{\lambda=0} = \frac{2\Delta g_{\mathrm{nd}}}{\gamma}\left(l_y\frac{\partial}{\partial l_x} - l_x\frac{\partial}{\partial l_y}\right)\frac{l_x l_y}{\Omega(\mathbf{l})}. \tag{14}$$
This immediately explains both (i) why $\delta m = 0$ identically under any $SO(2)$-invariant cutoff (e.g., circular shell $|\mathbf{l}|=3$ gives $|\delta m| = 1.99\times 10^{-17}$ in `results_data.json`), and (ii) why a non-$SO(2)$-invariant cutoff (such as an elliptic or directional cutoff) breaks Eq. (9) by failing to integrate $\mathcal{R}_{\mathbf{l}}(\cdot)$ to zero.

Evaluating the UV logarithmic coefficient $\ln(\Lambda/\mu)$ (with $s \equiv \ln(\Lambda/\mu)$ and $\beta_P^{\mathrm{(diag)}} \equiv \partial P_R/\partial s$ at fixed bare couplings, so $Z_P = 1 - (\beta_P/P)\ln(\Lambda/\mu)$) for $\Gamma^{(2,0)}(0,0)$, $\Gamma^{(1,1)}(-q;q)$, and all **5 topologies** of $\Gamma^{(1,2)}(-q_1-q_2;q_1,q_2)$ (tadpole, two $2$-vertex bubbles $D_{2b}$, one $2$-vertex bubble $D_{2c}$, two $3$-vertex triangles $D_{3a}$ using $I_{GGC}$, and one $3$-vertex triangle $D_{3b}$ using $I_{GG^*C}$) yields the exact 1-loop beta functions (all verified symbolically `= 0` in Section 3 of `verify_ward_and_rg.py`):

| Coupling $P$ | Exact 1-loop $\beta_P^{\mathrm{(diag)}} = \partial P_R/\partial\ln(\Lambda/\mu)$ |
|---|---|
| $\Delta$ | $\dfrac{\Delta^2 g_{\mathrm{nd}}^2}{4\pi\gamma D_x^{3/2} D_y^{3/2}}$ |
| $\gamma$ | $\dfrac{\Delta (D_x - D_y) g_{\mathrm{nd}}}{8\pi D_x^{3/2} D_y^{3/2}}$ |
| $D_x$ | $\dfrac{\Delta\bigl(D_x^2 - 6D_x D_y + 3D_x g_a + 5D_y^2 - 3D_y g_a + 2g_a^2\bigr)}{8\pi\gamma\sqrt{D_x}\,D_y^{3/2}}$ |
| $D_y$ | $\dfrac{\Delta\bigl(5D_x^2 - 6D_x D_y + 3D_x g_a + D_y^2 - 3D_y g_a + 2g_a^2\bigr)}{8\pi\gamma D_x^{3/2}\sqrt{D_y}}$ |
| $g_a$ | $-\dfrac{\Delta g_a}{\pi\gamma\sqrt{D_x D_y}}$ |
| $\lambda$ (bare, $\gamma$ unrescaled) | $-\dfrac{\Delta\lambda(3D_x - D_y + g_a)}{8\pi\gamma D_x^{3/2}\sqrt{D_y}}$ |
| $\lambda_{\mathrm{phys}} \equiv \lambda/\gamma$ (co-moving) | $-\dfrac{\Delta\lambda(D_x + D_y + g_a)}{8\pi\gamma\sqrt{D_x}\,D_y^{3/2}}$ |
| $\Delta_{\mathrm{phys}} \equiv \Delta/\gamma^2$ | $\dfrac{\Delta_{\mathrm{phys}}\,\Delta\,g_a\,g_{\mathrm{nd}}}{4\pi\gamma D_x^{3/2} D_y^{3/2}}$ |

*(Note: $\beta_{D_x}$ and $\beta_{D_y}$ agree under $D_x\leftrightarrow D_y$, and $\beta_\lambda^{\mathrm{(bare)}} - (\lambda/\gamma)\beta_\gamma = \beta_{\lambda_{\mathrm{phys}}}$ identically. Also the 3-pt Ward identities hold identically symbolically: $\partial_{q_{1x}}\partial_{q_{1y}}\Gamma^{(1,2)}_{\mathrm{log}} = \partial_{q_{2x}}\partial_{q_{2y}}\Gamma^{(1,2)}_{\mathrm{log}} = 2(\beta_{D_x}-\beta_{D_y})$, $\partial_{q_{1x}}\partial_{q_{2y}}\Gamma^{(1,2)}_{\mathrm{log}} = \partial_{q_{1y}}\partial_{q_{2x}}\Gamma^{(1,2)}_{\mathrm{log}} = -2\beta_{g_a}$, and the $O(\lambda)$ coefficient at $q_2=0$ equals $\beta_\lambda^{\mathrm{(bare)}}$.)*

### 4.2 Independent $\frac{1}{2}\mathrm{Tr}\ln S^{(2)}$ Verification (2-Point, 3-Point, and 4-Point)

As a completely independent check bypassing all manual Feynman-diagram enumeration, Section 4 of `verify_ward_and_rg.py` evaluates $\Gamma_{1\text{-loop}} = \frac{1}{2}\mathrm{Tr}\ln(I + G_0 M)$ directly via exact bitmask DP at a generic anisotropic parameter point $(\gamma,\lambda,D_x,D_y,g_a,\Delta,m)=(1.1,0.7,1.7,0.9,1.3,0.8,0.5)$ on a deep-UV circular shell $r_{\mathrm{uv}}=200$:

| Quantity | $\frac{1}{2}\mathrm{Tr}\ln S^{(2)}$ | Analytic / Ward prediction | Rel. error |
|---|---:|---:|---:|
| $\delta m$ (shell $r=3$) | $1.99\times 10^{-17}$ | $0$ | — |
| $\beta_\Delta$ | $+0.10788598$ | $+0.10788942$ | $3.19\times 10^{-5}$ |
| $\beta_\gamma$ | $+0.02825585$ | $+0.02825675$ | $3.19\times 10^{-5}$ |
| $\beta_\lambda$ | $-0.05298042$ | $-0.05298141$ | $1.87\times 10^{-5}$ |
| $\beta_{D_x}$ | $+0.11072881$ | $+0.11073345$ | $4.18\times 10^{-5}$ |
| $\beta_{D_y}$ | $+0.17311572$ | $+0.17311849$ | $1.60\times 10^{-5}$ |
| $\beta_{g_a}$ | $-0.24329902$ | $-0.24330166$ | $1.09\times 10^{-5}$ |
| $\Gamma^{(1,2)}_{q_{1x}q_{1y}}$ | $-0.12477587$ | $2(\beta_{D_x}-\beta_{D_y})=-0.12477008$ | $4.64\times 10^{-5}$ |
| $\Gamma^{(1,3)}_{q_{1x}^2}$ | $+0.12477716$ | $-2(\beta_{D_x}-\beta_{D_y})=+0.12477008$ | $5.68\times 10^{-5}$ |
| $\Gamma^{(1,3)}_{q_{1y}^2}$ | $-0.12477806$ | $+2(\beta_{D_x}-\beta_{D_y})=-0.12477008$ | $6.39\times 10^{-5}$ |
| $\Gamma^{(1,3)}_{q_{1x}q_{2x}}$ | $-0.97319273$ | $+4\beta_{g_a}=-0.97320663$ | $1.43\times 10^{-5}$ |
| $\Gamma^{(1,3)}_{q_{1y}q_{2y}}$ | $+0.97319279$ | $-4\beta_{g_a}=+0.97320663$ | $1.42\times 10^{-5}$ |
| $\Gamma^{(1,3)}_{i q_{1x}}$ | $+0.05298017$ | $-\beta_\lambda=+0.05298141$ | $2.34\times 10^{-5}$ |

For the **noise 3-point Ward identity** $\Gamma^{(2,1)}(p_1,p_2;0) = (\mathcal{R}_{p_1}+\mathcal{R}_{p_2})\Gamma^{(2,0)}(p_1,p_2)$ at generic finite $p_1=(0.37,0.31,-0.23)=-p_2$ on a circular disk $|\mathbf{l}|\le\Lambda$, the boundary mismatch decays cleanly as $\Lambda^{-2}$:
- $\Lambda=5$: $|\mathrm{LHS}-\mathrm{RHS}| = 9.81\times 10^{-5}$,
- $\Lambda=10$: $|\mathrm{LHS}-\mathrm{RHS}| = 2.57\times 10^{-5}$ (ratio $3.82$),
- $\Lambda=20$: $|\mathrm{LHS}-\mathrm{RHS}| = 6.50\times 10^{-6}$ (ratio $3.95$).

### 4.3 Limiting Cases and Breakdown of the Isotropic Recursion

1. **Isotropic limit ($D_x=D_y=\kappa, g_a=0$):** $\beta_\Delta = \beta_\gamma = \beta_{D_x} = \beta_{D_y} = \beta_{g_a} = 0$, $\beta_\lambda = -\Delta\lambda/(4\pi\gamma\kappa)$, recovering `arXiv:2606.20552v3` Eq. `\eqref{eq:logdiv}`/`\eqref{eq:anomalousdims}` (and matching `arXiv:2608.05805` and `arXiv:2608.05851`).
2. **$O(\lambda^2)$-induced anisotropy in the strictly isotropic bare model ($D_x=D_y=\gamma=\Delta=\lambda=1, g_a=0, m=0.5$):** Integrating up to $\Lambda=30$ via $\frac{1}{2}\mathrm{Tr}\ln S^{(2)}$ yields
   $$\delta D_x = +2.37\times 10^{-11},\quad \delta D_y = +0.0596370,\quad \Gamma^{(1,2)}_{q_{1x}q_{1y}} = -0.1192703,\quad \Gamma^{(1,2)}_{q_{1x}q_{2y}} = -0.1192721,$$
   matching Chaté & Solon (`arXiv:2611.07771`, Eq. `\eqref{eq:renorm}`) $\rho\lambda_y^2 = 3\Delta(\lambda/2)^2/(8\pi m\sqrt{D_x D_y}) = 3/(16\pi) = +0.0596831$ to $0.08\%$ (limited by $\Lambda=30$ truncation), inducing $\delta\kappa_a = -\tfrac{1}{2}\rho\lambda_y^2$ and $\delta g_a = +\rho\lambda_y^2$ while keeping $\delta g_{\mathrm{nd}} = -9.12\times 10^{-7}\approx 0$ (consistent with Eq. (12)). Thus the isotropic reduced recursion fails even at $O(\lambda^2)$ in the isotropic bare model once finite momentum-dependent corrections are retained.
3. **$T_1$-only ($g_a=0, D_x=1.7, D_y=0.9, \lambda=0, \Delta=\gamma=1, m=0.5$):** Although $\beta_{g_a}|_{g_a=0} = 0$ at 1-loop UV-log order, the finite part on $|\mathbf{l}|\le 25$ gives $\Gamma^{(1,2)}_{q_{1x}q_{2y}} = +0.00443399$, i.e., a finite induced $g_a = -0.00221700 \neq 0$. Thus $g_a=0$ is **not** symmetry-protected (only $g_{\mathrm{nd}}=0$ is protected to all loops).
4. **$T_2$-only ($D_x=D_y=\kappa, g_a\neq 0, \lambda=0$):** $\beta_\gamma = 0$, $\beta_\Delta/\Delta = \beta_\kappa/\kappa = \Delta g_a^2/(4\pi\gamma\kappa^3) = u w^2$, $\beta_{\kappa_a} = 0$, $\beta_{g_a} = -4 u g_a$.
5. **Total-divergence submanifold ($g_{\mathrm{nd}} = 0 \iff g_a = D_y - D_x = -2\kappa_a$):** $\beta_\Delta = \beta_\gamma = 0$, $\beta_{g_{\mathrm{nd}}}|_{g_{\mathrm{nd}}=0} = 0$ (verified symbolically `= 0`), and $\beta_{D_x}, \beta_{D_y}$ simplify to
   $$\beta_{D_x}\big|_{g_{\mathrm{nd}}=0} = -\frac{\Delta(D_x - D_y)}{2\pi\gamma\sqrt{D_x D_y}} = -\frac{\Delta\kappa_a}{\pi\gamma\sqrt{D_x D_y}},\qquad \beta_{D_y}\big|_{g_{\mathrm{nd}}=0} = +\frac{\Delta(D_x - D_y)}{2\pi\gamma\sqrt{D_x D_y}} = +\frac{\Delta\kappa_a}{\pi\gamma\sqrt{D_x D_y}},$$
   so **$\beta_\kappa|_{g_{\mathrm{nd}}=0} = (\beta_{D_x}+\beta_{D_y})/2 = 0$ identically** (also forced immediately by Eq. (16) + Eq. (12)), while $\beta_{\kappa_a}|_{g_{\mathrm{nd}}=0} = -4u\kappa_a$ and $\beta_{g_a}|_{g_{\mathrm{nd}}=0} = -2\beta_{\kappa_a}|_{g_{\mathrm{nd}}=0} = +8u\kappa_a$. This matches `arXiv:2611.07771` Eq. `\eqref{eq:renorm}` verbatim: with $\langle\varphi^2\rangle_0 = \frac{\Delta}{2\pi\sqrt{D_x D_y}}\ln(\Lambda/\mu)$ and $3M = D_y - D_x$, $3M\langle\varphi^2\rangle_0$ yields $\beta_{D_x} = -\frac{\Delta(D_x-D_y)}{2\pi\gamma\sqrt{D_x D_y}}$.

### 4.4 Comparison with Jentsch & Erzberger (`arXiv:2608.05851`)

Translating $\mu_x=D_x, \mu_y=D_y, \mu_3=-g_a, D=\Delta$, the sharp-cutoff NPRG flow in `arXiv:2608.05851` Supp. Sec. 8 reproduces our bare $\beta_{D_x}, \beta_{D_y}, \beta_{-g_a}$ identically at $\lambda=0$, and reproduces our **co-moving** $\beta_{\lambda_{\mathrm{phys}}}$ (because they project in the co-moving frame $\omega_p + (\lambda/\gamma)p_x$). However, both Supp. Sec. 7 (smooth regulator) and Supp. Sec. 8 (sharp regulator) set $\partial_\ell D = \partial_\ell\gamma = 0$ everywhere. While their **smooth-regulator** Malthusian fixed point ($\bar\lambda^*=\sqrt{8/5}, \bar\mu_x^*=0, \bar\mu_y^*=1/5, \bar\mu_3^*=-1/5$) happens to lie on the protected manifold $g_{\mathrm{nd}}^* = \bar\mu_x^*-\bar\mu_y^*-\bar\mu_3^* = 0$, their **sharp-cutoff** fixed point (solved analytically in `verify_ward_and_rg.py` via $r = \mu_3/\mu_y$: $\bar\lambda^* = 0.94541, \bar\mu_x^* = 0, \bar\mu_y^* = 0.02931, \bar\mu_3^* = +0.05327$) lies **off** the protected manifold with $g_{\mathrm{nd}}^* = -0.08258 \neq 0$, where the true 1-loop $\beta_\Delta$ and $\beta_\gamma$ are generically nonzero (and divergent as $\bar\mu_x\to 0$; note also that their sharp cutoff $D\to D\Theta(q_y-k)$ is non-$SO(2)$-invariant, though the 1-loop noise integrand $V_{12}(\mathbf{l},-\mathbf{l})^2 = 16 g_{\mathrm{nd}}^2 l_x^2 l_y^2 \ge 0$ is strictly positive off the axes so $\beta_\Delta > 0$ for $g_{\mathrm{nd}}\neq 0$ regardless).

---

## 5. Exact 1-Loop RG Flow and Higher-Loop Fate of Surviving Relations

### 5.1 Exact 1-Loop Invariant and Global IR Attraction at $\lambda = 0$

Introduce the three dimensionless couplings
$$u \equiv \frac{\Delta}{4\pi\gamma\sqrt{D_x D_y}} > 0, \qquad d \equiv \frac{D_x - D_y}{\sqrt{D_x D_y}} \in \mathbb{R}, \qquad w \equiv \frac{g_a}{\sqrt{D_x D_y}} \in \mathbb{R}.$$
From §4.1, at $\lambda=0$ the 1-loop RG flow closes in exact rational form (verified symbolically via $D_x=t, D_y=1/t$ in Section 3 of `verify_ward_and_rg.py`):
$$\frac{du}{ds} = -d^2 u^2, \qquad \frac{dd}{ds} = -d(d^2 + 4)u, \qquad \frac{dw}{ds} = -\frac{1}{2}uw\bigl(3d^2 + 3dw + 2w^2 + 8\bigr). \tag{15}$$
Two immediate exact consequences follow:
1. **Exact 1-loop invariant:** $\dfrac{d}{ds}\!\left(\dfrac{u}{\sqrt{d^2+4}}\right) = 0$, i.e.,
   $$\frac{\Delta}{4\pi\gamma\kappa} = \frac{\Delta}{2\pi\gamma(D_x + D_y)} = \mathrm{const} \qquad \forall\,(D_x, D_y, g_a)! \tag{16}$$
   (Equivalently, $\beta_\Delta/\Delta - \beta_\gamma/\gamma - \beta_\kappa/\kappa = 0$ at 1 loop for all $(D_x,D_y,g_a)$.)
2. **Global IR attraction:** Since $3d^2 + 3dw + 2w^2 + 8$ is a quadratic in $w$ with discriminant $9d^2 - 8(3d^2+8) = -15d^2 - 64 < 0$, it is strictly positive for all $(d,w)\in\mathbb{R}^2$. Moreover $u(s) \ge u_\infty \equiv u_0/\sqrt{1 + d_0^2/4} > 0$, so $d(s)\to 0$ and $w(s)\to 0$ exponentially in $s$ for *every* initial condition $(u_0>0, d_0, w_0)$. Every trajectory flows globally to the isotropic QLRO line $(u_\infty, 0, 0)$ with
   $$u_\infty = \frac{\Delta_0}{2\pi\gamma_0(D_{x,0}+D_{y,0})} \le u_0, \tag{17}$$
   (strictly smaller when $D_{x,0}\neq D_{y,0}$), shifting the 1-loop critical threshold for relevance of $\lambda$ from $u_0=1$ to $u_\infty = 1$.

### 5.2 All-Orders-in-$u$ Proof for $O(\kappa_a^2)$ on $g_{\mathrm{nd}} = 0$

On the protected manifold $g_{\mathrm{nd}} = 0$ ($g_a = -2\kappa_a$), $\beta_\Delta = \beta_\gamma = 0$ holds to **all loop orders** by Eq. (12), and at 1 loop $\beta_\kappa|_{g_{\mathrm{nd}}=0} = 0$ identically (§4.3). To test whether $\beta_\kappa|_{g_{\mathrm{nd}}=0} = 0$ persists beyond 1 loop at $O(\kappa_a^2)$ ($\lambda=0$), we write $S_1|_{g_{\mathrm{nd}}=0} = 2\kappa_a\int\bigl[e^{2i\theta}(\partial\phi)(\partial\theta) + e^{-2i\theta}(\bar\partial\phi)(\bar\partial\theta)\bigr]$ in complex coordinates $z=x+iy, \bar z=x-iy$. The sole $O(\kappa_a^2)$ contribution to $\kappa(\nabla\phi)\cdot(\nabla\theta) = 2\kappa[(\partial\phi)(\bar\partial\theta) + (\bar\partial\phi)(\partial\theta)]$ comes from the cross correlator $-4\kappa_a^2\langle O_+(1)O_-(2)\rangle$, whose kernel weighted by the full Gaussian dressing $F(z,\bar z) = \exp[-4(C_0-C(z,\bar z))]$ satisfies the **exact real-space total-derivative identity** (verified symbolically `= 0` in Section 5 of `verify_ward_and_rg.py`):
$$(c_{\partial_{\bar z}\epsilon_2} - \bar z\,c_{\epsilon_2})\,F = -\frac{\partial}{\partial z}\!\left[G_{\bar z}\,\frac{\partial}{\partial\bar z}(\bar z\,F)\right], \tag{18}$$
for arbitrary isotropic Green's function $G(z,\bar z)$ and correlator $C(z,\bar z)$ (with $\partial_z F = 4 C_z F$, $\partial_{\bar z} F = 4 C_{\bar z} F$, $\partial_z\partial_{\bar z} F = (4C_{z\bar z} + 16 C_z C_{\bar z})F$). Thus $\beta_\kappa|_{O(\kappa_a^2),\,g_{\mathrm{nd}}=0} = 0$ to **all orders in $u$** (including $1,2,3,\dots$ loops; the boundary term vanishes at both $r\to 0$ and $r\to\infty$).

### 5.3 Higher-Loop Breakdown of $\beta_{\Delta/(\gamma\kappa)}=0$ and $\beta_\gamma=0$ at $T_2$-Only ($\kappa_a=0, g_a\neq 0, \lambda=0$)

To test whether the surviving 1-loop relations $\beta_{\Delta/(\gamma\kappa)}=0$ and $\beta_\gamma=0$ reflect a hidden all-order symmetry off $g_{\mathrm{nd}}=0$, we compute the exact all-orders-in-$u$ coefficient of $w^2 = (g_a/\kappa)^2$ in $(\beta_\Delta/\Delta, \beta_\gamma/\gamma, \beta_\kappa/\kappa)$ at $\kappa_a = 0, \lambda = 0$ via exact Cartesian Gaussian Wick contraction in the Amit–Neudecker scaling variable $s = r^2/(4\kappa t)$ (Section 5 of `verify_ward_and_rg.py`). Writing the exact kernels $(N_c, G_c, K_c)$ and $D_c \equiv N_c - G_c - K_c$ (so the $O(w^2)$ beta functions are $\int_0^\infty ds\,X_c(s,u)\,e^{-4u h(s)}$):
- **1-loop (universal):** $N_c[u^1] = 2e^{-2s}$, $G_c[u^1] = 0$, $K_c[u^1] = 4se^{-2s}$, and $D_c[u^1] = 2(1-2s)e^{-2s} = \frac{d}{ds}(2se^{-2s})$. Thus $N_1 = K_1 = 1$, $G_1 = 0$, $D_1 = 0$. Moreover, in general dimension $d$, $N_1(d) = 4\cdot\frac{1}{d(d+2)}\cdot\frac{d(d+2)}{8} = \frac{1}{2}$ and $K_1(d) = 2\cdot\frac{1}{d}\cdot\frac{d}{2} - \frac{1}{2} = \frac{1}{2}$, so $N_1(d)-K_1(d)=0$ identically for all $d$.
- **2-loop $\gamma$:** $G_c[u^2] = 8(3e^{-3s}-2e^{-2s}) = \frac{d}{ds}[8(e^{-2s}-e^{-3s})]$, so $G_2 = 0$ in proper-time schemes (verified to $-7.99\times 10^{-13}$).
- **2-loop $\Delta/(\gamma\kappa)$:** Expanding $D_c[u^2](s) - 4h(s)D_c[u^1](s)$:
  - $\int_0^\infty D_c[u^2](s)\,ds = \frac{4}{3} + \frac{8}{3} - 16\ln\frac{4}{3} = 4 - 16\ln\frac{4}{3}$ (exact via elementary + Frullani integrals);
  - With **$t$-fixed** UV cutoff ($h(s) = \ln s + E_1(s)$, which also matches the $e^{-2\kappa mt}=e^{-mr^2/(2s)}$ massive-propagator factor common to $N_c[u^1]$ and $K_c[u^1]$): integrating by parts gives $-4\int_0^\infty h(s)\frac{d}{ds}(2se^{-2s})\,ds = +8\int_0^\infty (1-e^{-s})e^{-2s}\,ds = +\frac{4}{3}$, hence
    $$c_2^{(t)} = 16\left(\frac{1}{3}-\ln\frac{4}{3}\right) \approx +0.730420174105 \quad (\text{num: } +0.730420174105,\;\text{diff } +3.48\times 10^{-13}).$$
  - With **$r$-fixed** UV cutoff ($h(s) = E_1(s)$): integrating by parts gives $-8\int_0^\infty e^{-3s}\,ds = -\frac{8}{3}$, hence
    $$c_2^{(r)} = 16\left(\frac{1}{12}-\ln\frac{4}{3}\right) \approx -3.269579825895 \quad (\text{num: } -3.269579825882,\;\text{diff } +1.30\times 10^{-11}).$$
  - Independently, the 2-loop *connected* noise piece $W_3 = \int_0^\infty (-16(e^s-1)^2 e^{-3s}/s)\,ds = -16\ln\frac{4}{3}$ (independent of $h(s)$) is evaluated directly in momentum space via Poisson's integral, giving $-4.602913159219$ vs. exact $-4.602913159228$ (diff $+9.23\times 10^{-12}$).
- **3-loop $\gamma$:** Expanding $G_c[u^3](s) - 4h(s)G_c[u^2](s)$ with $G_c[u^3](s) = 32(e^{-s}-5e^{-2s}+7e^{-3s}-3e^{-4s})/s$:
  - Frullani gives $\int_0^\infty G_c[u^3]\,ds = 32(11\ln 2 - 7\ln 3)$.
  - For $h(s)=\ln s + E_1(s)$ ($t$-fixed): $-32[\ln\frac{4}{3} - \ln\frac{3}{2}] = 32(-3\ln 2 + 2\ln 3)$, yielding
    $$G_3^{(t)} = 32\ln\frac{256}{243} \approx +1.667712036448 \quad (\text{num: } +1.667712036447,\;\text{diff } -1.71\times 10^{-12}).$$
  - For $h(s)=E_1(s)$ ($r$-fixed): $-32[\ln 4 - \ln 3] = 32(-2\ln 2 + \ln 3)$, yielding
    $$G_3^{(r)} = 96\ln\frac{8}{9} \approx -11.307171423013 \quad (\text{num: } -11.307171422969,\;\text{diff } +4.38\times 10^{-11}).$$

*Scheme-dependence caveat (crucial for rigor):* Because $\beta_w = -4uw \neq 0$ at 1 loop, finite symmetry-preserving coupling redefinitions shift these single coefficients:
- $u' = u(1 + a_1 u w^2) \implies c_2 \mapsto c_2 - 8 a_1$ (indeed $c_2^{(t)}-c_2^{(r)}=+4$ corresponds to $a_1=-\tfrac{1}{2}$);
- $\gamma' = \gamma(1 + b_0 u w^2 + b_1 u^2 w^2) \implies G_2 \mapsto G_2 - 8 b_0$ and $G_3 \mapsto G_3 - 8 b_1$ (and $G_3^{(t)}-G_3^{(r)} = 32\ln\tfrac{3}{2}$ corresponds to $b_1 = -4\ln\tfrac{3}{2}$).
- Note that in the *exact* massive propagator, $G_c[u^2]$ splits into terms carrying $e^{-3\kappa mt}$ vs. $e^{-2\kappa mt}$ and $C_x$'s $e^{-mr^2/(4w)}$, shifting $G_3$ further relative to $G_3^{(t)}$.

Thus the 1-loop vanishing $D_1 = 0$ (and $G_1 = 0$) is genuinely universal, whereas at 2 loops ($\Delta/(\gamma\kappa)$) and 3 loops ($\gamma$) no Ward identity enforces cancellation in standard proper-time schemes — the coefficients are explicitly nonzero and scheme-dependent (and differ even in sign between $t$-fixed and $r$-fixed cutoffs).

---

## 6. Consolidated Survival Table and Open Directions

| Relation / Quantity | Status | Exact Scope / Evidence |
|---|---|---|
| Full soft-limit Ward identity Eq. (9) & finite rotation Eq. (11) | **Exact, all loops** | Any $SO(2)$-invariant action with $T_1,T_2$, Itô, isotropic causal regulator $Q_k$ |
| Mass non-renormalization $\Gamma^{(1,1)}(0;0)=Q_k(0)$ | **Exact, all loops** | Same; breaks under non-$SO(2)$-invariant cutoffs (§4.1) |
| 6-parameter UV closure $(\gamma,\Delta,\kappa,\kappa_a,g_a,\lambda)$ | **Perturbative, all loops** | $d=2, z=2$ loop expansion, $m>0$, Itô, $SO(2)$ dim-reg (modulo Zimmermann forest-formula caveat) |
| Reduced recursion of `arXiv:2606.20552` | **Broken** | Fails at 1-loop UV-log for $\kappa_a$ or $g_a\neq 0$, and at finite $O(\lambda^2)$ even for bare isotropic model |
| $\beta_\Delta = \beta_\gamma = 0$ | **Exact all loops on $g_{\mathrm{nd}}=0$; broken at 1 loop off $g_{\mathrm{nd}}=0$** | Protected by $\phi\to\phi+c(t)$ (Eq. (12)) iff $g_{\mathrm{nd}} = D_x-D_y+g_a = 0$ |
| $\beta_{g_a}=0$ ($T_1$-only) | **Broken** | Finite $g_a$ generated at 1 loop even at $\lambda=0$ ($g_a=-0.002217$ in §4.3) |
| $\beta_{\Delta_{\mathrm{phys}}}/\Delta_{\mathrm{phys}} = 0$ | **Broken at 1 loop** | Equals $\Delta g_a g_{\mathrm{nd}}/(4\pi\gamma D_x^{3/2}D_y^{3/2})$ |
| $\beta_{\Delta/(\gamma\kappa)} = 0$ (all $D_x,D_y,g_a$) | **1-loop exact; broken at 2 loops off $g_{\mathrm{nd}}=0$** | Universal invariant Eq. (16) at 1 loop; $c_2^{(t)}=16(\frac{1}{3}-\ln\frac{4}{3})$, $c_2^{(r)}=16(\frac{1}{12}-\ln\frac{4}{3})$ at $T_2$-only |
| $\beta_\gamma = 0$ at $\kappa_a = 0, g_a \neq 0$ | **1-loop & 2-loop ($G_2=0$) in proper-time; broken at 3 loops** | $G_3^{(t)}=32\ln\frac{256}{243}$, $G_3^{(r)}=96\ln\frac{8}{9}$ (scheme-dependent) |
| $O(\kappa_a^2)$ dressed isotropic kernel Eq. (18) on $g_{\mathrm{nd}}=0$ | **Exact all orders in $u$** | Total derivative in real space for arbitrary $G,C$ |

**Remaining open problems:**
1. Complete diagrammatic BPHZ/Zimmermann forest-formula proof ruling out non-local subdivergences from infinitely many derivative $\theta$-vertices at arbitrary loop order $L$.
2. Nonperturbative fate of $\partial_\ell D$ and $\partial_\ell\gamma$ off $g_{\mathrm{nd}}=0$ (including re-running `arXiv:2608.05851`'s sharp-cutoff NPRG with $\partial_\ell D, \partial_\ell\gamma \neq 0$) and strong-coupling IR physics for $u_\infty < 1$ where $\lambda$ is relevant.
3. Full $d=2-\epsilon$ 2-loop/3-loop MS-bar computation of the $O(g_a^2)$ coefficients and higher orders in $\kappa_a$ ($O(\kappa_a^4)$, $O(\kappa_a g_a)$) on $g_{\mathrm{nd}}=0$.
4. Effects of topological defects and polarity-amplitude fluctuations beyond the spin-wave model.

**Reproducibility:** Run on 1 CPU core:
```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 python3 submission/PC-008150/verify_ward_and_rg.py
```
Expected exit code `0` (~60 s), producing [results_data.json](file://results_data.json) matching every numerical entry above.
