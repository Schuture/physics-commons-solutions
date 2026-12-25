# Leading Nonlinear and Gradient Terms in Quantum Generalized Hydrodynamics of the Repulsive Lieb–Liniger Gas

**Problem ID:** PC-014235  
**Scope:** Exact cubic Hamiltonian $\hat H^{(3)}[\Gamma_t]$ at order $O(\epsilon_f^3 \epsilon_g^0)$ for arbitrary $q \ge 1$ separated occupied rapidity intervals, arbitrary finite repulsion $c > 0$, and smoothly varying time-dependent zero-entropy backgrounds $\Gamma_t$; leading tree-level dynamical and equal-time three-point density correlations and static compressibility Ward identity; leading gradient/dispersive terms $O(\epsilon_f^2 \epsilon_g^2)$ in free fermions (arbitrary dispersion), strong-coupling $O(1/c)$ Lieb–Liniger ($q = 1, 2$), and weak-coupling $c \to 0$ Gross–Pitaevskii / Bogoliubov / Whitham regimes (including $q \to 0$ vs. $c \to 0$ non-commutativity).  
**Explicitly still open:** Closed-form finite-$c$ $2q \times 2q$ collective gradient matrix $\mathsf{G}^{ab}(c, \{\theta_c\})$ at intermediate $c$, general interacting background-gradient terms at $O(\epsilon_f^2 \epsilon_g^2)$ and $O(\epsilon_f^3 \epsilon_g^1)$, finite-$c$ $q \ge 2$ Bogoliubov/Whitham dispersion beyond $c \to 0$, exact analytic prefactor of the inner-edge $-C/c$ divergence of $\mathsf{B}^{222}, \mathsf{B}^{333}$ as $c \to 0$, and non-perturbative $O(\delta k^4)$ stabilization / loop corrections.

---

## 1. Setup, Conventions, and Exact TBA Preliminaries

We work in units $\hbar = m = 1$ (restoring $\hbar$ where helpful for gradient counting) for the repulsive 1D Lieb–Liniger Bose gas on a ring of length $L$ in a smooth external potential $V(x)$:
$$\hat H = \sum_{j=1}^N \left[-\frac{\hbar^2}{2}\partial_{x_j}^2 + V(x_j)\right] + \hbar \bar g \sum_{j<l} \delta(x_j - x_l), \qquad c = \frac{\bar g}{\hbar} > 0, \qquad \theta = \hbar \lambda.$$
The repulsive Bethe equations (verified explicitly against coordinate Bethe ansatz jump conditions $(\partial_{a+1}-\partial_a)\psi = c\psi$ for $N=2,3$) read
$$L\lambda_j + \sum_{l=1}^N \phi(\lambda_j - \lambda_l) = 2\pi I_j, \qquad \phi(x) = +2\arctan\!\left(\frac{x}{c}\right), \qquad \varphi(x) = \phi'(x) = +\frac{2c}{c^2+x^2} > 0.$$
*(Remark: Ref. [4] writes the opposite sign inside `eq:BetheEq`; the positive sign above matches both Tonks–Girardeau $c\to\infty$ and repulsive Gross–Pitaevskii $c\to 0^+$ as well as Refs. [1,5,6].)*

A zero-entropy state with $q \ge 1$ separated occupied rapidity intervals is specified by its local Fermi contour $\Gamma_t = \{\theta_1(x,t) < \theta_2(x,t) < \dots < \theta_{2q}(x,t)\}$, with occupied region
$$M = \bigcup_{i=1}^q [\theta_{2i-1}, \theta_{2i}], \qquad \sigma_a = (-1)^a \in \{-1, +1\} \quad (a = 1,\dots,2q).$$
For any smooth function $f(\theta)$, define the dressing operator $(1 - \hat T_M)^{-1}$ via
$$f^{\rm dr}(\theta) - \int_M \frac{d\theta'}{2\pi}\,\varphi(\theta - \theta')\,f^{\rm dr}(\theta') = f(\theta),$$
and the integral dressing $f^{\rm Dr}(\theta) = \int_0^\theta f^{\rm dr}(\theta')\,d\theta'$ (with the standard constant shift fixing $p(\theta) = \theta + \int_M \frac{d\theta'}{2\pi}\phi(\theta-\theta')\,1^{\rm dr}(\theta')$ and $\varepsilon(\theta) = \frac{1}{2}\theta^2 - \int_M d\theta'\,\theta'\,F(\theta'|\theta)$). At the Fermi points $\theta_a$:
- **Bethe momentum coordinates and particle-number shifts:** $k_a = p(\theta_a)$, $k^a = \sigma_a k_a$, $\delta N_a = \frac{L}{2\pi}\delta k^a$. The local density fluctuation is *linear* in $\delta\hat k^a$:
  $$\delta\hat\rho(x) = \frac{1}{2\pi}\sum_{a=1}^{2q} \delta\hat k^a(x).$$
- **Effective velocity:** $v_d^{\rm eff} = v^{\rm eff}(\theta_d) = \frac{\varepsilon'(\theta_d)}{p'(\theta_d)} = \frac{\mathrm{id}^{\rm dr}(\theta_d)}{1^{\rm dr}(\theta_d)}$.
- **Shift function and Eliëns–Caux symplectic matrix [5]:**
  $$F(\theta|\theta') = \frac{[\phi(\cdot - \theta')]^{\rm dr}(\theta)}{2\pi}, \qquad F_{da} := F(\theta_d|\theta_a), \qquad M_{ab} := \delta_{ab} - \sigma_b F_{ba}.$$
  Because $\varphi$ is symmetric and $\phi$ is odd, the shift function satisfies the standard bilinear identity $F + F^T = F^T \sigma F$ (with $\sigma = \mathrm{diag}(\sigma_1,\dots,\sigma_{2q})$), which implies exact symplecticity/pseudo-orthogonality:
  $$M \sigma M^T = \sigma, \qquad M^T \sigma M = \sigma, \qquad M^{-1} = \sigma M^T \sigma.$$
- **Dressed differential scattering kernel:**
  $$\mathcal{K}_{de} := \frac{\varphi^{\rm dr}(\theta_d, \theta_e)}{2\pi} = \mathcal{K}_{ed},$$
  where $\varphi^{\rm dr}(\theta,\theta') - \int_M \frac{du}{2\pi}\varphi(\theta-u)\varphi^{\rm dr}(u,\theta') = \varphi(\theta-\theta')$.
- **Canonical QGHD commutators and decoupled chiral currents [1]:**
  $$[\delta\hat k^a(x), \delta\hat k^b(y)] = -i\sigma_a 2\pi \delta_{ab} \delta'(x-y).$$
  Defining the linear frame rotation (at fixed background $\Gamma_t$)
  $$\delta\hat\alpha_d(x) := \sum_{a=1}^{2q} M_{ad}\,\delta\hat k^a(x) = \sigma_d 1^{\rm dr}(\theta_d)\,\delta\theta_d(x),$$
  the identity $M^T\sigma M = \sigma$ yields canonically decoupled chiral $U(1)$ currents:
  $$[\delta\hat\alpha_d(x), \delta\hat\alpha_e(y)] = -i\sigma_d 2\pi \delta_{de}\delta'(x-y), \qquad \delta\hat\rho(x) = \frac{1}{2\pi}\sum_{d=1}^{2q} 1^{\rm dr}(\theta_d)\,\delta\hat\alpha_d(x).$$
  Here we used the exact Jacobian $\frac{\partial k^a}{\partial \theta_d} = \sigma_a M_{ad}\,1^{\rm dr}(\theta_d)$ (since $M_{ad} = \delta_{ad} - \sigma_d F_{da}$ and $\partial_{\theta_d} p(\theta_a) = -\sigma_d F(\theta_d|\theta_a)\,1^{\rm dr}(\theta_d)$ by oddness of $\phi$ and symmetry of $\varphi^{\rm dr}$). Indeed, contracting $\delta\hat\rho = \frac{1}{2\pi}\sum_a \delta\hat k^a = \frac{1}{2\pi}\sum_d \sigma_d(1^{\rm dr}(\theta_d))^2\delta\theta_d = \frac{1}{2\pi}\sum_d 1^{\rm dr}(\theta_d)\,\delta\hat\alpha_d$ confirms the exact identity $\sum_a M_{ad}\sigma_a = \sigma_d\,1^{\rm dr}(\theta_d)$, equivalently $\sum_a [M^{-1}]_{da} = 1^{\rm dr}(\theta_d)$ (since $[M^{-1}]_{da} = \sigma_d M_{ad}\sigma_a$).

---

## 2. Exact TBA Derivative Identities

**Lemma 1 (Endpoint derivatives of dressed functions, $v^{\rm eff}$, $F$, and $M$).** For any background-independent smooth function $f(\theta)$ and any pair of Fermi points $d, e \in \{1,\dots,2q\}$ (while all intervals remain separated):
1. **Dressed function:**
   $$\frac{\partial [f^{\rm dr}(\theta_d)]}{\partial \theta_e} = \delta_{de}\,(f^{\rm dr})'(\theta_d) + \sigma_e \mathcal{K}_{de}\,f^{\rm dr}(\theta_e),$$
   where the spatial/rapidity derivative along the contour satisfies
   $$(f^{\rm dr})'(\theta_d) = (f')^{\rm dr}(\theta_d) - \sum_{m=1}^{2q} \sigma_m \mathcal{K}_{dm}\,f^{\rm dr}(\theta_m).$$
2. **Effective velocity:**
   $$\frac{\partial v_d^{\rm eff}}{\partial \theta_e} = \delta_{de}\,(v^{\rm eff})'(\theta_d) + \sigma_e \mathcal{K}_{de}\,\frac{1^{\rm dr}(\theta_e)}{1^{\rm dr}(\theta_d)}\,(v_e^{\rm eff} - v_d^{\rm eff}).$$
3. **Shift function:**
   $$\frac{\partial F_{da}}{\partial \theta_e} = \delta_{de}\sum_{m=1}^{2q} \mathcal{K}_{dm} M_{am} - \mathcal{K}_{de} M_{ae}.$$
4. **Eliëns–Caux matrix and symplectic connection:**
   $$\frac{\partial M_{ad}}{\partial \theta_e} = \sigma_d \mathcal{K}_{de} M_{ae} - \delta_{de}\,\sigma_d \sum_{m=1}^{2q} \mathcal{K}_{em} M_{am},$$
   $$\Lambda^{(e)}_{cd} := \big[M^{-1}\partial_{\theta_e} M\big]_{cd} = \sigma_d\!\left(\mathcal{K}_{de}\,\delta_{ce} - \mathcal{K}_{ec}\,\delta_{de}\right), \qquad \sigma \Lambda^{(e)} + (\Lambda^{(e)})^T \sigma = 0.$$

*Proof.*
1. Differentiate $(1 - \hat T_M)f^{\rm dr}(\theta) = f(\theta)$ with respect to $\theta_e$. Since $\partial_{\theta_e}\!\int_M \frac{du}{2\pi}\varphi(\theta-u)f^{\rm dr}(u) = \sigma_e \frac{\varphi(\theta-\theta_e)}{2\pi}f^{\rm dr}(\theta_e) + \hat T_M(\partial_{\theta_e} f^{\rm dr})(\theta)$, applying $(1-\hat T_M)^{-1}$ yields $\partial_{\theta_e}[f^{\rm dr}(\theta)] = \sigma_e \mathcal{K}(\theta,\theta_e)f^{\rm dr}(\theta_e)$. Adding the explicit endpoint term $\delta_{de}(f^{\rm dr})'(\theta_d)$ gives (1). Similarly, differentiating $(1-\hat T_M)f^{\rm dr}(\theta) = f(\theta)$ with respect to $\theta$ and integrating by parts gives $(1-\hat T_M)(f^{\rm dr})'(\theta) = f'(\theta) - \sum_m \sigma_m \frac{\varphi(\theta-\theta_m)}{2\pi}f^{\rm dr}(\theta_m)$, and applying $(1-\hat T_M)^{-1}$ gives the formula for $(f^{\rm dr})'(\theta_d)$.
2. Apply (1) to the quotient $v_d^{\rm eff} = \mathrm{id}^{\rm dr}(\theta_d)/1^{\rm dr}(\theta_d)$: the $\delta_{de}$ term is $(v^{\rm eff})'(\theta_d)$, and the $\sigma_e\mathcal{K}_{de}$ term is $\sigma_e\mathcal{K}_{de}\frac{\theta_e^{\rm dr} - v_d^{\rm eff} 1_e^{\rm dr}}{1_d^{\rm dr}} = \sigma_e\mathcal{K}_{de}\frac{1_e^{\rm dr}}{1_d^{\rm dr}}(v_e^{\rm eff} - v_d^{\rm eff})$.
3. Note that $F(\theta|\theta_a) = [\phi(\cdot-\theta_a)]^{\rm dr}(\theta)/(2\pi)$ satisfies
   $$\partial_\theta F(\theta|\theta_a) = \mathcal{K}(\theta,\theta_a) - \sum_m \sigma_m \mathcal{K}(\theta,\theta_m) F(\theta_m|\theta_a) = \sum_m \mathcal{K}(\theta,\theta_m) M_{am},$$
   because $\phi'(u) = \varphi(u)$. Meanwhile $\partial_{\theta_e} F(\theta|\theta_a)$ (for $e \ne a$) gives $\sigma_e \mathcal{K}(\theta,\theta_e) F(\theta_e|\theta_a)$, and for $e = a$ we get an extra $-\mathcal{K}(\theta,\theta_a)$ from $\partial_{\theta_a}\phi(u-\theta_a) = -\varphi(u-\theta_a)$; combining both yields $\partial_{\theta_e} F(\theta|\theta_a) = -\mathcal{K}(\theta,\theta_e) M_{ae}$. Evaluating at $\theta = \theta_d$ and adding $\delta_{de}\partial_\theta F(\theta|\theta_a)|_{\theta_d}$ gives (3).
4. Substitute (3) into $M_{ad} = \delta_{ad} - \sigma_d F_{da}$: $\partial_{\theta_e} M_{ad} = -\sigma_d \partial_{\theta_e} F_{da}$ gives the stated formula directly. Multiplying by $M^{-1} = \sigma M^T\sigma$ and using $\sum_a [M^{-1}]_{ca} M_{ae} = \delta_{ce}$ yields
   $$\Lambda^{(e)}_{cd} = \sigma_d\mathcal{K}_{de}\delta_{ce} - \delta_{de}\sigma_d \sum_m \mathcal{K}_{em}\delta_{cm} = \sigma_d(\mathcal{K}_{de}\delta_{ce} - \mathcal{K}_{ec}\delta_{de}).$$
   Since $\mathcal{K}_{de} = \mathcal{K}_{ed}$, $[\sigma\Lambda^{(e)}]_{cd} = \sigma_c\sigma_d(\mathcal{K}_{de}\delta_{ce} - \mathcal{K}_{ec}\delta_{de})$ is manifestly antisymmetric in $(c,d)$. $\square$

*(Remark on numerical verification: Check 1 in `results.json` verifies $F + F^T = F^T\sigma F$ to $2.1\times 10^{-16}$, $M\sigma M^T = \sigma$ to $3.1\times 10^{-16}$, $\partial_{\theta_e} M_{ad}$ and $\partial_{\theta_e} v_d^{\rm eff}$ against central finite differences to $\le 1.0\times 10^{-10}$, and $\Lambda^{(e)}$ to $\le 1.2\times 10^{-15}$ for asymmetric $q=2$ ($c=0.2, 1.0, 5.0$) and $q=3$ ($c=1.2$).)*

---

## 3. Main Theorem: Exact Cubic QGHD Hamiltonian $\hat H^{(3)}[\Gamma_t]$

In a homogeneous reference state $\Gamma$, the exact energy density is $\mathcal{E}(\{k^a\}) = \int_M \frac{d\theta}{2\pi}\frac{\theta^2}{2} 1^{\rm dr}(\theta)$, with first derivative $\frac{\partial\mathcal{E}}{\partial k^a} = \frac{1}{2\pi}\varepsilon_a$ and exact second derivative (Eliëns–Caux [5], Ruggiero–Calabrese–Doyon–Dubail [1]):
$$\mathsf{A}^{ab} := 2\pi\frac{\partial^2\mathcal{E}}{\partial k^a \partial k^b} = \frac{\partial\varepsilon_a}{\partial k^b} = \sum_{d=1}^{2q} \sigma_d v_d^{\rm eff} M_{ad} M_{bd}.$$
We define the cubic tensor
$$\mathsf{B}^{abc} := 2\pi\frac{\partial^3\mathcal{E}}{\partial k^a \partial k^b \partial k^c} = \frac{\partial \mathsf{A}^{ab}}{\partial k^c}.$$

**Theorem 1 (Exact cubic QGHD Hamiltonian for arbitrary $q \ge 1$ separated intervals).** For the repulsive Lieb–Liniger gas ($c > 0$) in any smoothly varying, time-dependent zero-entropy state $\Gamma_t = \{\theta_1(x,t) < \dots < \theta_{2q}(x,t)\}$ with separated intervals in a smooth external potential $V(x)$, the leading nonlinear term $O(\epsilon_f^3 \epsilon_g^0)$ beyond the quadratic QGHD Hamiltonian $\hat H^{(2)}[\Gamma_t]$ is
$$\hat H[\Gamma_t] = \hat H^{(2)}[\Gamma_t] + \hat H^{(3)}[\Gamma_t] + O(\epsilon_f^4, \epsilon_f^2\epsilon_g^2, \epsilon_f^3\epsilon_g),$$
$$\hat H^{(2)}[\Gamma_t] = \frac{\hbar}{4\pi}\int dx \sum_{a,b=1}^{2q} \mathsf{A}^{ab}(x,t)\,:\!\delta\hat k^a(x)\,\delta\hat k^b(x)\!:,$$
$$\hat H^{(3)}[\Gamma_t] = \frac{\hbar^2}{12\pi}\int dx \sum_{a,b,c=1}^{2q} \mathsf{B}^{abc}(x,t)\,:\!\delta\hat k^a(x)\,\delta\hat k^b(x)\,\delta\hat k^c(x)\!:,$$
where the fully $S_3$-symmetric tensor $\mathsf{B}^{abc}$ is given explicitly by
$$\mathsf{B}^{abc} = \sum_{d=1}^{2q} \frac{(v^{\rm eff})'(\theta_d)}{1^{\rm dr}(\theta_d)}\,M_{ad}M_{bd}M_{cd} + \sum_{\substack{d,e=1 \\ d\neq e}}^{2q} \frac{\sigma_d\,\varphi^{\rm dr}(\theta_d,\theta_e)}{2\pi\,1^{\rm dr}(\theta_d)}\,(v_e^{\rm eff} - v_d^{\rm eff})\left(M_{ad}M_{bd}M_{ce} + M_{ad}M_{cd}M_{be} + M_{bd}M_{cd}M_{ae}\right).$$
Equivalently, in the local canonical decoupled chiral current basis $\delta\hat\alpha_d = \sum_a M_{ad}\,\delta\hat k^a$ (at fixed $\Gamma_t$):
$$\hat H^{(3)}[\Gamma_t] = \frac{\hbar^2}{12\pi}\int dx \left[\sum_{d=1}^{2q} \frac{1}{m_d^*}:\!(\delta\hat\alpha_d)^3\!: + 3\sum_{\substack{d,e=1 \\ d\neq e}}^{2q} g_{de}:\!(\delta\hat\alpha_d)^2\delta\hat\alpha_e\!:\right],$$
with microscopic coefficients
$$\frac{1}{m_d^*} := \frac{(v^{\rm eff})'(\theta_d)}{1^{\rm dr}(\theta_d)} = \left.\frac{\partial v^{\rm eff}}{\partial p}\right|_{\theta_d}, \qquad g_{de} := \frac{\sigma_d\,\varphi^{\rm dr}(\theta_d,\theta_e)}{2\pi\,1^{\rm dr}(\theta_d)}\,(v_e^{\rm eff} - v_d^{\rm eff}) \quad (d \neq e).$$
In particular, **every triple-distinct coupling vanishes identically**: $\mathsf{C}_{def} = 0$ for all pairwise distinct $d,e,f \in \{1,\dots,2q\}$ and every $q \ge 2$.

*Proof.* Differentiate $\mathsf{A}^{ab} = \sum_d \sigma_d v_d^{\rm eff} M_{ad} M_{bd}$ with respect to $\theta_e$ using Lemma 1 (2) and (4). First, write $\partial_{\theta_e}\mathsf{A} = M\big[\mathrm{diag}(\sigma\,\partial_{\theta_e} v^{\rm eff}) + \Lambda^{(e)}\mathrm{diag}(\sigma v^{\rm eff}) + \mathrm{diag}(\sigma v^{\rm eff})(\Lambda^{(e)})^T\big] M^T$. Using $\Lambda^{(e)}_{cd} = \sigma_d(\mathcal{K}_{de}\delta_{ce} - \mathcal{K}_{ec}\delta_{de})$ and $\sigma_d^2 = 1$, compute the matrix $X^{(e)} := \Lambda^{(e)}\mathrm{diag}(\sigma v^{\rm eff}) + \mathrm{diag}(\sigma v^{\rm eff})(\Lambda^{(e)})^T$:
$$X^{(e)}_{cd} = \left(\mathcal{K}_{de}\delta_{ce} - \mathcal{K}_{ec}\delta_{de}\right) v_d^{\rm eff} + \left(\mathcal{K}_{ce}\delta_{de} - \mathcal{K}_{ed}\delta_{ce}\right) v_c^{\rm eff} = \mathcal{K}_{de}\delta_{ce}(v_d^{\rm eff}-v_e^{\rm eff}) + \mathcal{K}_{ce}\delta_{de}(v_c^{\rm eff}-v_e^{\rm eff}).$$
Adding $\delta_{cd}\,\sigma_c\partial_{\theta_e} v_c^{\rm eff} = \delta_{cd}\delta_{ce}\sigma_e(v^{\rm eff})'(\theta_e) + \delta_{cd}\mathcal{K}_{ce}\frac{1_e^{\rm dr}}{1_c^{\rm dr}}(v_e^{\rm eff}-v_c^{\rm eff})$ gives:
$$\left[\mathrm{diag}(\sigma\,\partial_{\theta_e} v^{\rm eff}) + X^{(e)}\right]_{cd} = \delta_{cd}\delta_{ce}\,\sigma_e (v^{\rm eff})'(\theta_e) + \delta_{cd}\mathcal{K}_{ce}\frac{1_e^{\rm dr}}{1_c^{\rm dr}}(v_e^{\rm eff}-v_c^{\rm eff}) + \delta_{ce}\mathcal{K}_{de}(v_d^{\rm eff}-v_e^{\rm eff}) + \delta_{de}\mathcal{K}_{ce}(v_c^{\rm eff}-v_e^{\rm eff}).$$
Now invert the Jacobian $J_{ae} := \frac{\partial k^a}{\partial\theta_e} = \sigma_a M_{ae}\,1_e^{\rm dr}$. Using $M\sigma M^T = \sigma$ and $\sigma_a^2 = 1$, we have
$$\sum_{e=1}^{2q} J_{ae}\,\frac{\sigma_e M_{ce}}{1_e^{\rm dr}} = \sigma_a \sum_{e=1}^{2q} M_{ae}\sigma_e M_{ce} = \sigma_a [M\sigma M^T]_{ac} = \sigma_a^2\delta_{ac} = \delta_{ac},$$
so $\frac{\partial\theta_e}{\partial k^c} = [J^{-1}]_{ec} = \frac{\sigma_e M_{ce}}{1_e^{\rm dr}}$. Applying $\sum_e \frac{\sigma_e M_{ce}}{1_e^{\rm dr}}$ to $\partial_{\theta_e}\mathsf{A}^{ab}$ gives:
- From $\delta_{cd}\delta_{ce}\sigma_e(v^{\rm eff})'(\theta_e)$: $\sum_e \frac{\sigma_e^2 (v^{\rm eff})'(\theta_e)}{1_e^{\rm dr}} M_{ae}M_{be}M_{ce} = \sum_d \frac{(v^{\rm eff})'(\theta_d)}{1_d^{\rm dr}} M_{ad}M_{bd}M_{cd}$.
- From $\delta_{cd}\mathcal{K}_{ce}\frac{1_e^{\rm dr}}{1_c^{\rm dr}}(v_e^{\rm eff}-v_c^{\rm eff})$: note that $\partial_{\theta_e} v_d^{\rm eff}$ carries the prefactor $\sigma_d\sigma_e$ (from $\mathrm{diag}(\sigma\,\partial_{\theta_e} v^{\rm eff})$), so multiplying by $\frac{\sigma_e}{1_e^{\rm dr}}$ cancels $\sigma_e^2=1$ and $1_e^{\rm dr}$, yielding $\sum_{d\neq e} \frac{\sigma_d\mathcal{K}_{de}}{1_d^{\rm dr}}(v_e^{\rm eff}-v_d^{\rm eff})\,M_{ad}M_{bd}M_{ce}$.
- From $X^{(e)}_{cd} = \mathcal{K}_{de}\delta_{ce}(v_d^{\rm eff}-v_e^{\rm eff}) + \mathcal{K}_{ce}\delta_{de}(v_c^{\rm eff}-v_e^{\rm eff})$: multiplying by $\frac{\sigma_e M_{ce}}{1_e^{\rm dr}}$ and relabelling $d \leftrightarrow e$ gives $\sum_{d\neq e} \frac{\sigma_d\mathcal{K}_{de}}{1_d^{\rm dr}}(v_e^{\rm eff}-v_d^{\rm eff})\,(M_{ad}M_{cd}M_{be} + M_{bd}M_{cd}M_{ae})$.

Summing all contributions yields the exact $S_3$-symmetric formula for $\mathsf{B}^{abc}$:
$$\mathsf{B}^{abc} = \sum_{d=1}^{2q} \frac{1}{m_d^*} M_{ad}M_{bd}M_{cd} + \sum_{d\neq e} g_{de}\left(M_{ad}M_{bd}M_{ce} + M_{ad}M_{cd}M_{be} + M_{bd}M_{cd}M_{ae}\right).$$
The term $M_{ad}M_{be}M_{cf}$ with $d,e,f$ pairwise distinct never appears because $\mathcal{K}_{de}$ in Lemma 1(2)–(4) only couples at most two distinct indices at a time. $\square$

*(Remark: Check 1 in `results.json` verifies $\mathsf{B}^{abc}$ against central FD of $\mathsf{A}^{ab}$ to $\le 6.1\times 10^{-10}$, against 3rd central FD of $\mathcal{E}(\{k^a\})$ to $\le 6.3\times 10^{-6}$, full $S_3$ symmetry to $\le 7.8\times 10^{-16}$, and $\max_{d<e<f}|\mathsf{C}_{def}| = 0.0$ for both $q=2$ and $q=3$.)*

### 3.1 Quantum Ordering, Commutation Relations, Anomalies, and Time-Dependent Backgrounds
1. **Self-adjointness and absence of cubic anomalies:** Write $\delta\hat\alpha_d(x) = \delta\hat\alpha_d^+(x) + \delta\hat\alpha_d^-(x)$ split into positive/negative momentum modes (with $\delta\hat\alpha_d^-$ annihilating $|\mathrm{SFS}\rangle$). Chiral normal ordering $:\!\delta\hat\alpha_d\delta\hat\alpha_e\delta\hat\alpha_f\!:$ puts all creators to the left of all annihilators (since distinct chiral fields commute, $[\delta\hat\alpha_d(x),\delta\hat\alpha_e(y)]=0$ for $d\neq e$, the ordering acts separately on each index). Because each mode is linear in $\hat a_{d,m}$, $:\!(\delta\hat\alpha_d)^3\!:$ is manifestly Hermitian, and the commutator with $\delta\hat\alpha_f(x)$ produces the exact normal-ordered inviscid-Burgers / coupled chiral flux equation without anomalous double-contraction terms:
   $$[\delta\hat\alpha_f(x), \hat H^{(3)}] = -\frac{i\hbar^2}{2}\sigma_f \partial_x\!\left[\frac{1}{m_f^*}:\!(\delta\hat\alpha_f)^2\!: + 2\sum_{e\neq f} g_{fe}:\!\delta\hat\alpha_f\delta\hat\alpha_e\!: + \sum_{e\neq f} g_{ef}:\!(\delta\hat\alpha_e)^2\!:\right].$$
   In fact, for any smooth profile $f(x)$ and any $d$, $:(\delta\hat\alpha_d(x))^3:$ differs from Weyl/point-split ordering only by a UV-regulated constant times $\delta\hat\alpha_d(x)$ (a shift of chemical potentials $\varepsilon_a$), and similarly converting between $\alpha$-normal ordering and $k$-normal ordering shifts $\hat H^{(3)}$ only by a linear term $\sum_d c_d\,\delta\hat\alpha_d(x)$ (absorbed into the background chemical potentials / Fermi velocities).
2. **Exact zero-mode and momentum conservation:** Because $\int dx\,:\!(\delta\hat\alpha_d)^3\!:$ commutes with every zero mode $\hat N_f = \frac{1}{2\pi}\int dx\,\delta\hat k^f(x)$ (up to boundary terms on a ring), all $2q$ interval particle numbers are preserved by $\hat H^{(3)}$. In a uniform state ($\partial_x \Gamma = 0$), $\hat H^{(3)}$ commutes with the quadratic momentum operator $\hat P^{(2)} = \frac{\hbar}{4\pi}\int dx\sum_a \sigma_a :(\delta\hat k^a)^2: = \frac{\hbar}{4\pi}\int dx\sum_d \sigma_d :(\delta\hat\alpha_d)^2:$ (verified directly: $[\delta\hat\alpha_d(x), \hat P^{(2)}] = -i\hbar\partial_x\delta\hat\alpha_d(x)$, hence $[\hat P^{(2)}, \delta\hat\alpha_d(x)] = +i\hbar\partial_x\delta\hat\alpha_d(x)$, so $[\hat P^{(2)}, \hat H^{(3)}] = +i\hbar\int dx\,\partial_x\hat h^{(3)}(x) = 0$).
3. **Time-dependent inhomogeneous background $\Gamma_t$ in potential $V(x)$:** In the $\delta\hat k^a(x)$ basis, the canonical commutation relation $[\delta\hat k^a(x),\delta\hat k^b(y)] = -i\sigma_a 2\pi\delta_{ab}\delta'(x-y)$ is **independent of $(x,t)$ and of $\Gamma_t$**, and the Euler GHD equation $\partial_t k_a + \partial_x\varepsilon_a = 0$ (including $-\partial_x V(x)$ inside $\varepsilon_a$) cancels the linear term in $\hat H$ identically [1]. Consequently, **no extra $O(\epsilon_f^3\epsilon_g^0)$ derivative term arises in the $\delta\hat k^a$ basis**; all spacetime variation of $\Gamma_t$ enters purely parametrically through $\mathsf{B}^{abc}(\Gamma_t(x))$. By contrast, switching to the local canonical frame $\delta\hat\alpha_d(x,t) = \sum_a M_{ad}(x,t)\delta\hat k^a(x)$ introduces the symplectic connection $\Lambda^{(e)}_{cd} = [M^{-1}\partial_{\theta_e}M]_{cd}$ from Lemma 1(4):
   $$i\hbar\,\partial_t\delta\hat\alpha_d = [\delta\hat\alpha_d, \hat H^{(2)} + \hat H^{(3)}] + i\hbar\sum_{c,e} \Lambda^{(e)}_{cd}(\partial_t\theta_e)\,\delta\hat\alpha_c,$$
   and spatial derivatives act as $\partial_x\delta\hat\alpha_d \to \partial_x\delta\hat\alpha_d - \sum_{c,e}\Lambda^{(e)}_{cd}(\partial_x\theta_e)\delta\hat\alpha_c$ (which contributes at $O(\epsilon_f^2\epsilon_g)$, not $O(\epsilon_f^3\epsilon_g^0)$).
4. **Canonical basis vs. nonlinear density dressing:** In the $\delta\hat k^a$ basis, $\delta\hat\rho(x) = \frac{1}{2\pi}\sum_a \delta\hat k^a(x)$ is strictly linear, and transforming via the *fixed-background* matrix $M(\Gamma_t)$ keeps $\delta\hat\rho(x) = \frac{1}{2\pi}\sum_d 1^{\rm dr}(\theta_d)\,\delta\hat\alpha_d(x)$ strictly linear. (By contrast, finite-size Bethe eigenstates follow the nonlinear Fermi contour $\theta_d(\{\alpha\})$; as shown in Section 5.3, this produces the exact $O(q_0)$ diagonal shift $m_1(2m_2+m_1)q_0\sigma_d 1_d^{\rm dr}\partial_{\theta_d}1_d^{\rm dr}$ in the 1ph-projected three-point matrix element $S_3^{\rm diag}$.)

### 3.2 Specializations: Tonks–Girardeau ($c\to\infty$) and Single Sea ($q=1$)
- **Tonks–Girardeau ($c\to\infty$):** $\varphi^{\rm dr} \to 0$, $1^{\rm dr} \to 1$, $M \to I$, $v_d^{\rm eff} \to k_d$, $(v^{\rm eff})'(\theta_d) \to 1$, hence $1/m_d^* \to 1$, $g_{de} \to 0$, and $\mathsf{B}^{abc} \to \delta_{ab}\delta_{bc}$:
  $$\hat H^{(3)}_{\rm TG} = \frac{\hbar^2}{12\pi}\int dx \sum_{a=1}^{2q} :(\delta\hat k^a)^3:,$$
  reproducing the exact free-fermion cubic kinetic energy $\int\frac{dk}{2\pi}\frac{k^3}{6}\big|_{k_a}^{k_a+\delta k^a}$ and the inviscid Burgers equation $\partial_t\delta\hat k_a + \partial_x(k_a\delta\hat k_a + \frac{1}{2}:(\delta\hat k_a)^2:) = 0$.
- **Single Fermi sea ($q=1$, $M=[-\theta_F,\theta_F]$):** By parity, $1^{\rm dr}(\pm\theta_F) = \sqrt{K}$ (Luttinger parameter $K$), $v_2^{\rm eff} = -v_1^{\rm eff} = v_s$, $M_{11}=M_{22}=\frac{1}{2}(K^{-1/2}+K^{1/2})$, $M_{12}=M_{21}=\frac{1}{2}(K^{-1/2}-K^{1/2})$, and $g_{12}=g_{21}=-\frac{2v_s}{\sqrt{K}}\mathcal{K}_{12}$. Galilean invariance gives the exact identity
  $$(v^{\rm eff})'(\theta_F) + \frac{v_s}{\pi}\varphi^{\rm dr}(\theta_F,-\theta_F) = 1 \iff g_{12} = g_{21} = \frac{1}{m^*} - \frac{1}{\sqrt{K}},$$
  where $1/m^* = (v^{\rm eff})'(\theta_F)/\sqrt{K}$ is the exact Imambekov–Glazman effective mass (verified numerically to $1.1\times 10^{-16}$ in Check 1). The cubic energy density reduces identically to $\mathcal{E}^{(3)} = \frac{1}{2}\delta n\,(\delta u)^2 + \frac{1}{6}\frac{\partial^3\mathcal{E}}{\partial n^3}(\delta n)^3$ with
  $$\frac{\partial^3\mathcal{E}}{\partial n^3} = \frac{\pi^2}{2}\sum_{a,b,c}\mathsf{B}^{abc} = \frac{\pi^2}{K^{3/2}}\left(\frac{1}{m^*} + 3g_{12}\right).$$
  As $c\to 0$ (Gross–Pitaevskii limit), $\frac{\sqrt{K}}{m^*} \to \frac{3}{4}$, giving $\frac{\partial^3\mathcal{E}}{\partial n^3} \to 0$, $\mathsf{B}^{111}=\mathsf{B}^{222}\to +\frac{3}{4}$, and $\mathsf{B}^{112}=\mathsf{B}^{122}\to -\frac{1}{4}$.

---

## 4. Leading Corrections to Density Correlations and Compressibility Ward Identity

From $\hat H^{(2)} + \hat H^{(3)}$ in the canonical basis ($\delta\hat\rho(x) = \frac{1}{2\pi}\sum_d 1_d^{\rm dr}\delta\hat\alpha_d(x)$), the unperturbed time-ordered chiral propagator is ($\hbar=1$)
$$G_d^F(q,\omega) = \int dx\,dt\,e^{-i(qx-\omega t)}\langle\mathrm{SFS}|\mathcal{T}\,\delta\hat\alpha_d(x,t)\,\delta\hat\alpha_d(0,0)|\mathrm{SFS}\rangle = \frac{2\pi i\,\sigma_d q}{\omega - v_d^{\rm eff} q + i0^+\sigma_d q}.$$
*(For a non-equilibrium split Fermi sea with $q \ge 2$, the $i0^+\sigma_d q$ prescription reflects the exact annihilation/creation ordering $\hat\alpha_{d,q}|\mathrm{SFS}\rangle = 0$ for $\sigma_d q > 0$, independent of the sign of $v_d^{\rm eff}$.)*

1. **Tree-level dynamical three-point density correlator** ($q_1+q_2+q_3 = 0$, $\omega_1+\omega_2+\omega_3 = 0$):
   $$G_{3,\rho}^F(q_1,\omega_1; q_2,\omega_2) = -\frac{\hbar}{2\pi}\sum_{d_1,d_2,d_3=1}^{2q} 1_{d_1}^{\rm dr} 1_{d_2}^{\rm dr} 1_{d_3}^{\rm dr}\,\mathsf{C}_{d_1 d_2 d_3}\prod_{j=1}^3 \frac{\sigma_{d_j} q_j}{\omega_j - v_{d_j}^{\rm eff} q_j + i0^+\sigma_{d_j} q_j},$$
   where $\mathsf{C}_{ddd} = 1/m_d^*$, $\mathsf{C}_{dde}=\mathsf{C}_{ded}=\mathsf{C}_{edd} = g_{de}$ ($d\neq e$), and $\mathsf{C}_{def}=0$ for distinct $d,e,f$.
2. **Equal-time connected three-point structure factor:** For $q_1, q_2 > 0$, $q_3 = -(q_1+q_2) < 0$ (and symmetrically for all sign sectors since $[\hat\rho(x),\hat\rho(y)]=0$), every diagonal term $1/m_d^*$ and every same-chirality term $g_{de}$ ($\sigma_d=\sigma_e$) vanishes, while for every opposite-chirality pair ($\sigma_d\sigma_e=-1$) the velocity difference $(v_e^{\rm eff}-v_d^{\rm eff})$ in $g_{de}$ cancels the energy denominator $(v_e^{\rm eff}-v_d^{\rm eff})|q_3|$ **identically**:
   $$S_3(q_1,q_2) := \frac{1}{L}\langle\mathrm{SFS}|(L\hat\rho_{-q_1})(L\hat\rho_{-q_2})(L\hat\rho_{q_1+q_2})|\mathrm{SFS}\rangle = \frac{q_1 q_2}{\pi}\sum_{\substack{d < e \\ \sigma_d\sigma_e = -1}} 1_d^{\rm dr}\,1_e^{\rm dr}\,\mathcal{K}_{de}.$$
   - Checked against exact Fock-space diagonalization for both symmetric $q=1$ ($S_3/(m_1 m_2) = -1.00000001\,g_{12}$ at $q_0=v_s=\sqrt{K}=1$; $1/m^*$ term gives $0.00000000$) and asymmetric 2-branch ($v_1=-1.7, v_2=1.1, p_1=1.3, p_2=0.9$, ratio $+1.000000$ on all 6 cases for $g_{12}$ and $g_{21}$ independently).
   - At $c\to\infty$ (TG): $S_3 = 0$ (exact free fermions); at $O(1/c)$: $S_3(q_1,q_2) = \frac{q^2}{\pi^2 c}q_1 q_2$ (where $q$ denotes the number of occupied intervals, distinct from the momenta $q_1, q_2$).
   - At $c\to 0$ (GPE, $q=1$): $\mathcal{K}_{12} \to \frac{1}{8v_s}$, giving $S_3^{\rm GPE}(q_1,q_2) = +\frac{1}{8c}q_1 q_2$ — verified independently by exact Bogoliubov Fock-space diagonalization of $\hat H = \int[\frac{1}{2}(\rho+\delta\rho)(\partial_x\phi)^2 + \frac{c}{2}(\delta\rho)^2]$, which gave $S_3/(m_1 m_2) = +0.12500000 = +1/8$ at $c=\rho=1$.
   - *(Note for $q \ge 2$:* because opposite-chirality pairs can have $v_d^{\rm eff} < v_e^{\rm eff}$ — e.g. edges $2,3$ in our benchmark $q=2$ state — $|\mathrm{SFS}\rangle$ is a stationary saddle of $\hat H$ rather than the global ground state; the factor $(v_e^{\rm eff}-v_d^{\rm eff})$ still cancels in the exact same way, leaving $S_3(q_1,q_2)$ smooth even near a velocity crossing.)
3. **Static compressibility Ward identity ($q=1$):** Taking $\omega_j = 0$ in the Euclidean/static counterpart of $G_{3,\rho}^F$ yields
   $$\chi_3(0,0) = -\frac{1}{2\pi}\sum_{d,e,f} \mathsf{C}_{def}\prod_{j=1}^3 \frac{\sigma_{d_j} 1_{d_j}^{\rm dr}}{v_{d_j}^{\rm eff}} = -\frac{K^{3/2}}{\pi v_s^3}\left(\frac{1}{m^*} + 3g_{12}\right) = -\frac{\partial^3\mathcal{E}/\partial n^3}{(\partial^2\mathcal{E}/\partial n^2)^3} = \frac{\partial^2 n}{\partial \mu^2}.$$
   Verified to 7 digits at $c=100$ and 5–6 digits at $c=0.2$ (relative error $7.1\times 10^{-6}$) against finite differences of $\mu(n)$ in Check 1b (`results.json`, reproduced in Table 1b below).

---

## 5. Exact Finite-$N$ Bethe Ansatz and Slavnov Matrix-Element Verification

All computations below are produced by `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-014235/reproduce_all.py` (62.48 s total runtime on 1 CPU core, output in `submission/PC-014235/results.json`).

### 5.1 TBA Identities, $\mathsf{B}^{abc}$ Consistency, and $q=1$ Static Ward Identity (Check 1)

**Table 1a:** Verification of exact TBA identities and $\mathsf{B}^{abc}$ against central finite differences of $\mathsf{A}^{ab}$ (`err_BA`, step $h_k=10^{-4}$) and 3rd central finite differences of $\mathcal{E}(\{k^a\})$ (`err_BE`, step $h_3=10^{-3}$).

| Case | $q$ | $c$ | `err_F` | `err_M` | `err_S3` | `err_dM` | `err_dv` | `err_Lam` | `err_BA` | `err_BE` | $\max_{d<e<f}\lvert\mathsf{C}_{def}\rvert$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `q2_c1.0` | 2 | 1.0 | `2.1e-16` | `3.1e-16` | `2.2e-16` | `3.2e-11` | `5.6e-11` | `1.1e-16` | `1.8e-10` | `6.3e-06` | `0.0e+00` |
| `q2_c0.2` | 2 | 0.2 | `3.7e-15` | `3.6e-15` | `7.8e-16` | `1.0e-10` | `1.0e-10` | `1.2e-15` | `6.1e-10` | `5.8e-06` | `0.0e+00` |
| `q2_c5.0` | 2 | 5.0 | `5.6e-17` | `2.2e-16` | `1.1e-16` | `6.6e-12` | `5.0e-11` | `2.8e-17` | `6.5e-11` | `1.9e-06` | `0.0e+00` |
| `q3_c1.2` | 3 | 1.2 | `5.3e-16` | `5.6e-16` | `4.4e-16` | `1.8e-11` | `6.3e-11` | `1.1e-16` | `2.5e-10` | `6.3e-06` | `0.0e+00` |

**Table 1b:** $q=1$ ($\rho=1.0$) Galilean identity, static compressibility Ward identity, and equal-time $S_3(q_1,q_2)/(q_1 q_2)$ approaching $1/(8c)$ as $c\to 0$.

| $c$ | `galilean_err` | $\mathcal{E}''$ (TBA / FD) | $\mathcal{E}'''$ ($\mathsf{B}$ / $\alpha$ / FD) | $\chi_3(0,0)$ | $\mathsf{B}^{111}$ | $\mathsf{B}^{112}$ | $S_3^{\rm eq}/(q_1 q_2)$ | $1/(8c)$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 100.0 | `0.0e+00` | `9.11889144` / `9.11889144` | `8.40633507` / `8.40633507` / `8.40633492` | `-0.011086` | `+0.962935` | `-0.037065` | `0.001071` | `0.001250` |
| 5.0 | `0.0e+00` | `3.22426199` / `3.22426198` | `0.88860296` / `0.88860296` / `0.88860297` | `-0.026510` | `+0.772509` | `-0.227491` | `0.028084` | `0.025000` |
| 1.0 | `0.0e+00` | `0.84103055` / `0.84103055` | `0.07931662` / `0.07931662` / `0.07931655` | `-0.133330` | `+0.752009` | `-0.247991` | `0.134610` | `0.125000` |
| 0.2 | `1.1e-16` | `0.18576827` / `0.18576827` | `0.00711239` / `0.00711239` / `0.00711234` | `-1.109425` | `+0.750180` | `-0.249820` | `0.647119` | `0.625000` |

### 5.2 Exact Coordinate Bethe Ansatz Check of Slavnov Form Factor & Finite-$N$ $q=2$ Convergence (Checks 2–3)

We implement the exact Slavnov determinant density form factor $\langle\boldsymbol{\mu}|\hat\rho(0)|\boldsymbol{\lambda}\rangle$ from Ref. [6] (Sec. 2, Gaudin norm `\label{norm}` and density form factor `\label{ff}`), evaluated in log-space for numerical stability at large $N$, and validate its exact normalization directly against numerical integration of the coordinate Bethe ansatz wavefunctions for $N=2$ and $N=3$ (both 1ph and 2ph excitations).

**Table 2:** Exact coordinate Bethe ansatz vs. Slavnov determinant density form factor $|\langle\boldsymbol{\mu}|\hat\rho(0)|\boldsymbol{\lambda}\rangle|$ (from `results.json`).

| $N$ | $L$ | $c$ | $\mathbf{I}_1 \to \mathbf{I}_2$ | CBA integral | Slavnov det | Ratio |
|---:|---:|---:|---|---:|---:|---:|
| 2 | 4.0 | 2.0 | `[-0.5, 0.5] -> [-0.5, 1.5]` | `0.3065621006` | `0.3065621006` | `1.0000000000` |
| 2 | 4.0 | 0.7 | `[-0.5, 0.5] -> [-1.5, 2.5]` | `0.0045860531` | `0.0045860531` | `1.0000000000` |
| 3 | 5.0 | 2.0 | `[-1.0, 0.0, 1.0] -> [-1.0, 0.0, 2.0]` | `0.2666523287` | `0.2666523287` | `1.0000000000` |
| 3 | 5.0 | 0.8 | `[-1.0, 0.0, 1.0] -> [-2.0, 0.0, 3.0]` | `0.0061097324` | `0.0061097324` | `1.0000000000` |

Next we test an asymmetric $q=2$ split Fermi sea at $c=1.0$, $\rho=1.0$, $k_a = (-2.0, -0.8, 0.4, 1.2)\pi$ ($N_1 = 3N/5$, $N_2 = 2N/5$, $L=N$), with TBA parameters:
- $\theta_a = [-4.329191, -2.342254, 0.178599, 1.655340]$,
- $1^{\rm dr}(\theta_a) = [1.691458, 1.739267, 1.626098, 1.574857]$,
- $v_a^{\rm eff} = [-3.858477, -2.469356, 0.111992, 1.213632]$,
- $1/m_a^* = [0.471582, 0.473178, 0.520383, 0.519741]$.

**Table 3a:** Exact finite-$N$ 3rd central finite difference of $\mathcal{E}(k)$ minus the TBA prediction $\frac{1}{2\pi}\sum_{a,b,c}\mathsf{B}^{abc} v_a v_b v_c$ across $N = 20, 40, 80, 160, 320, 640$ (showing clean $O(1/N^2)$ convergence and exact Galilean boost cancellation; $N=640$ is an extra size beyond $N=320$). Odd-sum directions use step $2 q_0$ to preserve $N$-parity identically.

| $N$ | `v=(1,0,0,0)` (pred `+0.12015704`) | `v=(0,1,0,0)` (pred `+0.10475798`) | `v=(0,1,1,0)` (pred `+0.79590125`) | `boost(1,-1,1,-1)` (pred `0`) | `v=(0,1,-1,0)` (pred `-0.00076353`) |
|---:|---:|---:|---:|---:|---:|
| 20 | `+1.21e-05` | `-1.04e-03` | `-1.29e-02` | `+1.45e-14` | `-2.77e-06` |
| 40 | `+2.95e-06` | `-2.62e-04` | `-3.23e-03` | `+1.72e-12` | `-7.09e-07` |
| 80 | `+7.33e-07` | `-6.56e-05` | `-8.06e-04` | `-4.58e-13` | `-1.78e-07` |
| 160 | `+1.83e-07` | `-1.64e-05` | `-2.02e-04` | `-3.67e-12` | `-4.46e-08` |
| 320 | `+4.57e-08` | `-4.10e-06` | `-5.04e-05` | `-8.80e-11` | `-1.11e-08` |
| 640 | `+1.15e-08` | `-1.02e-06` | `-1.26e-05` | `-4.69e-10` | `-2.29e-09` |

**Table 3b:** Exact Slavnov 1ph density form factor $L|\langle p_a, h_a|\hat\rho(0)|\mathrm{SFS}\rangle| - 1^{\rm dr}(\theta_a)$ at all four Fermi edges ($q=2$, $c=1.0$), showing exact $O(1/N^2)$ convergence to $1^{\rm dr}(\theta_a)$.

| $N$ | Edge $a=1$ | Edge $a=2$ | Edge $a=3$ | Edge $a=4$ |
|---:|---:|---:|---:|---:|
| 20 | `-1.73e-02` | `-1.74e-02` | `-2.31e-02` | `-2.32e-02` |
| 40 | `-4.66e-03` | `-4.73e-03` | `-6.35e-03` | `-6.34e-03` |
| 80 | `-1.24e-03` | `-1.27e-03` | `-1.71e-03` | `-1.70e-03` |
| 160 | `-3.27e-04` | `-3.38e-04` | `-4.60e-04` | `-4.53e-04` |
| 320 | `-8.61e-05` | `-8.96e-05` | `-1.23e-04` | `-1.20e-04` |
| 640 | `-2.26e-05` | `-2.37e-05` | `-3.25e-05` | `-3.17e-05` |

### 5.3 Direct Slavnov Matrix-Element Tests of ALL Cubic Couplings $1/m_d^*$ and $g_{de}$ (Check 4)

Using the canonical signed real Slavnov form factor `slavnov_density_ff_real` (Hermitian for all $N$, matching free-fermion signs $\langle 0|\rho_{-1}|1\rangle\langle 1|\rho_{-1}|2a\rangle\langle 2a|\rho_2|0\rangle = (-1)^{N-1}$ as $c\to\infty$), define for positive integers $(m_1, m_2)$ with $m_3 = m_1 + m_2$, $q_j = m_j q_0$ ($q_0 = 2\pi/L$), and right edge $d$ ($\sigma_d = +1$):
$$S_3^{\rm diag}(m_1,m_2;d) := L^3\langle\mathrm{SFS}|\hat\rho_{-q_1} P_{q_1,d}\hat\rho_{-q_2} P_{q_3,d}\hat\rho_{q_3}|\mathrm{SFS}\rangle,$$
$$C_3^{\rm diag}(m_1,m_2;d) := L^3\langle\mathrm{SFS}|\hat\rho_{-q_1} P_{q_1,d}\hat\rho_{-q_2} P_{q_3,d}(\hat H - E_0)\hat\rho_{q_3}|\mathrm{SFS}\rangle.$$
Our cubic QGHD Hamiltonian predicts:
1. **Diagonal cubic coupling $1/m_d^*$:**
   $$\lim_{L\to\infty} \frac{C_3^{\rm diag}(m_1,m_2;d) - v_d^{\rm eff} q_3 S_3^{\rm diag}(m_1,m_2;d)}{q_1 q_2 q_3} = \frac{\big(1^{\rm dr}(\theta_d)\big)^3}{m_d^*}.$$
   *(For $m_3 \le 3$, there are no same-edge 2ph states at all; for $m_3 = 4$, there is a single same-edge 2ph state $|h_1=k_d-\frac{3}{2}q_0, h_2=k_d-\frac{1}{2}q_0 \to p_1=k_d+\frac{1}{2}q_0, p_2=k_d+\frac{3}{2}q_0\rangle$.)*
2. **Observed & verified $O(q_0)$ diagonal density-dressing shift:**
   $$\lim_{L\to\infty} \frac{S_3^{\rm diag}(m_1,m_2;d)}{q_0\,\sigma_d 1_d^{\rm dr}\,\partial_{\theta_d} 1_d^{\rm dr}} = m_1(2m_2 + m_1), \qquad \partial_{\theta_d} 1_d^{\rm dr} = \sum_{e\neq d}(-\sigma_e)\,1_e^{\rm dr}\,\mathcal{K}_{de}.$$
   Notice the self-scattering kernel $\mathcal{K}_{dd}$ cancels identically between $\langle 0|\hat\rho_{-q_3}|1\mathrm{ph}_d\rangle$ and $\langle 1\mathrm{ph}_d|\hat\rho_{-q_2}|1\mathrm{ph}_d\rangle$, leaving only the contour-endpoint derivative $\partial_{\theta_d}[1^{\rm dr}(\theta_d)]$ (holding $\theta_{e\neq d}$ fixed).
3. **Off-diagonal cubic coupling $g_{de}$ via exact 2ph Slavnov form factors:** Applying first-order Rayleigh–Schrödinger perturbation theory in $\hat H^{(3)} = \frac{q_0^2}{2}\sum_{d\neq e} g_{de}\sum :\!\tilde\alpha_d^2\tilde\alpha_e\!:$ to the two-boson state $|b_{d,m_d}^\dagger b_{e,m_e}^\dagger\rangle$ ($d\neq e$, $\sigma_d m_d > 0$, $\sigma_e m_e > 0$, $m_1 = m_d + m_e \neq 0$), the velocity factor $(v_e^{\rm eff}-v_d^{\rm eff})$ cancels identically for *both* opposite-chirality ($\sigma_d\sigma_e = -1$) and same-chirality ($\sigma_d\sigma_e = +1$) pairs, yielding the zero-free-parameter prediction:
   $$\lim_{L\to\infty} \frac{L\big|\langle\mathrm{SFS}|\hat\rho_{-q_1}|b_{d,m_d}^\dagger b_{e,m_e}^\dagger\rangle\big|}{q_0\,\mathcal{K}_{de}\,\sqrt{|m_d m_e|}} = \frac{m_1^2}{|m_d m_e|}.$$
   *(In particular, for same-chirality pairs it sums $\sqrt{m_d/m_e} + \sqrt{m_e/m_d}$, while for opposite-chirality pairs it subtracts $\sqrt{|m_d/m_e|} - \sqrt{|m_e/m_d|}$ — both collapse to $m_1^2/|m_d m_e|$, differing by a factor of $8$ between $(+2,-1)$ and $(+1,+2)$!)*

**Table 4a:** Asymmetric $q=2$, $c=1.0$ signed 3-point Slavnov convergence of `c3_sub` to $(1_d^{\rm dr})^3/m_d^*$ (`2.489566` at $a=2$, `2.030066` at $a=4$) and `s3_norm` to $m_1(2m_2+m_1) \in \{3,5,8\}$ ($N=240$ beyond $N=160$).

| $N$ | Edge | $(1,1)$ `c3_sub` / `s3_norm` | $(1,2)$ `c3_sub` / `s3_norm` | $(2,1)$ `c3_sub` / `s3_norm` |
|---:|---:|---:|---:|---:|
| 40 | $a=2$ | `2.456264` / `3.0087` | `2.410284` / `5.0944` | `2.430694` / `7.9144` |
| 80 | $a=2$ | `2.480398` / `3.0024` | `2.467300` / `5.0273` | `2.472668` / `7.9778` |
| 160 | $a=2$ | `2.487088` / `3.0006` | `2.483531` / `5.0073` | `2.484891` / `7.9941` |
| 240 | $a=2$ | `2.488418` / `3.0003` | `2.486772` / `5.0034` | `2.487378` / `7.9973` |
| 40 | $a=4$ | `1.987317` / `3.0363` | `1.931572` / `5.2430` | `1.947432` / `7.9381` |
| 80 | $a=4$ | `2.018296` / `3.0110` | `2.002143` / `5.0758` | `2.006455` / `7.9901` |
| 160 | $a=4$ | `2.026895` / `3.0032` | `2.022495` / `5.0216` | `2.023597` / `7.9985` |
| 240 | $a=4$ | `2.028600` / `3.0015` | `2.026564` / `5.0102` | `2.027056` / `7.9996` |

**Table 4b:** $q=1$, $c=1.0$ check of `s3_norm` at $m_3=4$, showing the single same-edge 2ph state restores $m_1(2m_2+m_1)$ exactly (`12, 7, 15`).

| $N$ | $(2,2)$ `1ph` + `2ph` = `tot` (pred `12`) | $(1,3)$ `1ph` + `2ph` = `tot` (pred `7`) | $(3,1)$ `1ph` + `2ph` = `tot` (pred `15`) |
|---:|---:|---:|---:|
| 32 | `+21.439` + `-9.273` = `+12.167` | `+2.916` + `+4.442` = `+7.358` | `+9.999` + `+4.451` = `+14.450` |
| 64 | `+21.886` + `-9.822` = `+12.064` | `+2.257` + `+4.857` = `+7.115` | `+10.001` + `+4.860` = `+14.861` |
| 128 | `+21.992` + `-9.972` = `+12.019` | `+2.060` + `+4.972` = `+7.032` | `+9.992` + `+4.973` = `+14.965` |

**Table 4c:** Direct verification of ALL off-diagonal couplings $g_{de}$ on asymmetric $q=2$ ($c=1.0$) via exact 2ph Slavnov density form factors, compared against $m_1^2/|m_d m_e|$ ($N=240$ beyond $N=160$).

| $N$ | $(2,1):+2,-1$ (`0.5`) | $(2,1):+1,-2$ (`0.5`) | $(2,3):+2,-1$ (`0.5`) | $(2,3):+1,-2$ (`0.5`) | $(2,4):+1,+1$ (`4.0`) | $(2,4):+2,+1$ (`4.5`) | $(2,4):+1,+2$ (`4.5`) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 40 | `0.4841` | `0.4841` | `0.4994` | `0.4981` | `3.9714` | `4.4559` | `4.3981` |
| 80 | `0.4957` | `0.4957` | `0.4999` | `0.4995` | `3.9921` | `4.4871` | `4.4720` |
| 160 | `0.4989` | `0.4989` | `0.5000` | `0.4999` | `3.9978` | `4.4963` | `4.4925` |
| 240 | `0.4995` | `0.4995` | `0.5000` | `0.5000` | `3.9990` | `4.4983` | `4.4965` |

Similarly, Check 4a and 4d in `results.json` confirm $q=1$ `c3_sub` and `g12` across $c = 100, 20, 5, 1, 0.5$ (e.g., at $c=1.0, N=128$: $g_{12}$ 2ph amplitudes give `0.49889 / 0.5`, `1.32804 / 1.33333`, `0.16570 / 0.16667`, and `c3_sub` matches $(1^{\rm dr})^3/m^*$ across all five couplings).

---

## 6. Leading Gradient / Dispersive Terms $O(\epsilon_f^2 \epsilon_g^2)$

### 6.1 Free Fermions with General Dispersion $E(p)$ (Check 5)
For non-interacting chiral fermions on $[0,L]$ with general smooth dispersion $E(p)$ ($p = \hbar k$) and velocity $v(p)=E'(p)$, expanding around $p_a = \hbar k_a$ gives $E(p_a+\hbar\delta k) = E(p_a) + v(p_a)\hbar\delta k + \frac{v'(p_a)}{2}\hbar^2(\delta k)^2 + \frac{v''(p_a)}{6}\hbar^3(\delta k)^3 + \dots$. By exact bosonization of $H_2 = \sum_k \frac{k^2}{2}:c_k^\dagger c_k:$ and $H_3 = \sum_k \frac{k^3}{6}:c_k^\dagger c_k:$ (with zero-mode shift $\delta N = 0$), the $O(\epsilon_f^2\epsilon_g^2)$ dispersive Hamiltonian is
$$\hat H_{\rm disp}^{\rm FF} = \frac{\hbar^3}{48\pi}\int_0^L dx \sum_{a=1}^{2q} \sigma_a\,v''(p_a)\left[(\partial_x\delta\hat k^a)^2 - \frac{2\pi^2}{L^2}:(\delta\hat k^a)^2:\right].$$
- **Exact Fock-space verification (Check 5):** On all neutral chiral-fermion partitions up to level $M_{\max}=4$ ($\dim=12$, $L=2\pi$), $\max|\hat H_2^{\rm ferm} - \hat H_2^{\rm bos}| = 1.78\times 10^{-15}$ and $\max|\hat H_3^{\rm ferm} - \hat H_3^{\rm bos}| = 3.79\times 10^{-14}$ with $\hat H_3^{\rm bos} = \frac{1}{48\pi}\int_0^L dx\big[:(\delta\hat k)^4: + (\partial_x\delta\hat k)^2 - \frac{2\pi^2}{L^2}:(\delta\hat k)^2:\big]$.
- **Tonks–Girardeau Lieb–Liniger ($E(p)=p^2/2$):** $v''(p) \equiv 0$, so $\hat H_{\rm disp}^{\rm TG} \equiv 0$ identically!
- **Factor-of-2 reconciliation with De Nardis–Doyon [2]:** For $E(k) = k^3/6$ ($v(k)=k^2/2$, $v''(k)=1$, $q_0=1$), the bosonic mode $\hat b_m^\dagger|0\rangle = \frac{1}{\sqrt{m}}\hat a_{-m}|0\rangle$ has dispersion $\omega_{\rm bos}(m) = \frac{m^3}{12} - \frac{m}{24}$ (since $\frac{1}{48\pi}\cdot 4\pi m^2 = \frac{1}{12}m^2$ and $[\hat a_{-m}\hat a_m, \hat a_{-m}] = m\hat a_{-m}$). Meanwhile, the linearized Wigner–Moyal equation $\partial_t W + v(k)\partial_x W = \frac{v''(k)}{24}\partial_x^3 W$ (symmetric-gauge kernel $W^{(2)}$ of Ref. [2], where the 3rd-order GHD equation carries a prefactor $\frac{1}{2}$: $\partial_t\rho + \partial_x(v^{\rm eff}\rho) = \frac{1}{2}\partial_x(\mathcal{D}\partial_x\rho) + \frac{1}{2}\partial_x(W^{(2)}\partial_x^2\rho)$, giving linear dispersion shift $+\frac{1}{2}W^{(2)}q^2$ in $\omega/q$) yields the exact single-particle-hole pair energy $E(p) - E(h) = \frac{1}{2}\big(\frac{p+h}{2}\big)^2 m + \frac{m^3}{24}$ ($m = p - h$). Because $\hat a_{-m}|0\rangle = \sum_{j=0}^{m-1} c_{k_j + m/2}^\dagger c_{k_j - m/2}|0\rangle$ averages uniformly over the $m$ pairs centered at $k_j = k_F + (j + \frac{1}{2} - \frac{m}{2})$, the pair-midpoint kinetic energy adds $\frac{1}{m}\sum_{j=0}^{m-1}\frac{1}{2}(k_j - k_F)^2 m = \frac{m^3 - m}{24}$, yielding $\frac{m^3}{24} + \frac{m^3 - m}{24} = \frac{m^3}{12} - \frac{m}{24} = \omega_{\rm bos}(m)$ identically!

### 6.2 Strong-Coupling $O(1/c)$ Lieb–Liniger for Arbitrary $q \ge 1$ (Check 6)
Because $v''(p) = 0$ for Lieb–Liniger, the single-particle-hole curvature $\frac{1}{24}\frac{d^2 v^{\rm eff}}{dp^2}$ and the De Nardis–Doyon kernel $W^{(2)}$ [2] vanish at $O(1/c)$ and $O(1/c^2)$ (entering only at $O(1/c^3)$). Instead, the **leading** gradient term at strong coupling comes from the dual-fermion mapping $\hat H_{\rm LL}^{\rm dual} = \int dx\big[\hat\tau - \frac{4}{c}\hat\rho\hat\tau + \frac{2}{c}\hat j^2 + \frac{1}{c}(\partial_x\hat\rho)^2\big] + O(c^{-3})$ (in $\hbar = m = 1$; restoring $\hbar$ with $c = \bar g/\hbar$ gives $\hbar^2/c = \hbar^3/\bar g$), yielding a **rank-1 collective gradient operator** for arbitrary $q \ge 1$:
$$\hat H_{\rm disp}^{(1/c)} = +\frac{\hbar^2}{c}\int dx\,(\partial_x\delta\hat\rho)^2 = +\frac{\hbar^3}{\bar g}\int dx\,(\partial_x\delta\hat\rho)^2 = +\frac{\hbar^2}{4\pi^2 c}\int dx\left(\sum_{a=1}^{2q} \partial_x\delta\hat k^a\right)^2.$$
This shifts $\omega_d(q)/q = v_d^{\rm eff} + a_{3,d} q^2 + O(q^4)$ with $a_{3,d} = +\frac{1}{\pi c} + O(c^{-2})$ at every Fermi edge, and rotates the $2q$-mode eigenvectors via $4\times 4$ Bogoliubov diagonalization of $\sigma\big[\mathsf{A} + \frac{q^2}{\pi c}\mathbf{1}\mathbf{1}^T\big]$.

**Table 6a:** $q=1$ ($\rho=1.0$) exact Slavnov average frequency slope $a_3$ (from $\bar\omega(q)/q = v_s + a_3 q^2$, summing all 1ph plus low 2ph states; minimum f-sum-rule saturation `fmin` shown), compared against $+\frac{1}{\pi c}$, $+\frac{1}{8v_s}$, $\frac{1}{24}\frac{d^2 v^{\rm eff}}{dp^2}$, and $w_{\rm DND}(\theta_F) = \frac{p'\varepsilon'''-p'''\varepsilon'}{12(p')^4}$.

| $c$ | $v_s$ | $1/(\pi c)$ | $1/(8v_s)$ | $\frac{1}{24}\frac{d^2 v^{\rm eff}}{dp^2}$ | $w_{\rm DND}(\theta_F)$ | Slavnov $a_3$ ($N=32$ / $48$) | `fmin` ($N=32$ / $48$) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 100.0 | `3.01975` | `+0.00318` | `+0.04139` | `+0.00000` | `+0.00000` | `+0.00310` / `+0.00310` | `0.99999` / `0.99999` |
| 20.0 | `2.60867` | `+0.01592` | `+0.04792` | `+0.00015` | `+0.00006` | `+0.01403` / `+0.01401` | `0.99976` / `0.99986` |
| 5.0 | `1.79562` | `+0.06366` | `+0.06961` | `+0.00182` | `+0.00009` | `+0.04188` / `+0.04186` | `0.99871` / `0.99925` |
| 1.0 | `0.91708` | `+0.31831` | `+0.13630` | `+0.00748` | `-0.00427` | `+0.10998` / `+0.11088` | `0.99824` / `0.99872` |

At $c=100$, $+\frac{1}{\pi c}$ matches the Slavnov collective dispersion to $2.5\%$ and exceeds $w_{\rm DND}$ by $>10^3$. At $c=1.0$, $a_3 \approx +0.1109$ smoothly approaches the GPE Bogoliubov value $+\frac{1}{8v_s}=+0.1363$, whereas $w_{\rm DND} = -0.00427$ has the **opposite sign**.

**Table 6b:** Asymmetric $q=2$ Slavnov 1ph dispersion (`c*a3`) and structure-factor curvature (`2pi*S2*c`) at $c=200$ (vs. exact $4\times 4$ Bogoliubov diagonalization of $\hat H^{(2)} + \frac{1}{c}\int(\partial_x\delta\hat\rho)^2$) and at $c=5.0$ (showing a $\sim 11\%$ splitting between edges $2$ and $4$, proving the finite-$c$ gradient matrix $\mathsf{G}^{ab}$ is **not** purely rank-1 at intermediate $c$).

| Model / $c$ | $N$ | Edge $a=2$: $c\,a_3$ | Edge $a=2$: $2\pi S_2 c$ | Edge $a=4$: $c\,a_3$ | Edge $a=4$: $2\pi S_2 c$ |
|---|---:|---:|---:|---:|---:|
| $4\times 4$ Bogoliubov ($c=200$) | $\infty$ | `+0.32471` | `-0.10755` | `+0.32470` | `-0.22854` |
| Slavnov 1ph ($c=200$) | 20 | `+0.31805` | `-0.10880` | `+0.31971` | `-0.23080` |
| Slavnov 1ph ($c=200$) | 40 | `+0.31379` | `-0.11003` | `+0.31424` | `-0.22767` |
| Slavnov 1ph ($c=200$) | 60 | `+0.31302` | `-0.11083` | `+0.31327` | `-0.22770` |
| Slavnov 1ph ($c=5.0$) | 40 | `+0.19799` | `-0.40415` | `+0.21994` | `-0.47726` |
| Slavnov 1ph ($c=5.0$) | 80 | `+0.19769` | `-0.46069` | `+0.21915` | `-0.51733` |

*(Here $1/\pi = 0.31831$; the $4\times 4$ Bogoliubov value `0.32470` includes the $1^{\rm dr}(\theta_a)^2 \approx 1+4\rho/c$ factor from $\mathsf{A}$, and the factor-of-$2.1$ asymmetry in $2\pi S_2 c$ between edges $2$ and $4$ is reproduced quantitatively by the rank-1 collective term $\frac{1}{c}\int(\partial_x\delta\hat\rho)^2$.)*

### 6.3 Weak-Coupling $c\to 0$ GPE / Bogoliubov / Whitham Limit and $q\to 0$ vs. $c\to 0$ Non-Commutativity (Check 7)
- **Gross–Pitaevskii / Bogoliubov ($q=1$, $c\to 0$):** In the regime $\sqrt{c\rho} \ll \hbar q \ll v_s$ (with $v_s = \sqrt{c\rho}$), the quantum pressure term
  $$\hat H_{\rm QP}^{\rm GPE} = +\frac{\hbar^2}{8\rho}\int dx\,(\partial_x\delta\hat\rho)^2 = +\frac{\hbar^3}{32\pi v_s}\int dx\,(\partial_x\delta\hat\alpha_2 + \partial_x\delta\hat\alpha_1)^2$$
  gives the exact Bogoliubov dispersion $\omega(q) = q\sqrt{v_s^2 + \hbar^2 q^2/4} = v_s q + \frac{\hbar^2 q^3}{8v_s} + O(q^5)$.
- **Non-commutativity of $q\to 0$ and $c\to 0$:** Taking $q\to 0$ *first* at fixed $c>0$ on a single sea $\theta_F = 2.0$ yields (adaptive Chebyshev-clustered Gauss–Legendre quadrature, `nq=24, max_panels=250`):

  | $c$ | $v_s$ | $v_s\cdot\frac{1}{6}\frac{d^2 v^{\rm eff}}{dp^2}$ | $v_s\cdot 12\,w_{\rm DND}(\theta_F)$ |
  |---:|---:|---:|---:|
  | 0.50 | `1.13657` | `+0.03532` | `-0.08852` |
  | 0.20 | `1.06821` | `+0.03886` | `-0.10860` |
  | 0.05 | `1.02239` | `+0.04092` | `-0.12059` |
  | 0.02 | `1.01040` | `+0.04136` | `-0.12320` |
  | 0.01 | `1.00574` | `+0.04151` | `-0.12409` |

  Thus $v_s\cdot\frac{1}{6}\frac{d^2 v^{\rm eff}}{dp^2} \to +\frac{1}{24} = +0.04167$ and $w_{\rm DND}(\theta_F) \to -\frac{1}{96 v_s}$ (at $\theta_F=4.0, c=0.01$: `vs=2.006280`, `vs*d2v/6=+0.041588`, `vs*12*w_DND=-0.124543`; full table for $\theta_F = 1.0, 2.0, 4.0$ in `results.json`, obeying exact scale invariance in $c/\theta_F$), opposite in sign to the Bogoliubov $+\frac{1}{8v_s}$ coefficient.
- **$q=2$ GPE Whitham modulation limit ($c\to 0$, Ref. [3]):** Setting $\theta_a = 2 r_a$ with $r = (-1.5, -0.5, 0.3, 1.1)$ (exact Whitham targets: $v = [-2.411676, -1.381308, 0.825273, 1.661976]$, $cn = 0.426249$, $cj = -0.280875$, $cE = 0.724962$; adaptive quadrature `nq=24, max_panels=120`):

  | $c$ | $n_{\rm pts}$ | $\max|\Delta v|$ | $\max|\Delta J|$ | $|\Delta(cn)|$ | $|\Delta(cj)|$ | $|\Delta(cE)|$ | $\mathsf{B}^{111}$ | $\mathsf{B}^{222}$ | $\mathsf{B}^{333}$ | $\mathsf{B}^{444}$ | $\max|M|$ |
  |---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
  | 0.500 | 192 | `0.21591` | `0.14087` | `0.35130` | `0.17131` | `0.59196` | `+0.7511` | `+0.5777` | `+0.5523` | `+0.7518` | `1.327` |
  | 0.200 | 192 | `0.11060` | `0.08208` | `0.15549` | `0.07698` | `0.26341` | `+0.7501` | `+0.6130` | `+0.5994` | `+0.7502` | `1.737` |
  | 0.100 | 216 | `0.06430` | `0.04863` | `0.08528` | `0.04241` | `0.14485` | `+0.7500` | `+0.5960` | `+0.5862` | `+0.7500` | `2.260` |
  | 0.050 | 432 | `0.03675` | `0.02782` | `0.04697` | `0.02338` | `0.07993` | `+0.7500` | `+0.5352` | `+0.5272` | `+0.7500` | `3.044` |
  | 0.020 | 1080 | `0.01720` | `0.01294` | `0.02131` | `0.01059` | `0.03634` | `+0.7500` | `+0.3352` | `+0.3283` | `+0.7500` | `4.687` |
  | 0.010 | 2160 | `0.00956` | `0.00716` | `0.01166` | `0.00578` | `0.01991` | `+0.7500` | `-0.0014` | `-0.0079` | `+0.7500` | `6.597` |
  | 0.005 | 4320 | `0.00527` | `0.00392` | `0.00635` | `0.00314` | `0.01086` | `+0.7500` | `-0.6734` | `-0.6797` | `+0.7500` | `9.305` |

  *(Note on Ref. [3]: in Eq. (21) (`eq:velocity_Whitham`), matching the positive velocity $v_i$ and $cj$ signs requires $u = V + \frac{c Q}{8n}$ rather than the minus sign written there for $Q=(-r_1-r_2+r_3+r_4)(-r_1+r_2-r_3+r_4)(r_1-r_2-r_3+r_4)$.)*
  **Sharp structural finding for the cubic tensor as $c\to 0$:** Power counting gives $1^{\rm dr} \sim c^{-1/2}$, $M \sim c^{-1/2}$, $1/m_d^* \sim c^{+1/2}$, $g_{de} \sim c^{+1/2}$, so individual terms in $\mathsf{B}^{abc}$ scale as $O(c^{-1})$. At the **outer** edges, the $O(c^{-1})$ terms cancel completely and $\mathsf{B}^{111}, \mathsf{B}^{444} \to +\frac{3}{4}$ (matching $q=1$ GPE); at the **inner** edges, cancellation is incomplete and $\mathsf{B}^{222}, \mathsf{B}^{333} \sim \mathrm{const} - C/c$ diverge negatively (note the step doubling: $\Delta\mathsf{B}^{222}(0.02\to 0.01)=-0.3366$ vs. $\Delta\mathsf{B}^{222}(0.01\to 0.005)=-0.6720$, i.e. ratio $2.00$, giving $C\approx 0.0067$ for this $r$!).

---

## 7. What Remains Open

1. **Exact finite-$c$ collective gradient matrix $\mathsf{G}^{ab}(c,\{\theta_c\})$ at intermediate $c$:** Table 6b shows that at $q=2, c=5.0$, edges $2$ and $4$ have distinct dispersion slopes (`c*a3 = 0.1977` vs. `0.2192`), proving the finite-$c$ $O(\epsilon_f^2\epsilon_g^2)$ gradient operator is not purely rank-1 ($\propto (\partial_x\delta\hat\rho)^2$). A closed-form TBA expression interpolating between $\frac{1}{\pi c}\mathbf{1}\mathbf{1}^T$ ($c\to\infty$), $\frac{1}{8\pi\rho}\mathbf{1}\mathbf{1}^T$ ($q=1, c\to 0$ Bogoliubov), and the $O(c^{-3})$ symmetric-gauge kernel $W^{(2)}$ of Ref. [2] remains open.
2. **General interacting background-gradient terms:** Terms of order $O(\epsilon_f^2\epsilon_g^2)$ proportional to $(\partial_x\theta_c)^2, \partial_x^2\theta_c$ (beyond the symplectic connection $\Lambda^{(e)}$) and $O(\epsilon_f^3\epsilon_g)$ derivative-cubic couplings in strongly inhomogeneous evolving backgrounds $\Gamma_t$ remain open.
3. **Finite-$c$ $q\ge 2$ Bogoliubov/Whitham dispersion beyond $c\to 0$** and the exact analytic expression for the $O(1/c)$ prefactor $C(r)$ of the inner-edge divergence $\mathsf{B}^{222},\mathsf{B}^{333}\sim -C/c$ as $c\to 0$.
4. **Non-perturbative stabilization and loop corrections:** Like the nonlinear Luttinger liquid Hamiltonian, $\hat H^{(3)}$ is unbounded below at large $\delta k$; computing the $O(\delta k^4)$ stabilizing term and 1-loop self-energy / dynamic broadening of the split-Fermi-sea edges remains open.

---

## 8. Reproduction Command and References

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-014235/reproduce_all.py
```
Dependencies: Python 3, `numpy`, `scipy`. Outputs `submission/PC-014235/results.json` (~44 KB) in ~62 s on 1 CPU core (`< 100 MB` RAM).

### References (all directly opened and inspected)
1. P. Ruggiero, P. Calabrese, B. Doyon, and J. Dubail, *Quantum Generalized Hydrodynamics*, Phys. Rev. Lett. **124**, 140603 (2020), `arXiv:1910.00570` (`draft_qGHD_main.tex`).
2. J. De Nardis and B. Doyon, *Hydrodynamic gauge fixing and higher order hydrodynamic expansion*, J. Phys. A: Math. Theor. **56**, 245001 (2023), `doi:10.1088/1751-8121/acd153` (KCL PDF, `kclpure.kcl.ac.uk/.../219942554/main.pdf`, Eqs. (1.2), (6.16)–(6.18), (C.16); corresponding to Eqs. (6.15)–(6.17) in `arXiv:2211.16555`).
3. F. Møller, P. Schüttelkopf, J. Schmiedmayer, and S. Erne, *The Whitham approach to Generalized Hydrodynamics*, `arXiv:2304.10533` (`main.tex`, Eqs. (17)–(21)).
4. A. Urilyon, S. Scopa, G. Del Vecchio Del Vecchio, and J. De Nardis, *Quantum fluctuating theory for one-dimensional shock waves*, `arXiv:2403.08875` (`main.tex`).
5. S. Eliëns and J.-S. Caux, *General finite-size effects for zero-entropy states in one-dimensional quantum integrable models*, J. Phys. A **49**, 495203 (2016), `arXiv:1608.00378` (`finsize.tex`).
6. J. De Nardis and M. Panfil, *Density form factors of the 1D Bose gas for finite entropy states*, J. Stat. Mech. (2015) P02019, `arXiv:1411.4537` (`smooth.tex`, Sec. 2, Gaudin norm `\label{norm}` and Slavnov density form factor `\label{ff}`).
7. E. Bettelheim, *The Whitham Approach to the $c\to 0$ limit of The Lieb-Liniger Model and Generalized Hydrodynamics*, J. Phys. A **53** (2020), `arXiv:1912.13389` (`Draft.tex`).
