# PC-005189: Linear Well-Posedness of the Two-Dimensional Hibler Sea-Ice Equations in Plastic Flow

## 1. Summary of Results

We analyze the frozen-coefficient comoving linearization of the two-dimensional, drag-free, diffusion-free Hibler viscous–plastic sea-ice system for velocity $u = (u_1, u_2)^T$, thickness $h > 0$, and concentration $A \in (0, 1]$, with conservative transport and ice strength $P(h, A) = P_0 h \exp[-C(1-A)]$ ($P_0, C > 0$), mass per unit area $m = \rho h$ ($\rho > 0$ constant), yield-ellipse aspect ratio $e > 0$, and stress tensor
$$\sigma(D, P) = 2\eta D + (\zeta - \eta)(\operatorname{tr} D) I - \frac{P}{2} I, \qquad \eta = \frac{\zeta}{e^2}, \qquad \zeta = P f(\Delta),$$
where $D = \frac{1}{2}(\nabla u + \nabla u^T)$ and $\Delta = \sqrt{(\operatorname{tr} D)^2 + [(D_{11}-D_{22})^2 + 4 D_{12}^2]/e^2}$. We write the background deformation in its principal axes as $\bar D = \operatorname{diag}(d_1, d_2)$ with $d_1 \ge d_2$, $\bar D \ne 0$, magnitude $S = \|\bar D\|_F = \sqrt{d_1^2 + d_2^2}$, divergence $\delta = \operatorname{tr}\bar D = d_1 + d_2$, strain angle $\phi = \operatorname{atan2}(d_2, d_1) \in [-135^\circ, 45^\circ]$, and dimensionless divergence ratio $\chi_D := \delta / \bar\Delta \in [-1, 1]$. Define $\beta_A := 1 + C\bar A \ge 1$ and $B := \bar P \beta_A$.

**Result 1 (Plastic branch, $f(\Delta) = 1/(2\Delta)$, $\bar\Delta > \Delta_{\min}$).**
For any $e > 0, P_0 > 0, C > 0, \bar h > 0, \bar A \in [0, 1], \rho > 0$, and any $\bar D \in \mathrm{Sym}_2 \setminus \{0\}$, the frozen-coefficient linearization in $L^2(\mathbb{R}^2; \mathbb{R}^4)$ (or $L^2(\mathbb{T}^2; \mathbb{R}^4)$) admits a uniform-in-wavevector finite-time growth bound
$$\sup_{k \in \mathbb{R}^2} \|e^{t M(k)}\|_2 \le C_0 e^{\omega t} \qquad (\forall t \ge 0)$$
**if and only if**
$$\det \bar D > 0 \quad \text{or} \quad \operatorname{div}\bar u < 0.$$
In particular, we identify a **new $O(k^{2/3})$ exponential instability in pure shear** ($\operatorname{div}\bar u = 0$, $\det\bar D < 0$, i.e. $d_1 = -d_2 = d > 0$, including simple shear with nonzero vorticity): although $\operatorname{Re}\lambda = 0$ on the exact degenerate ray $\theta_* = \pi/4$ (where algebraic non-normal growth $\|e^{tM}\|_2 \sim k t \frac{1 - e^{-\gamma_p t}}{2e \rho \bar h \gamma_p}$ occurs), in an $O(k^{-2/3})$ angular boundary layer $\theta = \theta_* - s_{\max} k^{-2/3}$ (and symmetrically around $3\pi/4$) the growth rate diverges as
$$\max_{\theta} \operatorname{Re}\lambda(k, \theta) \sim \Lambda_{\max} k^{2/3}, \qquad \Lambda_{\max} = \frac{2^{-2/3}}{e(e^2+1)^{1/3}}\left(\frac{\bar P \beta_A^2 d}{\rho\bar h}\right)^{1/3} > 0,$$
sharpening the linear instability set of Kukavica & Lin (arXiv:2612.31709, Sec. 6) from $\{\operatorname{div}\bar u > 0, \det\bar D \le 0\}$ to $\{\operatorname{div}\bar u \ge 0, \det\bar D \le 0\}$ — which includes every nonzero divergence-free flow on $\mathbb{T}^2$. Note that anisotropic biaxial divergence ($d_1 > d_2 > 0$, $\det\bar D > 0$) is uniformly parabolic and well-posed in $L^2$, though with a finite positive $O(1)$ asymptotic growth rate $\lambda_\infty(0) > 0$ arising from the tensile corner of Hibler's ellipse. The result is invariant under adding bounded $O(1)$ terms (background velocity gradient $-\tilde u \cdot \nabla\bar u$, vorticity $\bar\omega$, $-(\operatorname{div}\bar u)\tilde h$, $-(\operatorname{div}\bar u)\tilde A$, or linear ocean drag).

**Result 2 (Tanh smoother, $f(\Delta) = K\tanh[1/(2K\Delta)]$, fixed $K > 0$, drag-free high-strain limit $S = \|\bar D\|_F \to \infty$).**
Define the exact critical divergence ratio (independent of $P_0, C, \bar h, \bar A, \rho, K, S$):
$$\chi_c(e) := \begin{cases} \dfrac{e^2 - 1}{e^2 + 1}, & 0 < e \le \dfrac{1}{\sqrt{3}}, \\[8pt] \dfrac{1 - \sqrt{1 + e^{-2}}}{2}, & e > \dfrac{1}{\sqrt{3}}. \end{cases}$$
For Hibler's standard $e = 2$, $\chi_c(2) = (2 - \sqrt{5})/4 \approx -0.0590170$ ($\phi_c(2) \approx -46.6932^\circ$, weakly convergent shear with $\operatorname{div}\hat u / \|\hat D\|_F \approx -0.04179$). Because the high-strain limit $S \to \infty$ and high-wavenumber limit $|k| \to \infty$ do not commute, the classification depends sharply on which limiting linearization is taken:

| Limiting notion (fixed $K > 0$, drag-free) | Retains uniform finite-time bound | Fails (exact mechanism & scaling) |
|---|---|---|
| **A. Fixed finite $S > 0$, $k \to \infty$** | **All** $\bar D \ne 0$ (uniformly elliptic since $\alpha(\Delta) > 0$ for all finite $\Delta > 0$) | None at fixed $S$; constants/rates blow up as $S \to \infty$ below |
| **B. Uniform-in-$(k, S)$ principal symbol $M_K(k,\theta; S\hat D)$** (no $O(S)$ 0th-order terms; covers all $k = \kappa S^\beta$) | **$\chi_D < \chi_c(e)$** for all $e > 0$; and **$\chi_D = \chi_c(e)$ when $e > 1/\sqrt{3}$** (with $\omega = 0$; strict Lyapunov/Kreiss structure for $\chi_D < \chi_c(e)$, simple-zero-mode spectral splitting + numerics up to $S=10^4$ at $\chi_D = \chi_c(e)$) | **$\chi_D = \chi_c(e),\, e \le 1/\sqrt{3}$**: $\operatorname{Re}\lambda_K \le 0$, non-normal $O(\sqrt{St})$;<br>**$\chi_c(e) < \chi_D < 0$**: exp. $\propto S^1$;<br>**$\chi_D = 0$ (pure shear, $d = S/\sqrt{2}$)**: exp. $\sim \frac{\sqrt{6}\beta_A}{e^2\sqrt{e^2+1}} K S^2 = \frac{2\sqrt{6}\beta_A}{e^2\sqrt{e^2+1}} K d^2$;<br>**$0 < \chi_D < 1,\, \det\hat D \le 0$**: exp. $\sim 6\beta_A K^2 S^3 \hat\Delta^3 \chi_D(1-\chi_D)$;<br>**$0 < \chi_D < 1,\, \det\hat D > 0$ (aniso. biaxial div.)**: exp. $\propto S^1$;<br>**$\chi_D = +1$ (iso. biaxial div., $d = S/\sqrt{2}$)**: $\operatorname{Re}\lambda_K < 0$, non-normal $\sim 2 c_z e \beta_A \sqrt{\bar P d t / (\rho\bar h)} = 2^{3/4} c_z e \beta_A \sqrt{\bar P S t / (\rho\bar h)}$ |
| **C. Pointwise fixed-$k$ limit $M_{\lim} = \lim_{S\to\infty} M_K(k,\theta;S\hat D)$** ($\Gamma_K \to 0$) | **$\sigma_1^{\text{plast}}(\hat D) < 0$** (i.e. $\chi_D < \frac{e^2-1}{e^2+1}$) and **$\chi_D = +1$** ($M_{\lim} \equiv 0$) | **$\sigma_1^{\text{plast}} = 0,\,\sigma_2^{\text{plast}} < 0$**: Jordan block $O(kt)$;<br>**$\sigma_1^{\text{plast}} > 0$**: Hadamard $O(k)$ *(Note: misses $k = O(S), O(S^3)$ instabilities in pure shear, divergent shear, uniaxial div., and $\chi_c < \chi_D < \chi_{\sigma_1=0}$)* |
| **D. Uniform-in-$(k, S)$ full frozen-coeff. symbol WITH $O(S)$ terms** ($-L\tilde u, -\delta\tilde h, -\delta\tilde A$) | Narrow nearly-isotropic biaxial divergence cone $\lambda_{\infty,\text{plast}}(0; \hat D) < \operatorname{div}\hat u$ **including $\chi_D = +1$** (for $e=2, \beta_A=21$: $\phi \in (\phi_{\text{full}}, 45^\circ]$ with $42.0^\circ < \phi_{\text{full}} < 42.5^\circ$) | All $\operatorname{div}\hat u < 0$ ($Q$-mode grows as $e^{S|\operatorname{div}\hat u| t}$), all $d_2 < 0$ ($u_2$-mode grows as $e^{S|d_2| t}$), and all $\lambda_{\infty,\text{plast}}(0) > \operatorname{div}\hat u$ |

All algebraic identities (9 checks) are verified symbolically in `sympy`, and all asymptotic rates, boundary values, Lyapunov matrices, Kreiss constants, and non-normal growth scalings are verified numerically (up to $k = 10^{12}$, $S = 10^5$, 80-digit `mpmath` precision) by `submission/PC-005189/verify_hibler.py`.

![Phase diagram of 2D Hibler linear well-posedness](phase_diagram.png)

---

## 2. Literature Check Through December 2026

We searched for work through 25 December 2026 and inspected all open-access sources directly:

- **Opened in full text (PDF):**
  1. B. Khouider (joint with C. Seinin, S. Chatta, S. Bensasi, T. Boulmezaoud), *Progress in the analytical and numerical studies of the Hibler model of sea-ice dynamics*, Oberwolfach Report 24/2025, pp. 1225–1228 (`https://ems.press/content/serial-article-files/51855`). Explicitly states eq. (3) $\zeta = K P \tanh[1/(2K\Delta)]$, notes linear well-posedness for finite flow gradients in 2D, and states that for infinite flow gradients "the well-posedness of the linear system is inconclusive in some regimes; the parabolicity of the system can be lost when the flow-gradient is infinite".
  2. I. Kukavica and Q. Lin, *Local Well-posedness of Hibler's Original Sea-Ice Model*, `arXiv:2612.31709v1` (18 Dec 2026, `https://arxiv.org/pdf/2612.31709`). Proves local well-posedness of the unregularized momentum equation for constant $(h, A)$ and nowhere-vanishing strain rate, and in Sec. 6 derives eq. (6.3) showing $O(k)$ ill-posedness of the diffusionless coupled linearization when $\operatorname{div}\bar u > 0$ and $\det\bar D \le 0$. On line 1822 it inspects only the exact degenerate ray $a \odot \xi = \bar D$ and notes eq. (6.3) has no growing root for $\operatorname{div}\bar u \le 0$, missing the off-ray $O(k^{2/3})$ pure-shear instability. It does not analyze the tanh regularization.
- **Abstracts/metadata only (paywalled or HTTP 403; NOT quoted beyond Crossref metadata/abstracts):**
  3. S. Chatta and B. Khouider, *Well posedness of a regularized-Hibler model of sea-ice dynamics*, J. Comput. Phys. 563, 115116 (2026), `doi:10.1016/j.jcp.2026.115116` (Elsevier landing page returned no full text; Crossref metadata verified).
  4. S. Chatta and B. Khouider, *Well posedness of the regularized-Hibler model of sea-ice dynamics*, ESS Open Archive (`doi:10.22541/essoar.175309004.43816040/v1`, also `175157581.19836982/v1`, 2025; HTTP 403 on full page, Crossref abstract verified: states 2D linearized regularized equations are mixed hyperbolic–parabolic and well-posed for finite gradients, losing parabolicity in isolated infinite-gradient configurations).
  5. S. Chatta, B. Khouider, and M. Kesri, *Linear well posedness of regularized equations of sea-ice dynamics*, J. Math. Phys. 64, 051504 (2023), `doi:10.1063/5.0152991` (HTTP 403 on AIP page; Crossref abstract verified: 1D periodic linear well-posedness of tanh-regularized Hibler equations).
  6. arXiv abstracts verified directly: S. Dingel and K. Disser (`arXiv:2508.16537`, Aug 2025, weak solutions to momentum eq. with local cutoffs); R. Denk and F. Gmeineder (`arXiv:2511.09327`, Nov 2025, energy-driven solutions to unregularized momentum eq.); H. Schneider (`arXiv:2609.12925`, Sep 2026, decoupled unregularized momentum eq. with ocean drag); X. Liu et al. (`arXiv:2505.03080`, May 2025 / Mar 2026, EVP with inviscid Voigt regularization); F. Brandt (`arXiv:2405.20198`, local-in-time strong well-posedness of a parabolic–hyperbolic regularized Hibler model in Lagrangian coordinates via maximal $L^p$-regularity).

None of these papers resolves the degenerate high-strain classification of the drag-free tanh-regularized coupled linearization.

**Search queries recorded:**
- `"Well posedness of a regularized-Hibler model" sea-ice 2026 jcp`
- `"essoar.175309004.43816040" OR "tanh" "Hibler" "well posedness" sea-ice`
- `"Hibler" "linear well posedness" OR "well-posedness" sea-ice "2025" OR "2026" arXiv`
- `"ems.press/content/serial-article-files/51855" OR "Oberwolfach" "Hibler" sea-ice`
- `"Chatta" "Khouider" "Hibler" OR "sea-ice" 2023 2024 2025 2026`
- `"Hibler" "regularized" "tanh" "degenerate" OR "high-strain" OR "infinite gradient"`
- `"Hibler" "sea-ice" "linear well-posedness" OR "ill-posed" "Gray" "Killworth" OR "Guba"`
- `site:zenodo.org OR site:github.com "Chatta" "Khouider" OR "regularized-Hibler" OR "Hibler" "well-posedness"`
- `"Chatta" "Khouider" site:arxiv.org OR site:uvic.ca OR site:dspace.library.uvic.ca`
- `"Well posedness of a regularized-Hibler" OR "Well-posedness of the regularized-Hibler" "pdf" OR "arxiv" OR "S0021999126004687"`
- `"Linear well posedness of regularized equations of sea-ice dynamics" "arxiv" OR "pdf" OR "dspace" OR "Kesri"`
- `"Chatta" "Khouider" "2026" "degenerate" OR "parabolicity" OR "ocean drag" OR "115116"`
- `"Guba" "Lorenz" "Sulsky" "2013" "well-posedness" "viscous-plastic" "eigenvalue" OR "divergence"`
- `"tanh" "1/(2K" "Hibler" OR "Lemieux" "2012" "regulariz"`
- `"degenerate" "high-strain" "Hibler" OR "tanh" "sea-ice" 2026`
- `"Chatta" "Khouider" "Well posedness of a regularized-Hibler" "linear" "degenerate" OR "drag-free" OR "no-drag"`
- `"Guba" "Lorenz" "Sulsky" "2013" "2D" OR "two dimensions" "Hibler" "ill-posed"`
- `"Well posedness of a regularized-Hibler" "degenerate" OR "high-strain" OR "infinite" OR "K" "tanh"`
- `"sea-ice" "Hibler" "linear well-posedness" OR "linearly well-posed" 2024 OR 2025 OR 2026`
- `site:arxiv.org "Hibler" "2026" OR "2025" "sea ice" OR "sea-ice"`
- `"tanh" "2K" "sea ice" OR "sea-ice" "well-posed" OR "ill-posed" OR "parabolic"`
- `"Lemieux" "tanh" "K" "Delta" "Hibler" "eigenvalue" OR "linearization" OR "degenerate"`
- `"Seinin" "Khouider" "Hibler" "tanh" OR "sea-ice" 2024 OR 2025 OR 2026`
- `"Chatta" "Khouider" "linear well-posedness" "2026" "JCP" OR "Journal of Computational Physics" "563"`
- Plus direct API checks: Crossref (`10.1016/j.jcp.2026.115116`, `10.22541/essoar.175309004.43816040/v1`, `10.22541/essoar.175157581.19836982/v1`, `10.1063/5.0152991`), OpenAlex (returned empty for DOI/search), arXiv API (`export.arxiv.org` returned 0 bytes, noted and replaced with `search_web` + direct `arxiv.org/abs/` and `/pdf/` fetches).

---

## 3. Exact Linearization and Spectral Structure

### 3.1 Exact $4\times 4 \to 3\times 3 + 1$ Decoupling
With $L M := 2 e^{-2} M^\circ + (\operatorname{tr} M) I$, where $M^\circ = M - \frac{1}{2}(\operatorname{tr} M) I$, we have $\Delta(D)^2 = D : L D$ and
$$\sigma(D, P) = P\left(f(\Delta) L D - \frac{1}{2} I\right).$$
Differentiating $\partial_t h + \nabla\cdot(hu) = 0$, $\partial_t A + \nabla\cdot(Au) = 0$, and $\rho h(\partial_t u + u\cdot\nabla u) = \nabla\cdot\sigma$ around a frozen state $(\bar h, \bar A, \bar D, \bar\omega)$ (with $\bar u(x_0)\cdot\nabla$ removed by passing to the comoving frame, which adds only a pure-imaginary scalar shift $i k\cdot \bar u(x_0) I$ leaving eigenvalues' real parts and operator norms invariant), the perturbations $(\tilde u, \tilde h, \tilde A) \propto \exp(i k \xi\cdot x)$ ($k = |k| \ge 0$, $\xi = (\cos\theta, \sin\theta)^T$) satisfy:
$$\partial_t \tilde h = -i k \bar h (\xi\cdot \tilde u) - \delta \tilde h, \qquad \partial_t \tilde A = -i k \bar A (\xi\cdot \tilde u) - \delta \tilde A,$$
$$\partial_t \tilde u = -k^2 \Gamma(\xi) \tilde u + i k b(\xi) \tilde P - L_{\text{bg}} \tilde u,$$
where $\tilde P = \frac{\bar P}{\bar h} \tilde h + C\bar P \tilde A$, $L_{\text{bg}} = \bar D + \bar\omega \begin{pmatrix} 0 & -1 \\ 1 & 0 \end{pmatrix}$ (with $L_{\text{bg}} = 0, \delta = 0$ in the principal symbol), and
$$b(\xi) = \frac{1}{\rho\bar h}\left(f(\bar\Delta) (L\bar D)\xi - \frac{1}{2}\xi\right).$$
The linear change of variables $(\tilde h, \tilde A) \mapsto (\tilde P, Q := \bar A\tilde h - \bar h\tilde A)$ is invertible with determinant $-\bar P(1 + C\bar A) = -B < 0$, and $Q$ satisfies $\partial_t Q = -\delta Q$ (completely decoupled!). Writing $p = \tilde P / \bar P$ and nondimensionalizing $\bar P/(\rho\bar h) = 1$ (keeping $\beta_A = B/\bar P = 1 + C\bar A \ge 1$; dimensional rates recover via multiplying $\bar P/(\rho\bar h)$ into $k^2$ and $B$), the $3\times 3$ principal symbol is
$$M(k, \theta) = \begin{pmatrix} -k^2 \Gamma(\theta) & i k b(\theta) \\ -i k \beta_A \xi^T & 0 \end{pmatrix}.$$

### 3.2 Exact Rank-One Factorization of $\Gamma(\xi)$
Define $f_0 := f(\bar\Delta)$ and $\alpha(\bar\Delta) := \frac{d}{d\Delta}(\Delta f(\Delta))\big|_{\bar\Delta} = f_0 + \bar\Delta f'(\bar\Delta)$. Differentiating $f(\Delta) L D$ yields
$$d_D\sigma[\tilde D] = \bar P\left(f_0\left[L\tilde D - \frac{(L\bar D:\tilde D) L\bar D}{\bar\Delta^2}\right] + \alpha \frac{(L\bar D:\tilde D) L\bar D}{\bar\Delta^2}\right).$$
Setting $\tilde D = y \odot \xi$ in the principal axes $\bar D = \operatorname{diag}(d_1, d_2)$ and defining $s_1 = (d_1+d_2) + e^{-2}(d_1-d_2)$, $s_2 = (d_1+d_2) - e^{-2}(d_1-d_2)$, and $v(\xi) = (s_1\xi_1/\bar\Delta,\, s_2\xi_2/\bar\Delta)^T$, we obtain the exact identity (verified symbolically in `verify_hibler.py`):
$$\Gamma(\xi) = f_0 G_0(\xi) + \alpha v(\xi) v(\xi)^T, \qquad G_0(\xi) = G_{\text{const}}(\xi) - v(\xi) v(\xi)^T, \qquad G_{\text{const}}(\xi) = e^{-2} I + \xi\xi^T,$$
with exact determinant (for $|\xi|=1$):
$$\det G_0(\xi) = \frac{4(d_1 \xi_2^2 + d_2 \xi_1^2)^2}{e^4 \bar\Delta^2}.$$
Hence:
- **If $\det\bar D > 0$** ($d_1 d_2 > 0$): $G_0(\xi) \succ 0$ uniformly over $\xi \in \mathbb{S}^1$.
- **If $\det\bar D \le 0$** ($d_1 d_2 \le 0$): $G_0(\xi)$ is positive semidefinite and vanishes precisely on the degenerate rays $d_1 \xi_2^2 + d_2 \xi_1^2 = 0$, with null vector $a = (d_1/\xi_1, d_2/\xi_2)^T$ satisfying $a \odot \xi = \bar D$, $a\cdot\xi = \delta = \operatorname{div}\bar u$, $|a|^2 = e^2(\bar\Delta^2 - \delta^2) > 0$, $v\cdot a = \bar\Delta$, and $b\cdot a = (\bar\Delta - \delta)/2 > 0$ (in plastic flow, dimensionlessly).
- **For the tanh smoother** $f(\Delta) = K\tanh x$ with $x = 1/(2K\Delta) > 0$:
  $$f_0 = K\tanh x = \frac{r(x)}{2\Delta}, \qquad \alpha(\Delta) = K(\tanh x - x\operatorname{sech}^2 x) = K\frac{\sinh(2x)-2x}{2\cosh^2 x} = \frac{r(x)(1-\mu(x))}{2\Delta} > 0,$$
  where $r(x) := \frac{\tanh x}{x} \in (0, 1]$ and $\mu(x) := \frac{2x}{\sinh 2x} \in (0, 1]$ (with $r = 1 - \frac{x^2}{3} + O(x^4)$, $1 - \mu = \frac{2}{3} x^2 + O(x^4)$, so $\alpha(\Delta) \sim \frac{1}{12 K^2 \Delta^3}$ as $x \to 0^+$). Thus $\Gamma_K(\xi) \succ 0$ strictly for every finite $\Delta > 0$ and fixed $K > 0$.

### 3.3 Exact Characteristic Cubic and Routh–Hurwitz Conditions
For $M(k,\theta)$, $\det(\lambda I - M) = \lambda^3 + a_2\lambda^2 + a_1\lambda + a_0 = 0$ with
$$a_2 = k^2\operatorname{tr}\Gamma, \qquad a_1 = k^2(k^2\det\Gamma - \beta_A \xi\cdot b), \qquad a_0 = -k^4 \beta_A \xi^T \operatorname{adj}(\Gamma) b.$$
For $\det\Gamma(\theta) > 0$, as $k \to \infty$ there are two parabolic roots $\lambda_{1,2} = -k^2\gamma_{1,2}(\theta) + O(1)$ and one finite root
$$\lambda_\infty(\theta) = \beta_A \xi^T \Gamma(\theta)^{-1} b(\theta) = \beta_A \frac{\xi^T \operatorname{adj}(\Gamma) b}{\det\Gamma}.$$
Using $\operatorname{adj}(\Gamma) = (\operatorname{tr}\Gamma) I - \Gamma$, the Routh–Hurwitz stability conditions for $\operatorname{Re}\lambda < 0$ (all $k > 0$) simplify to:
1. **(RH1)** $\operatorname{tr}\Gamma > 0$ (always holds for $\bar D \ne 0$).
2. **(RH2)** $\operatorname{RH2}_K := -\xi^T \operatorname{adj}(\Gamma) b > 0$ (equivalently $\lambda_\infty(\theta) < 0$ whenever $\det\Gamma > 0$).
3. **(RH3)** $\operatorname{RH3}_K := -\xi^T \Gamma b > 0$ (since $a_2 a_1 - a_0 = k^4[(\operatorname{tr}\Gamma)(k^2\det\Gamma - \beta_A\xi\cdot b) + \beta_A \xi^T\operatorname{adj}(\Gamma) b] = k^6(\operatorname{tr}\Gamma)\det\Gamma + k^4\beta_A(-\xi^T\Gamma b)$).

Parameterizing $\bar D$ by $\chi_D = \cos\psi = \delta/\bar\Delta$ and $(d_1-d_2)/(e\bar\Delta) = \sin\psi \ge 0$ ($\psi \in [0,\pi]$ since $d_1 \ge d_2$), setting $u_{1,2} = \cos\psi \pm e^{-1}\sin\psi$, and letting $c = \cos^2\theta \in [0, 1]$, $s = 1 - c$, we get the exact quadratic (verified symbolically):
$$\frac{2\bar\Delta}{r} \operatorname{RH2}_K(c) = \frac{2\mu\sin^2\psi}{e^2} c^2 - \frac{(2e\mu\sin\psi + r)\sin\psi}{e^3} c + \frac{e(1 - r\cos\psi) + r\sin\psi}{2e^3},$$
with exact discriminant
$$\operatorname{disc}_K = \frac{\sin^2\psi}{e^6}\Big[4e^2\mu^2\sin^2\psi + r^2 - 4e^2\mu(1 - r\cos\psi)\Big].$$

---

## 4. Proofs of Main Theorems

### 4.1 Theorem 1 (Plastic branch, $r = \mu = 1$)
- **If $\det\bar D > 0$:** $\Gamma(\xi) \ge \gamma_{\min} I \succ 0$ uniformly on $\mathbb{S}^1$. For $k \ge k_1$, set $\tilde y = y - \frac{i}{k}\Gamma^{-1} b p$ (uniformly invertible since $\|\Gamma^{-1} b\|/k \le C/k$). Then $(\partial_t + k^2\Gamma)\tilde y = -\beta_A(\Gamma^{-1} b)(\xi^T\tilde y) - \frac{i\beta_A}{k}(\Gamma^{-1} b)(\xi^T\Gamma^{-1} b) p$ and $\partial_t p = -i k \beta_A\xi^T\tilde y + \lambda_\infty p$. Taking $\frac{1}{2}\frac{d}{dt}(|\tilde y|^2 + |p|^2)$ and applying Cauchy–Schwarz to $k\beta_A|\tilde y||p| \le \frac{\gamma_{\min}}{2} k^2|\tilde y|^2 + \frac{\beta_A^2}{2\gamma_{\min}}|p|^2$ yields $\frac{d}{dt}(|\tilde y|^2+|p|^2) \le 2\omega_1(|\tilde y|^2+|p|^2)$ uniformly in $k \ge 1, \theta$, hence $\|e^{tM}\|_2 \le C_0 e^{\omega_1 t}$ for all $k \ge 0$ (since $\|M\| \le C$ on $k \in [0, 1]$).
  *Note on anisotropic biaxial divergence ($d_1 > d_2 > 0$):* at $\theta = 0$, $u_1 - 1 > 0$ for all $e > 0$ (since $\chi_D > \frac{e}{\sqrt{e^2+1}} > \frac{e^2-1}{e^2+1}$ for $e > 1/\sqrt{3}$, and $\frac{e^2-1}{e^2+1} < 0 < \chi_D$ for $e \le 1/\sqrt{3}$), so $\lambda_\infty(0) = \beta_A\bar\Delta (u_1 - 1)/(1 + e^{-2} - u_1^2) > 0$: well-posed with finite $O(1)$ exponential growth (e.g. $151.60$ for $d=(2, 0.5), e=2, \beta_A=21$).
- **If $\det\bar D \le 0$ and $\operatorname{div}\bar u < 0$:** Outside $|\theta - \theta_*| < \delta_0$, $\Gamma(\xi) \ge \gamma_{\min}(\delta_0) I$ and the same shift $\tilde y$ yields a uniform finite-time bound. Inside $|\theta - \theta_*| \le \delta_0$, diagonalize $\Gamma(\theta) = \operatorname{diag}(\gamma_a, \gamma_f)$ with $\gamma_f \ge \chi/2 > 0$ and $\gamma_a \ge 0$; at $\theta_*$, $b_a(\theta_*) = (\bar\Delta - \delta)/(2|a|) > 0$ and $-\beta_A \xi_a(\theta_*) = \beta_A|\delta|/|a| > 0$, so both remain uniformly strictly positive on $|\theta - \theta_*| \le \delta_0$ for small $\delta_0$. Set $\tilde y_f = y_f - \frac{i b_f}{k\gamma_f} p$; the energy $\mathcal{E} = |y_a|^2/b_a + |p|^2/(-\beta_A\xi_a) + |\tilde y_f|^2$ cancels both $O(k)$ cross terms involving $y_a$ and absorbs $O(k)|\tilde y_f||p|$ into $k^2\gamma_f|\tilde y_f|^2$, yielding $\frac{d}{dt}\mathcal{E} \le 2\omega_1\mathcal{E}$ uniformly for all $k \ge 1, |\theta - \theta_*| \le \delta_0$. Since $\mathcal{E} \asymp |y|^2 + |p|^2$, $\|e^{tM}\|_2 \le C_0 e^{\omega_1 t}$.
- **If $\det\bar D \le 0$ and $\operatorname{div}\bar u > 0$:** On the exact degenerate ray $a\odot\xi = \bar D$, $\lambda(k)$ satisfies $\lambda^2 = k^2(c_g^2 - c_\perp^2 \frac{\lambda}{\lambda + \chi k^2})$ with $c_g^2 = \frac{\beta_A}{2e^2}\frac{\delta}{\bar\Delta + \delta} > 0$, giving $\lambda_+(k) \sim c_g k \to +\infty$ (matching Gray 1999 and Kukavica & Lin 2026 eq. (6.3)).
- **If $\det\bar D < 0$ and $\operatorname{div}\bar u = 0$ (pure shear, $d_1 = -d_2 = d > 0$):** Set $\theta = \pi/4 + \epsilon$ and rotate to $\hat a = (1,-1)/\sqrt{2}, \hat f = (1,1)/\sqrt{2}$. Expanding to leading order (verified symbolically in `verify_hibler.py`):
  $$g_{ff} = \frac{e^2+1}{4de}, \quad g_{aa} = \frac{e^2+1}{4de}\epsilon^2, \quad g_{af} = \frac{1-e^2}{4de}\epsilon, \quad b_a = \frac{1}{2e}, \quad b_f = -\frac{1}{2}, \quad \xi_a = -\epsilon, \quad \xi_f = 1.$$
  Schur-eliminating the fast mode $y_f \approx \frac{ikb_f}{k^2 g_{ff}} p - \frac{g_{af}}{g_{ff}} y_a$ gives $g_{\text{eff}} = g_{aa} - g_{af}^2/g_{ff} = \frac{e \epsilon^2}{d(e^2+1)}$ and $\kappa_{\text{eff}} = 1 + g_{af}/g_{ff} = \frac{2}{e^2+1}$. Substituting $\epsilon = -s k^{-2/3}$ ($s > 0$) and $\lambda = \Lambda k^{2/3}$ yields
  $$\Lambda^2 + \tilde g_{\text{eff}} s^2 \Lambda - C_0 s = 0, \qquad \tilde g_{\text{eff}} = \frac{e}{d(e^2+1)}, \qquad C_0 = \kappa_{\text{eff}} b_a \beta_A = \frac{\beta_A}{e(e^2+1)}.$$
  Maximizing over $s > 0$ gives $s_{\max} = \frac{C_0}{2 \tilde g_{\text{eff}} \Lambda_{\max}} = \frac{2^{-1/3}}{e}[\beta_A d^2 (e^2+1)]^{1/3}$ and $\Lambda_{\max} = \left(\frac{C_0^2}{4 \tilde g_{\text{eff}}}\right)^{1/3} = \frac{2^{-2/3}}{e(e^2+1)^{1/3}}(\beta_A^2 d)^{1/3} > 0$ for all $e > 0, \beta_A > 0, d > 0$. (Dimensionally, $g_{\text{eff}} = \frac{\bar P e \epsilon^2}{\rho\bar h d(e^2+1)}$ and $C_0 = \frac{\bar P\beta_A}{\rho\bar h e(e^2+1)}$, giving $\Lambda_{\max} = \frac{2^{-2/3}}{e(e^2+1)^{1/3}}(\bar P\beta_A^2 d / (\rho\bar h))^{1/3}$ and $s_{\max} = \frac{2^{-1/3}}{e}[\beta_A d^2(e^2+1)(\rho\bar h/\bar P)]^{1/3}$.) Notice also that on the *exact* ray $\epsilon = 0$, $p(t) = e^{-\gamma_p t} p(0)$ with $\gamma_p = \beta_A |b_f|/g_{ff} = \frac{2de\beta_A}{e^2+1}$, driving $y_a(t) = i k b_a \frac{1-e^{-\gamma_p t}}{\gamma_p} p(0)$, so $\|e^{tM(k,\pi/4)}\|_2 / k \to \frac{1 - e^{-\gamma_p t}}{2e\gamma_p}$.
- **Bounded perturbations:** Adding $L_{\text{bg}}, \delta, \bar\omega$, or linear ocean drag is a bounded $O(1)$ perturbation $R$, preserving well-posedness ($\|e^{t(M+R)}\| \le C_0 e^{(\omega + C_0\|R\|)t}$) and leaving the $O(k)$ and $O(k^{2/3})$ instabilities unchanged.

### 4.2 Theorem 2 (Tanh smoother, fixed $K > 0$, high-strain limit $S \to \infty$)
Setting $\varepsilon := 1/(2KS\hat\Delta) \to 0^+$, $\kappa := k/S$, and $\tau := S t$ gives $t M_K(k,\theta; S\hat D) = \tau \widetilde M(\kappa,\theta; \hat D, \varepsilon)$, where $\widetilde M$ has parameters $r = \tanh\varepsilon/\varepsilon \in (0, 1]$ and $\mu = 2\varepsilon/\sinh(2\varepsilon) \in (0, 1]$.

1. **Exact boundary $\chi_c(e)$ for $\text{RH2}_K > 0$:**
   At $\varepsilon = 0$ ($r = \mu = 1$), $\operatorname{disc}_{\text{pl}} = \frac{\sin^2\psi}{e^6}[1 + 4e^2 x(1-x)]$ ($x = \cos\psi = \chi_D$). The vertex of $\text{RH2}_{\text{pl}}(c)$ is $c_* = \frac{1}{2} + \frac{1}{4e\sin\psi}$. Solving $1 + 4e^2 x(1-x) = 0$ gives $x_c = \frac{1 - \sqrt{1 + e^{-2}}}{2} < 0$; the condition $c_* \le 1$ is equivalent to $e \ge 1/\sqrt{3}$. For $0 < e \le 1/\sqrt{3}$, $c_* \ge 1$, so the minimum on $[0, 1]$ occurs at $c = 1$ ($\theta = 0$), where $\text{RH2}_{\text{pl}}(1) = -\frac{1}{2e^2}(u_1 - 1) > 0 \iff x < \frac{e^2-1}{e^2+1}$.
   *Extension to all $\varepsilon > 0$:* Write $t_r = \mu/r = \operatorname{sech}^2\varepsilon \in (0, 1]$. Then $\operatorname{disc}_K / (r^2\sin^2\psi/e^6) = 1 + 4e^2 t_r(x - 1/r + t_r(1-x^2)) \le 1 + 4e^2 t_r(x - 1 + t_r(1-x^2))$, which is strictly convex in $t_r$. Whenever $\chi_D \le \chi_c(e)$, we have $u_1 \le 1$ and hence $\text{RH2}_K(1) = \frac{1}{2e^2}(1 - r u_1) > 0$ for all $r < 1$. If $c_* = \frac{1}{2} + \frac{1}{4et_r\sin\psi} \ge 1$ then $\min_{c\in[0,1]}\text{RH2}_K(c) = \text{RH2}_K(1) > 0$; otherwise $t_r \in (t_0, 1]$ with $t_0 = \frac{1}{2e\sin\psi}$, where the convex bound is strictly negative at $t_0$ (since $c_*(t_0)=1 \implies \text{RH2}_K(1) > 0$) and $\le 0$ at $t_r = 1$ (with strict inequality for $r < 1$). Thus $\text{RH2}_K > 0$ for **all** $\theta$ and **all** $\varepsilon > 0$ whenever $\chi_D \le \chi_c(e)$.

2. **Elementary proof of $\text{RH3}_K \ge 0$ for all $\chi_D \le \chi_c(e)$ and all $\varepsilon \ge 0$:**
   With $u_\xi = u_1 c + u_2 s$ and $w_\xi = u_1^2 c + u_2^2 s$, Cauchy–Schwarz gives $u_\xi^2 \le w_\xi \le \max(u_1^2, u_2^2) \le 1 + e^{-2}$ (since $u_{1,2} = \cos\psi \pm e^{-1}\sin\psi$). Exact algebra (verified symbolically) gives
   $$2\cdot\frac{2\bar\Delta}{r}\operatorname{RH3}_K = (1 + e^{-2} - \mu u_\xi^2) - r u_\xi(1 + e^{-2} - \mu w_\xi).$$
   If $u_\xi \le 0$, both terms are $\ge 0$ (strictly $> 0$ for $\mu < 1$). If $u_\xi > 0$, using $w_\xi \ge u_\xi^2$ and $u_\xi \le u_1 \le 1$ gives $\ge (1 + e^{-2} - \mu u_\xi^2)(1 - r u_\xi) \ge e^{-2}(1 - r u_\xi) \ge 0$ (strictly $> 0$ for $r < 1$).

3. **Uniform-in-$(k, S, t \ge 0)$ bound for $\chi_D < \chi_c(e)$ (and $\chi_D = \chi_c(e)$ for $e > 1/\sqrt{3}$):**
   Because $\widetilde M(\kappa,\theta;\hat D,\varepsilon)$ satisfies (RH1)–(RH3) on $\kappa \in (0,\infty) \times \mathbb{S}^1 \times [0,\varepsilon_0]$ with $\sigma_1^{\text{plast}}(\hat D) < 0$:
   - For small $\kappa \in [0, \kappa_0]$: $i M_1$ is strictly hyperbolic (eigenvalues $0, \pm i\sqrt{-\beta_A\xi\cdot\tilde b}$ uniformly separated), and the $O(\kappa^2)$ term shifts them to $\operatorname{Re}\lambda \le 0$ with uniformly bounded eigenbasis condition number.
   - For compact $\kappa \in [\kappa_0, \kappa_1]$: all eigenvalues satisfy $\operatorname{Re}\lambda \le 0$ and any eigenvalue on $i\mathbb{R}$ (only the simple pair $\pm i\kappa\sqrt{\beta_A|b_2|}$ at uniaxial convergence $\varepsilon = 0, \theta = \pi/2$, or the simple $0$ mode at $\chi_D = \chi_c(e), e > 1/\sqrt{3}$) is simple, giving a uniform Kreiss bound $(\operatorname{Re} z)\|(zI - \widetilde M)^{-1}\|_2 \le C$.
   - For large $\kappa \ge \kappa_1$: away from degenerate rays, the slow-fast shift $\tilde y = y - \frac{i}{\kappa}\widetilde\Gamma^{-1}\tilde b p$ with $H = \operatorname{diag}(M_0, M_0, 1)$, $M_0 = 2\beta_A^2/(c_\infty\gamma_{\min})$ yields $H\widehat M + \widehat M^H H \preceq 0$ (verified in `mpmath` in Table 13!). Near degenerate rays (when $\det\hat D \le 0$), diagonalizing $\widetilde\Gamma = \operatorname{diag}(\gamma_a,\gamma_f)$ and defining $\hat p = p - \frac{i\beta_A\xi_f}{\kappa\gamma_f} y_f$, $\tilde y_f = y_f - \frac{i\tilde b_f}{\kappa\gamma_f} p$ with $H = \begin{pmatrix} 1/\tilde b_a & i a_c & 0 \\ -i a_c & 1/(-\beta_A\xi_a) & 0 \\ 0 & 0 & 1 \end{pmatrix}$ and $a_c = \frac{\eta_0(-\tilde b_f\xi_f)}{\kappa(1+\kappa\gamma_a)}$ yields $H\widehat M + \widehat M^H H \preceq 0$ uniformly in $\kappa \ge \kappa_1$, $|\theta - \theta_*| \le \delta_0$, $\varepsilon \in [0,\varepsilon_0]$ (verified in Table 13!). Note that at the exact boundary $\chi_D = \chi_c(e)$ for $e > 1/\sqrt{3}$, $\lambda_\infty(\theta_c, 0) = 0$ is a simple eigenvalue with $\widetilde\Gamma(\theta_c, 0) \succ 0$ and $\tilde b(\theta_c, 0) \ne 0$, giving a uniformly well-conditioned slow-fast splitting (numerically verified up to $S=10^4$ in Tables 12–14; *caveat*: the exact slow-fast Lyapunov proof for $\chi_D = \chi_c(e)$ itself uses the spectral projection onto the simple zero mode rather than a single constant $M_0$).

4. **Exact high-strain blowup formulas when uniform-in-$(k, S)$ boundedness fails:**
   - **Divergent ray ($\det\hat D \le 0,\, 0 < \chi_D < 1$):** At $\theta_*$, $\lambda_\infty = c_g^2/\mu_\alpha$ with $c_g^2 = \frac{\beta_A\delta}{2e^2(\bar\Delta+\delta)}$ and $\mu_\alpha = \alpha\frac{\bar\Delta^2}{e^2(\bar\Delta^2-\delta^2)} \sim \frac{1}{12 K^2\bar\Delta e^2(\bar\Delta^2-\delta^2)}$, giving
     $$\max_{k,\theta}\operatorname{Re}\lambda_K \sim 6\beta_A K^2 S^3 \hat\Delta^3 \chi_D(1-\chi_D) = 6\beta_A K^2 S^3 \hat\Delta\hat\delta(\hat\Delta - \hat\delta).$$
   - **Pure shear ($\det\hat D < 0,\, \chi_D = 0$, $d_1 = -d_2 = d = S/\sqrt{2}$):** Near $\theta_* = \pi/4 + \epsilon$, $\lambda_\infty(\epsilon) \sim \frac{-\beta_A\epsilon/e}{\alpha(1+e^{-2}) + 4 f_0 \epsilon^2}$. Optimizing over $\epsilon < 0$ gives $\epsilon_* \sim -\frac{\sqrt{e^2+1}}{4\sqrt{6} K d} = -\frac{\sqrt{e^2+1}}{4\sqrt{3} K S}$ and
     $$\max_{k,\theta}\operatorname{Re}\lambda_K \sim \frac{2\sqrt{6}\beta_A}{e^2\sqrt{e^2+1}} K d^2 = \frac{\sqrt{6}\beta_A}{e^2\sqrt{e^2+1}} K S^2.$$
   - **Convergent near-shear ($\chi_c(e) < \chi_D < 0$) and anisotropic biaxial divergence ($\det\hat D > 0,\, 0 < \chi_D < 1$):** $\max_\theta \lambda_{\infty,\text{plast}}(\theta;\hat D) > 0$, so $\max_{k,\theta}\operatorname{Re}\lambda_K \sim S \max_\theta\lambda_{\infty,\text{plast}}(\theta;\hat D) \propto S^1$.
   - **Isotropic biaxial divergence ($\chi_D = +1$, $d_1 = d_2 = d = S/\sqrt{2} > 0$):** $\sigma_K = -\frac{\bar P}{2}(1 - \frac{\tanh x}{x}) I \sim -\frac{\bar P}{96 K^2 d^2} I \prec 0$ and $\Gamma_K = (f_0 e^{-2} + \alpha) I \sim \frac{1}{4 e^2 d} I$ (for the longitudinal mode), so $\operatorname{Re}\lambda_K < 0$ everywhere ($\sim -O(S^{-1})$). However, at $k_* \sim 2e z_* \sqrt{d/t}$, the off-diagonal coupling $-i k \beta_A$ drives non-normal growth
     $$\sup_{k > 0} \|e^{t M_K(k,\theta; dI)}\|_2 \sim 2 c_z e \beta_A \sqrt{\frac{\bar P d t}{\rho\bar h}} = 2^{3/4} c_z e \beta_A \sqrt{\frac{\bar P S t}{\rho\bar h}}, \qquad c_z = \max_{z>0} \frac{1 - e^{-z^2}}{z} \approx 0.63817269 \;\; (z_* \approx 1.12091).$$
   - **Critical stress-free boundary ($\chi_D = \chi_c(e) = \frac{e^2-1}{e^2+1},\, 0 < e \le 1/\sqrt{3}$):** $\sigma_1^{\text{plast}} = 0$ at $\theta = 0$ while $G_{11} \sim \frac{1}{2e^2\bar\Delta}$, yielding $\sup_k\|e^{tM_K}\|_2 \sim c_z e \beta_A \sqrt{2\hat\Delta\bar P S t / (\rho\bar h)}$.
   - **With $O(S)$ lower-order terms (Formulation D):** Adding $-L_{\text{bg}}\tilde u - \delta\tilde p$ kills the $O(\sqrt{St})$ growth in isotropic biaxial divergence via $e^{-St}$ damping and stabilizes the narrow cone where $\lambda_{\infty,\text{plast}}(0; \hat D) < \operatorname{div}\hat u$ (for $e=2, \beta_A=21$: $\phi_{\text{full}} \in (42.0^\circ, 42.5^\circ)$), while destabilizing all $\operatorname{div}\hat u < 0$ and all $d_2 < 0$ at rate $O(S)$.

---

## 5. Reproduction Command and Verification Output

Run (single thread, zero external downloads, runtime $\approx 46\text{ s}$):
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 TMPDIR=$PWD/.tmp/PC-005189 \
    python3 submission/PC-005189/verify_hibler.py
```
This writes `submission/PC-005189/results.json`, `submission/PC-005189/summary_tables.txt`, and `submission/PC-005189/phase_diagram.png`.

Key converged verification results (all from `summary_tables.txt`; $e=2, \beta_A=21, K=1$ unless noted, 80-digit `mpmath` for high-$k$/high-$S$ checks):

- **Symbolic identities (`sympy`):** 9/9 passed (`G_0`, `det G_0`, `RH2_K`, `RH3_K`, `disc_K`, `disc_pl`, `alpha > 0`, pure-shear expansion, $4\times 4$ decoupling).
- **Plastic pure shear $k^{2/3}$ convergence** ($\Lambda_{\max} = 1.4020802408$, $s_{\max} = 1.8722180968$):
  - $k=10^2$: $0.8628251330$ (rel. err $3.85\times 10^{-1}$)
  - $k=10^4$: $1.3750364643$ ($1.93\times 10^{-2}$)
  - $k=10^6$: $1.4008204610$ ($8.99\times 10^{-4}$); full $4\times 4$ simple shear with $\bar\omega=1$ & $O(1)$ terms: $1.4008204282$ ($8.99\times 10^{-4}$)
  - $k=10^8$: $1.4020217573$ ($4.17\times 10^{-5}$)
  - $k=10^{10}$: $1.4020775262$ ($1.94\times 10^{-6}$)
  - $k=10^{12}$: $1.4020801148$ ($8.99\times 10^{-8}$)
- **Plastic pure shear exact ray** ($\theta=\pi/4$, $\operatorname{Re}\lambda = 0$ to $10^{-69}$): $\|e^M\|_2/k = 0.018613 \to 0.01488137 \to 0.01488095$ ($k=10^2,10^4,10^6$; exact limit $0.01488095$).
- **Plastic pure shear parameter sweep** ($k=10^9$): $e=0.5$ ($8.90262$ vs $8.90265$), $e=1/\sqrt{3}$ ($7.54580$ vs $7.54583$), $e=1$ ($3.80581$ vs $3.80583$), $e=2, C=0$ ($0.184201$ vs $0.184202$), $e=4$ ($0.466205$ vs $0.466212$).
- **Plastic divergent rays ($O(k)$):** uniaxial div. `1.1132640666` (rel. err `0.000` at $k=10^2,10^4,10^6$); mixed div. `0.926227 -> 0.967334 -> 0.967762` (pred `0.967766`, rel. err $4.47\times 10^{-6}$ at $k=10^6$).
- **Tanh pure shear $K d^2$** ($d = d_1 = -d_2 = S/\sqrt{2}$; pred `c_d = 11.5021737076`, i.e., `c_S = c_d/2 = 5.7510868538`): $d=10$: `9.6270` ($1.63\times 10^{-1}$), $10^2$: `11.3133` ($1.64\times 10^{-2}$), $10^3$: `11.4833` ($1.64\times 10^{-3}$), $10^4$: `11.5003` ($1.64\times 10^{-4}$), $10^5$: `11.5020` ($1.64\times 10^{-5}$). Angle-grid convergence at $d=100$: $N=21$: `11.30367`, $41$: `11.30864`, $81$: `11.31309`, $161$: `11.31309`.
- **Tanh divergent rays $K^2 S^3$** ($S=10,10^2,10^3,10^4$): uniaxial div. rel. err $4.72\times 10^{-3} \to 4.72\times 10^{-5} \to 4.72\times 10^{-7} \to 4.72\times 10^{-9}$ (pred `16.6277174175`); mixed div. $3.94\times 10^{-3} \to 3.93\times 10^{-5} \to 3.93\times 10^{-7} \to 3.93\times 10^{-9}$ (pred `22.7937837057`).
- **Tanh $O(S^1)$ blowup** ($S=10\to 10^4$): `aniso_div` ($\theta=0$) rel. err $9.22\times 10^{-3} \to 9.29\times 10^{-9}$ (pred `151.6024000690`); `mixed_conv_45p5` ($\phi=-45.5^\circ,\theta=139^\circ$) $2.43\times 10^{-1} \to 2.89\times 10^{-7}$ (pred `22.0424313143`).
- **Tanh non-normal $O(\sqrt{dt})$ blowup** ($d = 10\to 10^4$): `iso_div` ($d = d_1 = d_2 = S/\sqrt{2}$, `max_re` $< 0$) $\|e^M\|_2/\sqrt{d} = 49.83 \to 53.22 \to 53.57 \to 53.6027$ (pred `53.6065`, err $7.14\times 10^{-5}$); $e=0.5, \chi_c=-0.6$ ($\sigma_1=0$) $\|e^M\|_2/\sqrt{S} = 13.215 \to 13.265 \to 13.2703 \to 13.2708$ (pred `13.2709`, err $4.25\times 10^{-6}$).
- **Tanh bounded regimes ($\chi_D \le \chi_c(2)$):** $\sup_{k,\theta}\|e^M\|_2$ stays constant from $S=1$ to $S=10^4$: `iso_conv` `4.5518`, `uniaxial_conv` `4.9550`, `mixed_conv_60` `6.3749`, `mixed_conv_47` `8.5377`, `exact_chi_c_e2` `8.6333`. Kreiss $\mathcal{K}(0)$ grid convergence (`37x21x13 -> 73x31x19`): `mixed_conv_60` `3.2530 -> 3.2513`, `mixed_conv_47` `4.2876 -> 4.2945`, `exact_chi_c_e2` `4.3287 -> 4.3383`.
- **Lyapunov matrix verification ($H \succ 0$, $\max\operatorname{eig}(H\widehat M + \widehat M^H H) \le 0$):** all 9 checks pass (Region 3a in 80-digit `mpmath`: `-413.6`, `-162.8`, `-98.0`, `-26.9`, `-4.28`; Region 3b: `+2.00e-11` [float64 roundoff at exact $\gamma_a = 0$], `-0.379`, `-0.0388`, `-0.0325`).
- **Formulation D ($O(S)$ 0th-order terms, $e=2, \beta_A=21$):** $\phi=42.0^\circ$ (`lam_inf - div = +0.2745`) blows up (`28.2 -> 247.7 -> 1.10e24` at $S=10,100,1000$); $\phi=42.5^\circ$ (`-0.0267`) stays `20.76 -> 21.20 -> 21.21`; $\phi=45.0^\circ$ stays `14.68 -> 14.80 -> 14.80`.
- **Realistic dimensional Arctic sea-ice illustration** ($P_0=2.75\times 10^4\text{ N m}^{-2}$ so $P = P_0 \bar h$ has units $\text{N m}^{-1}$ as in Hibler 1979, $C=20, \rho=900\text{ kg m}^{-3}, \bar h=1\text{ m}, \bar A=1, e=2, K=2.5\times 10^8\text{ s}$): at $S=10^{-6}\text{ s}^{-1}$ ($K\bar\Delta=177$), pure-shear tanh peak rate is $1.44\times 10^{-3}\text{ s}^{-1}$ ($e$-fold $696\text{ s}$, $\lambda_{\text{half}} \approx 889\text{ m}$) and uniaxial-divergence peak rate is $1.04\text{ s}^{-1}$ ($e$-fold $0.96\text{ s}$); at $S=10^{-5}\text{ s}^{-1}$ ($K\bar\Delta=1768$), pure shear gives $0.144\text{ s}^{-1}$ ($7.0\text{ s}$, $\lambda_{\text{half}}\approx 2.8\text{ m}$) and uniaxial divergence gives $1.04\times 10^3\text{ s}^{-1}$ ($0.96\text{ ms}$).

---

## 6. Assumptions, Limitations, and What Remains Open

1. **Frozen coefficients only:** Non-frozen background velocity gradients $\bar u = L x$ induce time-dependent Kelvin–Orr wavevector advection $k(t) = (I - t L^T) k_0$, which can sweep perturbations across degenerate rays and is not treated here.
2. **Paywalled/blocked prior papers:** We did not obtain full text of Chatta & Khouider (JCP 2026, `10.1016/j.jcp.2026.115116`), Essoar 2025 (`10.22541/essoar.175309004.43816040/v1`, HTTP 403), or Chatta, Khouider & Kesri (JMP 2023, `10.1063/5.0152991`, HTTP 403); we relied on their Crossref abstracts, the full Oberwolfach Report 24/2025 PDF, and the full `arXiv:2612.31709` PDF. An independent verifier with journal access should check whether JCP 2026 defines a different limiting linearization (e.g., different scaling of $K$ vs $\Delta$ or a specific non-periodic boundary condition).
3. **Unresolved mathematical details / nonlinear problem:**
   - The proof for the exact boundary $\chi_D = \chi_c(e)$ ($e > 1/\sqrt{3}$) in Formulation B relies on the simple zero eigenvalue at $\theta_c$ plus numerical verification up to $S=10^4$; writing out the explicit uniform spectral-projection bound on a small neighborhood of $(\theta_c, \varepsilon=0, \kappa=\infty)$ is straightforward but not yet reduced to a single closed-form Lyapunov matrix.
   - Similarly, the Region 1 ($\kappa \le \kappa_0$) and Region 2 ($\kappa \in [\kappa_0,\kappa_1]$) Kreiss bounds rely on analytic perturbation theory / compactness of simple $i\mathbb{R}$ modes plus numerical Kreiss grid verification (no explicit closed-form numerical constant $C$ is computed).
   - Thickness/concentration diffusion, nonlinear ocean drag, thermodynamics, non-elliptic yield curves (Mohr–Coulomb, Tresca, parabolic lens), tensile cutoffs, pressure replacement, and nonlinear well-posedness of the diffusionless coupled system remain open.
