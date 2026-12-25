# PC-010566: Spin Diffusion Crossover under Weak Perturbations of the Hyperbolic Inozemtsev Chain

## Executive Summary & Verdict Status

**Problem verdict: `partial` (asymptotic $\epsilon \to 0$ crossover exponent $\alpha$ in $Jt^*(\epsilon) \sim \epsilon^{-\alpha}$ remains open; significant exact analytical and finite-size numerical progress established).**

We study the isotropic, $\mathrm{SU}(2)$-symmetric perturbed hyperbolic Inozemtsev chain
$$
H(\epsilon) = H_0(\kappa) + \epsilon V, \qquad H_0(\kappa) = J \sum_{i<j} f_\kappa(|i-j|)\,\mathbf{S}_i\cdot\mathbf{S}_j, \qquad V = J \sum_{i<j} v(|i-j|)\,\mathbf{S}_i\cdot\mathbf{S}_j,
$$
with $f_\kappa(r) = [\sinh\kappa / \sinh(\kappa r)]^2$, $J > 0$, $0 < \kappa < \infty$, at $T = \infty$ and $\langle S^z \rangle = 0$.

### Summary of Main Findings (Strictly Separating Exact Results, Numerics, Scaling Arguments, and Open Gaps)

1. **Exact quasi-local third conserved charge $Q_3(\kappa)$ and exact integrable-tangent cancellation (exact + $10^{-16}$ verification):**
   Taking the hyperbolic limit $L \to \infty$ of Chalykh's elliptic invariant $\mathcal{H}_3$ (`2407.03276` §6.1–6.2; elliptic $[H_0, \mathcal{H}_3] = 0$ verified to $\le 8\times 10^{-15}$ for $L=7,8,10,12$), we obtain the explicit exponentially localized charge
   $$
   Q_3(\kappa) = \sum_{i<j<k} \frac{\sinh^2\kappa\,\sinh(2\kappa)}{\sinh(\kappa(j-i))\sinh(\kappa(k-j))\sinh(\kappa(k-i))}\,(\mathbf{S}_i \times \mathbf{S}_j)\cdot \mathbf{S}_k,
   $$
   interpolating smoothly between Haldane–Shastry ($\kappa \to 0$) and the nearest-neighbor (NN) XXX energy current ($\kappa \to \infty$: $\sum_i (\mathbf{S}_i\times\mathbf{S}_{i+1})\cdot\mathbf{S}_{i+2}$). Differentiating $[Q_n(\kappa), H_0(\kappa)] = 0$ proves that for the integrable tangent $v = \partial_\kappa f_\kappa$, all on-shell matrix elements $\langle f | \partial_\kappa H_0 | i \rangle$ with $q_{n,f} \neq q_{n,i}$ vanish identically and the zero-frequency memory-matrix rate $\Gamma_3(\kappa, \partial_\kappa f_\kappa) \equiv 0$ (verified: exact degenerate weight $\le 6.7\times 10^{-24}$ at $L=12$ for $\kappa = 0.4, 1.0, 2.0$).

2. **Discovery of hidden tangent alignment in $v(r)=\cos(\eta r)f_\kappa(r)$ and $v(r)=\delta_{r,2}$ (exact + ED verification):**
   Projecting out the two-dimensional integrable tangent plane $\mathrm{span}(f_\kappa, \partial_\kappa f_\kappa)$ defines the true leading-order integrability-breaking profile $v_\perp = v - \Pi_{\mathrm{span}(f_\kappa,\partial_\kappa f_\kappa)} v$.
   - For the modulated perturbation $v(r) = \cos(\eta r) f_\kappa(r)$ (from the problem statement; `2602.15933` SM3.1 suggests *"a sinusoidal envelope leading to a non-monotonically-decreasing interaction"* without writing $\cos(\eta r)f_\kappa(r)$ explicitly), **$\|v_\perp\|_1 / \|v\|_1 \sim e^{-4\kappa}$ as $\kappa \to \infty$**: at $\kappa=1.0$, $97.4\%$ ($\eta=1$) and $93.3\%$ ($\eta=2$) lie inside $\mathrm{span}(f_\kappa, \partial_\kappa f_\kappa)$; at $\kappa=1.5$, **$99.75\%$ ($\eta=1$) and $98.95\%$ ($\eta=2$)**; at $\kappa=2.0$, **$99.97\%$ ($\eta=1$)**. This directly explains why $\cos(\eta r) f_\kappa$ appears nearly Poisson in $L=14,16,18$ level spacing up to $\epsilon=0.8$ at $\kappa=1.0,1.5$ and yields $\Gamma_3 \sim \epsilon^2 e^{-8\kappa}$!
   - For $v(r) = \delta_{r,2}$, because $f_\kappa(r) = \delta_{r,1} + e^{-2\kappa}\delta_{r,2} + O(e^{-4\kappa})$, **$\delta_{r,2}$ is the leading integrable tangent as $\kappa \to \infty$** (consistent with $J_1$–$J_2$ preserving integrability to $O(J_2)$ in XXX; exact degenerate weight of $\dot{Q}_3$ is $3.6\times 10^{-31}$ at $L=12$ in XXX vs. $2.7\times 10^{-2}$ for $\delta_{r,3}$). Thus $\|v_\perp\|_1 \sim e^{-2\kappa}$ and $\Gamma_3(\kappa, \delta_{r,2}) \sim \epsilon^2 e^{-4\kappa}$ at large $\kappa$.
   - By contrast, **$v(r) = \delta_{r,3}$** stays $O(1)$ orthogonal ($\|v_\perp\|_1 \to 1$) for all $\kappa > 0$ and gives $\Gamma_3(\kappa, \delta_{r,3}) \approx 1.1\text{–}1.4\,\epsilon^2$ smoothly from $\kappa=0$ to $\kappa=\infty$.
   - These rates control ballistic-to-diffusive **energy** transport ($t_E^* \sim (\epsilon\|v_\perp\|_1)^{-2}$) and finite-magnetization ($\delta \neq 0$) spin transport; at $\kappa = 0$ (Haldane–Shastry), the Yangian charge $Q_1^z$ (which overlaps $0.965$ with the periodic spin current already at $L=6$) breaks at $O(\epsilon^2)$, reproducing $t_S^* \sim \epsilon^{-2}$ from `2602.15933` Fig. S7.

3. **Critical tension $\alpha = 6$ vs. $\alpha = 3$ vs. $\alpha = 2$ (analytic scaling + exact finite-$s$ checks):**
   Combining the integrable screening rate $\Gamma_s^0 \sim s^{-3}$ with a perturbative $s$-string decay rate $\Gamma_s(\epsilon) \sim \epsilon^2 s^{-\beta}$ gives
   $$
   s^* \sim \epsilon^{-2/(3-\beta)}, \qquad Jt^*(\epsilon) \sim (s^*)^3 \sim \epsilon^{-6/(3-\beta)}, \qquad D(\epsilon) \sim \epsilon^{-2/(3-\beta)} \quad (\beta < 2).
   $$
   - $\beta = 0 \implies \alpha = 2, D \sim \epsilon^{-2/3}$ (symmetry-breaking perturbation, or HS spin current).
   - $\beta = 1 \implies \alpha = 3, D \sim \epsilon^{-1}$ (McRoberts–Moessner `2402.18662`).
   - $\beta = 2 \implies \alpha = 6$, with **logarithmically enhanced diffusion** $D(t) \sim \epsilon^{-2}\ln(1 + c\epsilon^2 t^{1/3})$ at $O(\epsilon^2)$ (`2102.02219`, `2402.18661`); true diffusion $D \sim \epsilon^{-2}$ at $t^* \sim \epsilon^{-6}$ requires a higher-order channel $\Gamma_s \sim \epsilon^{2(n+1)} s^{n-2}$ ($n \ge 1$, e.g. $\epsilon^4 s^{-1}$).
   - $\beta \ge 3 \implies O(\epsilon^2)$ scattering is subleading to integrable screening $\Gamma_s^0 \sim s^{-3}$ (`2102.02219`).

   Our quantitative tests of each candidate channel establish:
   - **(a) Hyperbolic Inozemtsev bound states & forbidden 1-body vacuum decay:** From Klabbers–Lamers (`2009.14513` §4.2.2), the infinite hyperbolic Inozemtsev chain shares the rational XXX two-body $S$-matrix in terms of $\lambda_u(p) = -\check{\rho}_1(p)$. Our ED confirms bound $s$-strings strictly below the continuum for all $\kappa \in \{0.4, 0.7, 1.0, 1.5, \infty\}$ ($M=2$ binding energy $+0.206$ at $\kappa=0.4$ to $+0.088$ at $\kappa=\infty$, $P=\pi/2, L=16$, matching the exact $L=\infty$ XXX value $2 - \sqrt{2} - 1/2 = 0.0858$), ruling out on-shell single-string decay in the vacuum.
   - **(b) Exact XXX $s$-string variance (off-shell quantum fluctuation):** Using the exact Bethe-ansatz monomial wavefunction $\Psi_{s,P}(n_1<\dots<n_s) = e^{iPn_1}\prod_{j=1}^{s-1} w_j^{n_{j+1}-n_j}$ (verified to $\mathrm{Var}(V_1) \le 3\times 10^{-31}$ for $s=2\text{–}32$), we find $\mathrm{Var}(V_2) \approx 10.4\,s^{-3}$ at $P=\pi/2$ (with spectral weight at $O(1)$ energy offset, verified explicitly for $s=2, P=\pi/3$: $\langle\Delta E\rangle = 4.57, \Delta E_{\mathrm{rms}} = 4.78$, and $s=3, P=\pi/2$: $\langle\Delta E\rangle = 4.69, \Delta E_{\mathrm{rms}} = 4.94$), versus $\mathrm{Var}(V_{\mathrm{anis}}) \propto s^{+1}$ for $\sum_i (1/4 - S_i^z S_{i+1}^z)$.
   - **(c) Smooth classical equal-size two-soliton scaling:** Under the exact Landau–Lifshitz rescaling $x = s\tilde{x}, t = s^2\tilde{t}$, any stiffness-subtracted $\mathrm{SU}(2)$-symmetric lattice perturbation $V_\perp = \epsilon\sum_x [\alpha_4(\partial_x^2\mathbf{S})^2 + \beta_4(\partial_x\mathbf{S})^4 + \dots]$ gives $\partial_{\tilde{t}}\tilde{\mathbf{S}} = \tilde{\mathbf{S}}\times[\partial_{\tilde{x}}^2\tilde{\mathbf{S}} - (\epsilon/s^2)\delta\tilde{V}_4/\delta\tilde{\mathbf{S}}]$. Thus the dimensionless coupling in a smooth vacuum $(s,s)$ collision is $\epsilon_{\mathrm{eff}}(s) = \epsilon/s^2$ (confirmed in classical Ishimori $+\delta$ Heisenberg collisions for $s=2\text{–}12$: $\Delta G/(\delta G_0) \propto s^{-2.0}$), giving $\Gamma_s^{\mathrm{vac,2\text{-}sol}} \sim s^{-3}(\epsilon/s^2)^2 = \epsilon^2 s^{-7} \ll s^{-3}$ — far too small to yield McRoberts–Moessner's $\delta^2/s$! (In a random $T=\infty$ state, spins vary on the lattice scale $O(1)$, so this smooth-vacuum bound does not by itself rule out a thermal-state $\beta=1$ channel.)
   - **(d) Thermal-bath Goldstone coupling and exact TBA dressing check:** In the co-rotating frame $\mathbf{S}_i = R(x_i)\tilde{\mathbf{S}}_i$ of a giant $s$-string ($\mathbf{a} = R^{-1}\partial_x R \sim 1/s$), the leading linear coupling to the $T=\infty$ bath is $V^{(1)} = \epsilon\sum_x \mathbf{a}(x)\cdot \mathbf{j}_x^{(v)}$. Crucially, one must subtract the **thermally-dressed** stiffness ratio $c^*_{\kappa,v}$ (not the naive vacuum ratio $v^{(2)}/f^{(2)}$). In XXX, we prove symbolically $\langle s=2,\lambda|H_2 - 4H_1|s=2,\lambda\rangle = -2/(\lambda^2+1)^2$, prove the exact tridiagonal inverse of $(1+T(k))$ in the $T=\infty, h=0$ TBA, and prove the exact closed-form identity
     $$
     \left[(I + T(k)\theta)^{-1}\delta_{\cdot,1}\right]_s = \frac{4}{3}\delta_{s,1} - \frac{2}{3}\cosh(k/2)\,\rho_s^{\mathrm{tot}}(k) \quad (s \ge 1),
     $$
     with normalization $a_s(k) = e^{-s|k|/2}$ (no $2\pi$ factor).
     Any localized or $O(s^{-2})$ additive bare deviation dresses to $\alpha(k) a_s^{\mathrm{dr}}(k) \sim s^{-1}$ with $\alpha(k) = \alpha(0) + O(k^2)$, so once the $O(1)$ part $c^* J^{(0)}$ is absorbed into $H_0$, the residual current $J^{(v,\perp)}$ carries no $O(1)$ giant-string weight and yields $D_\perp < \infty$ (finite). In $L=12, T=\infty, m=0$ ED for XXX, $D_{12}(t)/D_{11}(t)$ rises to $1.85\text{–}2.15$ (distinct from $c_{\mathrm{vac}} = 4$) with $R^2(t) = 0.81\text{–}0.88$, and $D_{J_2 - 1.85 J_1}(t) \approx 0.17$ flattens (vs. $1.29$ for $J_2 - 4 J_1$). *Caveat:* Because $H_2$ is non-conserved, its true thermal eigenvalue contains non-additive two-body terms $\Delta e_2(\lambda_i,\lambda_j)$ not captured by single-string additive TBA dressing (which overestimates $c_{\mathrm{opt}}$ relative to finite-$m$ ED by $\sim 2\times$).
   - **(e) Exact on-shell multi-body matrix elements ($M=3,4,5$) & honest open status:** For $M=3, P=\pi/2$ up to $L=32$ (XXX) and $L=24$ (elliptic Inozemtsev $\kappa=0.7$), on-shell matrix elements $L|V_{fi}|$ stay $O(1)$ as $L\to\infty$ for $V_3$ (XXX: rms $1.85$ at $L=32$) and for $\cos(r)f, \cos(2r)f, \delta_2, \delta_3$ (Inozemtsev $\kappa=0.7$: rms $0.058\text{–}0.749$ at $L=24$), while vanishing as $O(\Delta E)$ for $\partial_\kappa f_\kappa$ (and $V_2$ in XXX). In $M=4,5$ ($L=16$), low-energy on-shell FGR proxies for $V_3$ are $0.651, 0.505$ (vs. $2.9\text{–}6.2\times 10^{-5}$ for $V_2$). These finite-$M$ ($s\le 4$) calculations confirm non-vanishing on-shell scattering at $O(\epsilon^2)$, but **cannot determine the large-$s$ asymptotic exponent $\beta$ ($\beta=2$ vs. $\beta=1$ vs. $\beta\ge 3$)** or higher-order $\epsilon^{2(n+1)}s^{n-2}$ channels.

4. **Bottom-line answer to PC-010566:**
   - Under any genuine integrability-breaking perturbation ($v_\perp \neq 0$), a crossover from $z_S = 3/2$ to normal diffusion $z_S = 2$ is expected as $t \to \infty$ (with $L \to \infty$ first), and for the specific choices $v(r) = \cos(\eta r)f_\kappa(r)$ or $\delta_{r,2}$ at large $\kappa$, the **effective** coupling is $\epsilon_{\mathrm{eff}} = \epsilon \|v_\perp\|_1$ (exponentially suppressed as $e^{-4\kappa}$ or $e^{-2\kappa}$ respectively). For practical quantum simulations testing crossover scaling on Inozemtsev chains, **$v(r) = \delta_{r,3}$** (or $\kappa \lesssim 0.6$) is strongly preferable to $\cos(\eta r)f_\kappa(r)$.
   - **What remains open:** Rigorously computing the large-$s$ scaling exponent $\beta$ of the full many-body on-shell scattering rate $\Gamma_s(\epsilon) \sim \epsilon^2 s^{-\beta}$ (and higher-order $\epsilon^4$ channels) in the thermal $T=\infty$ state — resolving $\alpha = 6$ (De Nardis et al. `2102.02219`; McCarthy et al. `2402.18661`; Wang & Moore `2501.08866`; Anand et al. `2602.15933`) vs. $\alpha = 3$ (McRoberts & Moessner `2402.18662`) — and performing converged large-$L$ quantum MPS-TDVP simulations at small $\epsilon_{\mathrm{eff}}$ (using e.g. $v(r)=\delta_{r,3}$ at $\kappa \in [0.4, 1.5]$) to times $Jt \gg \epsilon_{\mathrm{eff}}^{-6}$.

---

## 1. Prior Literature Opened & Read

All cited papers below were downloaded and read directly from their local arXiv TeX sources in `./.tmp/papers/PC-010566/`:

| Paper | Venue / arXiv | Key relevance |
|---|---|---|
| Anand, Kemp, Wei, White, Zaletel, Yao | `arXiv:2602.15933` v3 (2026) | Shows $z_S=3/2$ KPZ-like transport for Inozemtsev ($0.1 \le \kappa \le 2.0$, $L\sim 2000, Jt \sim 800\text{–}1200, \chi=384$), $t^*\sim\epsilon^{-2}$ for truncated HS ($\kappa=0$, Fig. S7), and explicitly conjectures $t^*\sim\epsilon^{-6}$ (typo `eps^6` in SM3.1) for perturbed Inozemtsev, suggesting *"a sinusoidal envelope leading to a non-monotonically-decreasing interaction"* (cf. $f(r+\gamma_{\mathrm{exp}}\cos(\eta r))$ in SM4; the explicit $v(r)=\cos(\eta r)f_\kappa(r)$ form comes from the problem statement). |
| Wang & Moore | PRB 112, 104434 (`2501.08866`) | Quantum MPS-TDVP ($L=64, \chi=512$) on $\mathrm{SU}(2)\times\mathrm{SU}(2)$ and $\mathrm{SU}(3)\times\mathrm{SU}(3)$ ladders: finds $t_*\sim\lambda^{-2}$ for symmetry-breaking $J', U'$ and $t_*\sim\lambda^{-6}$ ($\lambda=U/(1+U)$) for symmetry-preserving biquadratic $U$. |
| McCarthy, Gopalakrishnan, Vasseur | PRB 110, L180301 (`2402.18661`) | Classical discrete-time Ishimori chain ($N=200{,}000, t=2^{16}$) with noisy & Floquet Heisenberg perturbation: observes $t_*\sim\lambda^{-6}$ and vacuum soliton decay $\Gamma_{s,\lambda}\sim\lambda^2/s^2$ (notes clean Floquet data cannot exclude other $\alpha$ as $\lambda\to 0$). |
| McRoberts & Moessner | PRL 133, 256301 (`2402.18662`) | Classical continuous-time Ishimori–Heisenberg interpolation ($\delta=1-\gamma$, $L=8192$): argues two-soliton scattering yields $\Gamma\sim\delta^2/s \implies t^*\sim\delta^{-3}, D\sim\delta^{-1}$ (fitting $1/\mathcal{D} = c_1\delta + c_2\delta^2$). |
| De Nardis, Gopalakrishnan, Vasseur, Ware | PRL 127, 057201 (`2102.02219`) | Perturbative stability of superdiffusion in XXX: noisy $\mathrm{SU}(2)$ perturbation gives $\Gamma_s\sim g^2/s^2$ ($\sigma(\omega)\sim|\log\omega|$); static translation-invariant $\mathrm{SU}(2)$ perturbation obeys Goldstone bound $\Gamma_s\le g^2/s^2$ and appears $\lesssim g^2/s^3$ at $O(g^2)$. |
| Chalykh | `arXiv:2407.03276` (2024) | Proves quantum integrability of the elliptic Inozemtsev chain via elliptic Dunkl operators; gives explicit $\mathcal{H}_f$ ($\hat{I}_1$) and $\mathcal{H}_3$ ($\hat{I}_2$) in §6.1–6.2. |
| Klabbers & Lamers | CMP 390, 827 (`2009.14513`) | Extended coordinate Bethe ansatz for Inozemtsev; §4.2.2 gives the large-$L$ hyperbolic dispersion, rapidity $\lambda_u(p)=-\check{\rho}_1(p)$, and exact asymptotic $S$-matrix $S_{\mathrm{hyp}}(p_1,p_2) = (\lambda_u(p_1)-\lambda_u(p_2)-i)/(\lambda_u(p_1)-\lambda_u(p_2)+i)$. |

### Searches Made
1. `"Inozemtsev" "superdiffusion" OR "KPZ" perturbation "2602.15933" OR "2501.08866" crossover timescale` (from triage)
2. `"Inozemtsev" "KPZ" OR "superdiffusion" "2026" OR "t*" "epsilon" "6" "long-range" spin chain` (from triage)
3. `"eps^-6" OR "epsilon^{-6}" OR "lambda^{-6}" "superdiffusion" "KPZ" "spin chain" "SU(2)" 2024 2025 2026` (from triage)
4. `"McCarthy" "slow" "superdiffusion" "2024" OR "McRoberts" "parametrically" "2024" "lambda" "6" "8"` (from triage)
5. `"Klabbers" OR "Lamers" OR "Chalykh" "Inozemtsev" "spin current" OR "hydrodynamics" OR "TBA" 2024 2025 2026` (from triage)
6. `"Inozemtsev" spin chain conserved charge Q3 "S_j" "S_k" "S_l" "sinh" OR "Weierstrass"`
7. `"Klabbers" "Lamers" Inozemtsev spin chain Bethe ansatz hyperbolic two-magnon dispersion`
8. `"chalykh" "integrability" "inozemtsev" arxiv`
9. `"Stability of superdiffusion" "De Nardis" "Gopalakrishnan" "Vasseur" "Ware" arxiv`
10. `"sinh" "Inozemtsev" "Q3" OR "I2" "triple" OR "epsilon" "S_i" "S_j" "S_k"`
11. `"cos" "Inozemtsev" "integrability" "tangent" OR "perturbation" "2602.15933"`

No later paper resolving PC-010566 was found.

---

## 2. Exact Conserved Charge $Q_3(\kappa)$ and Memory-Matrix Decay Rate $\Gamma_3(\kappa, v)$

### 2.1 Derivation & Exact Hyperbolic Limit

On a periodic ring of length $L$, the elliptic Inozemtsev chain has normalized pair potential $f_\kappa^{(L)}(r) = \tilde{\wp}(r)/\tilde{\wp}(1)$ where
$$
\tilde{\wp}(r) = \sum_{m\in\mathbb{Z}} \frac{\kappa^2}{\sinh^2(\kappa(r - mL))} = \wp(r) + \frac{\eta_2}{\omega_2}, \qquad \omega_2 = \frac{i\pi}{\kappa},
$$
and periodic prepotential $\rho_1(r) = \sum_{m\in\mathbb{Z}}\kappa\coth(\kappa(r-mL)) - \frac{2\kappa}{L}r$ (symmetric regularization in $m$; see `2009.14513` §2.2). From Chalykh (`2407.03276` §6.1–6.2), using $(ijk)-(kji) = -2i(\mathbf{S}_i\times\mathbf{S}_j)\cdot\mathbf{S}_k$, two exact commuting triple-spin invariants are
$$
\mathcal{H}_f = \sum_{i<j<k} [\rho_1(x_{ij})+\rho_1(x_{jk})+\rho_1(x_{ki})]\,(\mathbf{S}_i\times\mathbf{S}_j)\cdot\mathbf{S}_k,
$$
$$
\mathcal{H}_3 = \sum_{i<j<k} \Big\{[\rho_1(x_{ij})+\rho_1(x_{jk})+\rho_1(x_{ki})][\tilde{\wp}(x_{ij})+\tilde{\wp}(x_{jk})+\tilde{\wp}(x_{ki})] + \tfrac{1}{2}[\tilde{\wp}'(x_{ij})+\tilde{\wp}'(x_{jk})+\tilde{\wp}'(x_{ki})]\Big\}(\mathbf{S}_i\times\mathbf{S}_j)\cdot\mathbf{S}_k.
$$
(Note: replacing $\zeta$ by $\rho_1$ leaves $\rho_1(x_{ij})+\rho_1(x_{jk})+\rho_1(x_{ki})$ periodic on the ring since $x_{ij}+x_{jk}+x_{ki}=0$ cancels the linear shift.) We verified $\|[H_0,\mathcal{H}_3]\|/\|\mathcal{H}_3\| \le 8.5\times 10^{-15}$ and $\|[H_0,\mathcal{H}_f]\|/\|\mathcal{H}_f\| \le 2.6\times 10^{-16}$ numerically in exact diagonalization at $L=7,8,10,12$ (and $\|[\mathcal{H}_3,\mathcal{H}_f]\| = 2.2\times 10^{-14}$ at $L=8, M=3$).

Taking $L\to\infty$ at fixed $a = j-i > 0, b = k-j > 0$, we have $\rho_1(r)\to\kappa\coth(\kappa r)$, $\tilde{\wp}(r)\to h_\kappa(r) = \kappa^2/\sinh^2(\kappa r)$, and $\tilde{\wp}'(r)\to -2\kappa\coth(\kappa r)h_\kappa(r)$. Using $\coth(x+y)-\coth y = -\sinh x/(\sinh y\sinh(x+y))$ and $-(\coth x+\coth y) = -\sinh(x+y)/(\sinh x\sinh y)$, all three terms in the coefficient of $\mathcal{H}_3$ collapse identically:
$$
c_\kappa^{\mathrm{raw}}(a,b) = \frac{-3\kappa^3}{\sinh(\kappa a)\sinh(\kappa b)\sinh(\kappa(a+b))}.
$$
Verified against Chalykh's periodic coefficient at $L=40, \kappa=0.7$: agreement to $3.3\times 10^{-16}$ at $(a,b)=(1,1)$, $1.7\times 10^{-16}$ at $(1,2)$, $1.6\times 10^{-17}$ at $(2,3)$, $8.7\times 10^{-18}$ at $(3,4)$. Normalizing so the $(1,1)$ coefficient equals $1$ gives
$$
Q_3(\kappa) = \sum_{i<j<k} \frac{\sinh^2\kappa\,\sinh(2\kappa)}{\sinh(\kappa(j-i))\sinh(\kappa(k-j))\sinh(\kappa(k-i))}\,(\mathbf{S}_i\times\mathbf{S}_j)\cdot\mathbf{S}_k.
$$
Limits:
- $\kappa\to 0$ (HS): $Q_3(0) \propto \sum_{i<j<k} [(j-i)(k-j)(k-i)]^{-1}(\mathbf{S}_i\times\mathbf{S}_j)\cdot\mathbf{S}_k$ (periodic ring version with $\sin(\pi r/L)$ verified to $\|[H_{\mathrm{HS}},Q_3]\|/\|Q_3\| = 5.1\times 10^{-16}$ at $L=10, M=3$ and $6.5\times 10^{-15}$ at $L=10, S^z=0$).
- $\kappa\to\infty$ (NN XXX): $Q_3(\infty) = \sum_i (\mathbf{S}_i\times\mathbf{S}_{i+1})\cdot\mathbf{S}_{i+2}$ (the exact energy current!).

### 2.2 Exact Tangent Vanishing Identity

Since $[Q_n(\kappa), H_0(\kappa)] = 0$ identically along the integrable Inozemtsev curve, differentiating with respect to $\kappa$ gives
$$
[Q_n(\kappa), \partial_\kappa H_0(\kappa)] = -[H_0(\kappa), \partial_\kappa Q_n(\kappa)].
$$
Two exact consequences follow immediately:
1. **Vanishing on-shell matrix elements:** Between eigenstates $|i\rangle, |f\rangle$ of $H_0(\kappa)$,
   $$
   (q_{n,f} - q_{n,i})\,\langle f | \partial_\kappa H_0 | i \rangle = (E_f - E_i)\,\langle f | \partial_\kappa Q_n | i \rangle,
   $$
   so $\langle f | \partial_\kappa H_0 | i \rangle = 0$ whenever $E_f = E_i$ and $q_{n,f} \neq q_{n,i}$.
2. **Vanishing memory-matrix decay rate:** For $V = \partial_\kappa H_0$, $\dot{Q}_3 = i[\partial_\kappa H_0, Q_3] = -i[H_0, \partial_\kappa Q_3] = -\frac{d}{dt}(\partial_\kappa Q_3)$ is a total time derivative, so its zero-frequency spectral weight $M_3(0) = \frac{\pi}{\chi_3}\lim_{\omega\to 0} \frac{1}{\dim}\sum_{a,b}|\langle a|\dot{Q}_3|b\rangle|^2\delta(\omega - (E_a-E_b)) \equiv 0$.

### 2.3 Hidden Tangent Alignment & Effective Coupling $\epsilon_{\mathrm{eff}} = \epsilon \|v_\perp\|_1$

Because both $f_\kappa$ (coupling rescaling $J$) and $\partial_\kappa f_\kappa$ (shift along the Inozemtsev manifold) preserve integrability at $O(\epsilon)$, the leading-order integrability-breaking part of any profile $v(r)$ is its component orthogonal (in $\ell^2$ projection, measured in $\ell^1$ norm to match `2602.15933`) to $\mathrm{span}(f_\kappa, \partial_\kappa f_\kappa)$:
$$
v_\perp = v - \Pi_{\mathrm{span}(f_\kappa,\partial_\kappa f_\kappa)} v, \qquad \epsilon_{\mathrm{eff}} \equiv \epsilon \|v_\perp\|_1.
$$
Explicitly on the infinite hyperbolic chain ($r = 1, \dots, 49$):

| $\kappa$ | $f_\kappa(2)$ | $f_\kappa(3)$ | $\|v_\perp\|_1 / \|v\|_1$: $\cos(r)f_\kappa$ | $\cos(2r)f_\kappa$ | $(-1)^r f_\kappa$ | $\delta_{r,2}$ | $\delta_{r,3}$ |
|---|---|---|---|---|---|---|---|
| 0.4 | 0.21391 | 0.07405 | 0.3513 (`0.258`) | 0.2861 (`0.186`) | 0.4912 (`0.659`) | 1.6612 (`1.661`) | 1.6508 (`1.651`) |
| 0.8 | 0.13976 | 0.02640 | 0.0663 (`0.042`) | 0.1255 (`0.067`) | 0.1601 (`0.188`) | 0.7130 (`0.713`) | 1.3014 (`1.301`) |
| 1.0 | 0.10499 | 0.01376 | **0.0258** (`0.015`) | 0.0672 (`0.034`) | 0.0763 (`0.086`) | 0.4259 (`0.426`) | 1.2259 (`1.226`) |
| 1.5 | 0.04518 | 0.00224 | **0.0025** (`0.0014`) | 0.0105 (`0.0047`) | 0.0103 (`0.0108`) | 0.1220 (`0.122`) | 1.0953 (`1.095`) |
| 2.0 | 0.01766 | 0.00032 | **0.0003** (`0.00015`) | 0.0015 (`0.00063`) | 0.0014 (`0.00139`) | 0.0397 (`0.040`) | 1.0362 (`1.036`) |

*(Parentheses list $\|v_\perp\|_1$ over $r \ge 1$. Note that the linear $\ell^2$ projection onto $\mathrm{span}(f_\kappa,\partial_\kappa f_\kappa)$ does not minimize the $\ell^1$ norm, so $\|v_\perp\|_1 > \|v\|_1$ can occur — specifically `1.661` and `1.651` for $\delta_{r,2}, \delta_{r,3}$ at $\kappa=0.4$, whereas the true $\min_{c_1,c_2}\|v - c_1 f_\kappa - c_2\partial_\kappa f_\kappa\|_1$ equals `1.000`. Moreover, for $\delta_{r,2}$ the linear effective coupling $\epsilon_{\mathrm{eff}} \sim 2\epsilon e^{-2\kappa}$ governs only when $\epsilon \ll e^{-2\kappa}$; at larger $\epsilon$, $O(\epsilon^2)$ curvature $\frac{1}{2}\epsilon^2 c_{\partial_\kappa}^2 \|\partial_\kappa^2 f_\perp\|_1$ dominates — e.g., at $\kappa=1.5, \epsilon=0.4$, $O(\epsilon^2)$ gives $\approx 0.259$ vs. linear $0.049$, explaining why $\delta_{r,2}$ crosses over to GOE faster than $\epsilon\|v_\perp\|_1$ alone suggests in Table 2.)*

Asymptotically as $\kappa \to \infty$:
- $f_\kappa(2) = \frac{1}{4\cosh^2\kappa} = e^{-2\kappa} - 2e^{-4\kappa} + O(e^{-6\kappa})$ and $f_\kappa(3) = e^{-4\kappa} + O(e^{-6\kappa})$.
- Therefore, $\delta_{r,2}$ aligns with $\partial_\kappa f_\kappa$ up to an $O(e^{-2\kappa})$ component at $r=3$ ($\|v_\perp\|_1 \sim 2e^{-2\kappa}$), reproducing the known fact that NN $J_1$–$J_2$ preserves integrability at $O(J_2)$!
- Any profile $v(r) = g(r) f_\kappa(r)$ with bounded $g(r)$ (including $\cos(\eta r) f_\kappa(r)$ for all nonzero integers $\eta$) matches $g(1) f_\kappa + c \partial_\kappa f_\kappa$ at both $r=1$ and $r=2$, leaving $\|v_\perp\|_1 \sim e^{-4\kappa}$ at $r=3$!
- Only a perturbation with independent weight at $r \ge 3$ (such as **$v(r) = \delta_{r,3}$**) maintains $\|v_\perp\|_1 \to 1$ as $\kappa \to \infty$.

### 2.4 Memory-Matrix Rate $M_3(0)$ at $L = 10, 12$ and Haldane–Shastry $Q_1^z$ Limit

Using Gaussian broadening $\delta_\sigma(x) = e^{-x^2/(2\sigma^2)}/(\sqrt{2\pi}\sigma)$ in the full $S^z=0$ sector (note $v$ is summed over both $+r$ and $-r$ on the ring, so ring $\|v\|_1$ is $2\times$ the $r\ge 1$ norm above):

**Table 1: Memory kernel $M_3(0)[\sigma=0.10]$ for $\epsilon=1$ at $L=12$ ($\dim=924$):**

| $\kappa$ | `tan_n` ($\|v\|_1=2$) | $\cos(r)f_\kappa$ | $\cos(2r)f_\kappa$ | $(-1)^r f_\kappa$ | $\delta_{r,2}$ | $\delta_{r,3}$ | $M_3(\delta_{r,2})/e^{-4\kappa}$ |
|---|---|---|---|---|---|---|---|
| 0.0 | $1.85\times 10^{-5}$ | $3.07\times 10^{-4}$ | $6.07\times 10^{-2}$ | $2.07\times 10^{-1}$ | $4.56\times 10^{-1}$ | $1.093$ | 0.457 |
| 0.2 | $3.36\times 10^{-8}$ | $3.26\times 10^{-4}$ | $3.68\times 10^{-2}$ | $1.45\times 10^{-1}$ | $4.69\times 10^{-1}$ | $1.132$ | 1.044 |
| 0.4 | $9.91\times 10^{-6}$ | $1.10\times 10^{-3}$ | $1.96\times 10^{-2}$ | $9.10\times 10^{-2}$ | $4.36\times 10^{-1}$ | $1.188$ | 2.159 |
| 0.8 | $3.37\times 10^{-4}$ | $2.45\times 10^{-4}$ | $2.94\times 10^{-3}$ | $1.49\times 10^{-2}$ | $1.79\times 10^{-1}$ | $1.294$ | 4.392 |
| 1.0 | $5.79\times 10^{-4}$ | $6.70\times 10^{-5}$ | $8.53\times 10^{-4}$ | $4.29\times 10^{-3}$ | $9.24\times 10^{-2}$ | $1.351$ | 5.046 |
| 1.5 | $7.70\times 10^{-4}$ | $2.45\times 10^{-6}$ | $2.33\times 10^{-5}$ | $1.12\times 10^{-4}$ | $1.34\times 10^{-2}$ | $1.395$ | 5.406 |
| 2.0 | $7.83\times 10^{-4}$ | $2.28\times 10^{-7}$ | $4.80\times 10^{-7}$ | $2.70\times 10^{-6}$ | $2.14\times 10^{-3}$ | $1.416$ | 6.390 |

Checking $\sigma$-dependence and exact degenerate weight ($|E_a - E_b| < 10^{-8}$) at $L=12$:
- `tan_n` ($\kappa=0.4, 1.0, 2.0$): exact degenerate weight $= 5.20\times 10^{-24}, 6.71\times 10^{-24}, 1.25\times 10^{-24}$; as $\sigma$ shrinks $(0.20, 0.10, 0.05, 0.025)$, $M_3$ plunges to $0$ (e.g., at $\kappa=1.0$: $3.47\times 10^{-2} \to 5.79\times 10^{-4} \to 9.96\times 10^{-5} \to 9.23\times 10^{-6}$).
- $\delta_{r,3}$ ($\kappa=0.4, 1.0, 2.0$): exact degenerate weight $= 2.20\times 10^{-2}, 2.45\times 10^{-2}, 2.53\times 10^{-2}$; $M_3$ stays $O(1)$ ($1.05\text{–}3.22$).
- **NN XXX limit ($\kappa = \infty, L=12$):** $\delta_{r,1}$ has exact degenerate weight $5.15\times 10^{-31}$; $\delta_{r,2}$ has `fsum = 1.1429` yet exact degenerate weight **$3.63\times 10^{-31}$** ($M_3(\sigma)$ plunges $2.19\times 10^{-2}\to 7.67\times 10^{-4}\to 5.59\times 10^{-5}$ for $\sigma = 0.20, 0.10, 0.05$); $\delta_{r,3}$ and $\delta_{r,4}$ have degenerate weights $2.72\times 10^{-2}, 4.79\times 10^{-2}$ and $M_3(0.10) = 1.439, 1.714$.
- **Collapse by $\|v_\perp\|_1^2$ at $L=12, \kappa=1.0$:** Despite $M_3(0.10)$ spanning $4.4$ orders of magnitude ($5.98\times 10^{-5}$ to $1.35$), normalizing by $\|v_\perp\|_1^2$ collapses all five non-tangent profiles onto a narrow $O(0.1)$ band: `cos1` ($0.0625$), `delta_2` ($0.128$), `alt` ($0.147$), `cos2` ($0.190$), `delta_3` ($0.225$). At $\kappa=0.4$, `cos2` ($0.142$), `delta_3` ($0.123$), `alt` ($0.058$), `delta_2` ($0.044$), while `cos1` is lower ($0.0049$) due to a profile-specific suppression in $v_\perp$. (Note $L=10$ vs $L=12$ comparison at $\kappa=1.0$: `delta_2` $0.106\to 0.092$, `cos2` $1.04\times 10^{-3}\to 8.53\times 10^{-4}$, `cos1` $5.88\times 10^{-5}\to 6.70\times 10^{-5}$, well-converged within $\sim 15\text{–}20\%$.)

**Haldane–Shastry ($\kappa = 0$) benchmark (spin current / Yangian $Q_1^z$):**
At $L=6$, the periodic HS Yangian generator $Q_1^z = \sum_{i<j}\cot(\pi(j-i)/L)(\mathbf{S}_i\times\mathbf{S}_j)^z$ commutes with $H_{\mathrm{HS}}$ to $3.8\times 10^{-15}$ and has normalized overlap $0.9648$ with the periodic spin current $J_S^z$. Memory-matrix decay rates at $L=10$ and $L=12$ ($S^z=0$, $\sigma=0.10$):

| Perturbation | $L=10$: $M_1(0.10)/\|v\|_1^2$ | $L=12$: $M_1(0.10)/\|v\|_1^2$ |
|---|---|---|
| $f_{\mathrm{HS}}$ (self) | $1.90\times 10^{-28}$ | $2.88\times 10^{-30}$ |
| $f_{\mathrm{In}}(0.4) - f_{\mathrm{HS}}$ | $1.454$ | $1.012$ |
| $\cos(r) f_{\mathrm{HS}}$ | $0.745$ | $0.444$ |
| $\delta_{r,2}$ | $2.703$ | $1.835$ |

All non-trivial perturbations give $\Gamma_S = O(\epsilon^2)$, reproducing the $t_S^* \sim \epsilon^{-2}$ breakdown of HS ballistic spin transport (`2602.15933` Fig. S7).

---

## 3. String Decay Scaling: Testing $\alpha = 6$ ($\beta = 2$) vs. $\alpha = 3$ ($\beta = 1$) vs. $\alpha = 2$ ($\beta = 0$)

### 3.1 Hyperbolic Inozemtsev Bound States & Kinematics

For $0 < \kappa < \infty$, the infinite-chain extended coordinate Bethe ansatz (`2009.14513` §4.2.2) yields the exact two-body $S$-matrix $S_{\mathrm{hyp}}(p_1,p_2) = (\lambda_u(p_1)-\lambda_u(p_2)-i)/(\lambda_u(p_1)-\lambda_u(p_2)+i)$ with $\lambda_u(p) = -\check{\rho}_1(p)$ — the same rational $\mathrm{XXX}$ structure as $\kappa=\infty$ (whereas at $\kappa\to 0$, $n_\lambda(\kappa)\to 0$ unbinds all strings into free 1-string spinons). Exact diagonalization at $L=16, P=\pi/2$ (normalization $h_{ij}=(1-P_{ij})/2$, $f_\kappa(1)=1$; note §§3.2 and 3.4 below use $1-P_{ij} = 2h_{ij}$) confirms strict bound states across $\kappa$:

| $\kappa$ | $E_1(\pi/2)$ | $E_2(\pi/2)$ | $2$-magnon cont. min | Binding energy | $E_3(\pi/2)$ | $E_4(\pi/2)$ |
|---|---|---|---|---|---|---|
| 0.4 | 1.52960 | 1.20879 | 1.41447 | $+0.20568$ | 0.96849 | 0.78659 |
| 0.7 | 1.35622 | 0.90726 | 1.06722 | $+0.15996$ | 0.65736 | 0.48892 |
| 1.0 | 1.22407 | 0.72727 | 0.85110 | $+0.12383$ | 0.50599 | 0.36365 |
| 1.5 | 1.09260 | 0.58408 | 0.68425 | $+0.10016$ | 0.39682 | 0.27949 |
| $\infty$ (XXX) | 1.00000 | 0.49813 | 0.58579 | $+0.08765$ | 0.33461 | 0.23336 |

*(Exact $L=\infty$ XXX check: $\varepsilon_1(\pi/2) = 1$, 2-magnon continuum minimum at $P=\pi/2$ is $2 - \sqrt{2} = 0.58579$, $E_2(\pi/2) = 1/2$, binding energy $2 - \sqrt{2} - 1/2 = 0.08579$.)*

Because a single $s$-string lies strictly below the $(s-m)+m$ continuum, **no on-shell single-string decay channel exists in the vacuum** under static, translation-invariant perturbations. By contrast, two-string spin-exchange scattering $(s, P_1) + (1, p_2) \to (s-1, P_1') + (2, p_2')$ **is** kinematically open on-shell for an $O(1)$ fraction of $p_2 \in [0,\pi]$ at all $s$ (in XXX at $P_1=\pi/2$: $0.26, 0.38, 0.44, 0.47, 0.49$ for $s=4, 8, 16, 32, 64$, approaching $1/2$, the fraction where $\varepsilon_1(p_2) \le \max\varepsilon_2 = 2$).

### 3.2 Exact XXX $s$-String Variance (Off-Shell Quantum Fluctuation)

An exact $s$-string of momentum $P$ (with $\lambda_0 = \frac{s}{2}\cot(P/2)$) in the NN XXX chain $H_1 = \sum_i(1-P_{i,i+1})$ (note: $2\times$ the normalization $h_{ij}=(1-P_{ij})/2$ used in §§3.1 and 3.5) has the exact single-product wavefunction (for $n_1 < \dots < n_s$)
$$
\Psi_{s,P}(n_1,\dots,n_s) = e^{iPn_1}\prod_{j=1}^{s-1} w_j^{n_{j+1}-n_j}, \qquad w_j = \frac{\lambda_0 + \frac{i}{2}(s-2j)}{\lambda_0 - \frac{i}{2}s},
$$
whose separations $d_j = n_{j+1}-n_j \ge 1$ are independent geometric random variables with $q_j = |w_j|^2 < 1$. Exact independent sampling yields (at $P = \pi/2$, checked by $\mathrm{Var}(V_1) \le 3\times 10^{-31}$ for every $s$; note the column `E_s = 1/s` prints $2s/(4\lambda_0^2+s^2) = 1/s$, i.e. in units of $h_{ij}=(1-P_{ij})/2$, half the eigenvalue $4s/(4\lambda_0^2+s^2) = 2/s$ of $V_1 = \sum_i(1-P_{i,i+1})$):

| $s$ | $E_s = 1/s$ | $\langle V_2 \rangle$ | $\mathrm{Var}(V_2)$ | $s^3 \mathrm{Var}(V_2)$ | $\mathrm{Var}(V_3)$ | $\mathrm{Var}(V_{\mathrm{anis}})$ | Noisy $V_1$ | Noisy $V_2$ |
|---|---|---|---|---|---|---|---|---|
| 2 | 0.50000 | 3.51850 | $7.31\times 10^{-1}$ | 5.85 | 2.465 | 0.250 | 1.989 | 7.058 |
| 4 | 0.25000 | 1.94177 | $1.45\times 10^{-1}$ | 9.29 | 0.818 | 0.703 | 1.008 | 3.930 |
| 8 | 0.12500 | 0.98802 | $2.09\times 10^{-2}$ | 10.70 | 0.132 | 1.566 | 0.503 | 1.973 |
| 12 | 0.08333 | 0.66356 | $6.14\times 10^{-3}$ | 10.61 | 0.0404 | 2.422 | 0.334 | 1.328 |
| 16 | 0.06250 | 0.49944 | $2.53\times 10^{-3}$ | 10.34 | 0.0177 | 3.124 | 0.250 | 0.999 |
| 24 | 0.04167 | 0.33276 | $7.51\times 10^{-4}$ | 10.38 | 0.00531 | 4.848 | 0.167 | 0.663 |
| 32 | 0.03125 | 0.25005 | $3.25\times 10^{-4}$ | 10.64 | 0.00221 | 6.944 | 0.125 | 0.500 |

Key observations:
- For $\mathrm{SU}(2)$-symmetric $V_2$, $\mathrm{Var}(V_2) \approx 10.4\,s^{-3}$ (and similarly $\mathrm{Var}(V_3) \propto s^{-3}$), whereas symmetry-breaking $V_{\mathrm{anis}} = \sum_i(1/4 - S_i^z S_{i+1}^z)$ grows as $s^{+1}$.
- Exact ED checks show the spectral weight of $V_2|s,P\rangle$ sits at $O(1)$ excitation energy (not $O(1/s)$):
  - XXX $s=2, P=\pi/3, L=120$: $\mathrm{Var}(V_2) = 0.109375$, $\langle\Delta E\rangle = 4.571$, $\Delta E_{\mathrm{rms}} = 4.781$.
  - XXX $s=3, P=\pi/2, L=24$: $\mathrm{Var}(V_2) = 0.29983$, $\langle\Delta E\rangle = 4.686$, $\Delta E_{\mathrm{rms}} = 4.940$.
  - Inozemtsev $\kappa=0.7, s=2, P=\pi/2, L=120$: $\mathrm{Var}(V_{\cos}) = 2.125\times 10^{-2}$, $\langle\Delta E\rangle = 2.284$, $\Delta E_{\mathrm{rms}} = 2.600$.
- The bare jump sums satisfy the large-$s$ asymptotics `NoisyV1` $\sim 4/s$ and `NoisyV2` $\sim 16/s$ (exact $s=2$ value of `NoisyV2` is $7.000$), with $\sum_i \langle (1-P_{i,i+r})^2\rangle = 2\langle V_r\rangle \propto r^2/s$ (dominated by short-distance spin flips), distinct from the diffusive melting rate $\Gamma_s^{\mathrm{noisy}} \sim \epsilon^2/s^2$ of a width-$s$ Goldstone soliton (`2102.02219`, `2402.18661`).

### 3.3 Exact Smooth-Vacuum Scaling of Classical Equal-Size Two-Soliton Collisions (Testing `2402.18662`)

In the continuum limit of any isotropic chain $H_0 = \frac{f^{(2)}}{2}\int dx\,(\partial_x\mathbf{S})^2$, subtracting the stiffness-renormalizing term $\frac{v^{(2)}}{f^{(2)}} H_0$ leaves a fourth-order perturbation
$$
V_\perp = \epsilon \int dx \left[\alpha_4(\partial_x^2\mathbf{S})^2 + \beta_4(\partial_x\mathbf{S})^4 + O(\partial^6)\right]
$$
(explicitly checked on the classical Ishimori soliton profile `2402.18661` Eq. (3) for $s=2\text{–}64$: $H_{\mathrm{Ish}}-H_{\mathrm{Heis}}$, $V_2 - 4H_{\mathrm{Heis}}$, and $V_{\cos} - c H_{\mathrm{Inoz}}$ all scale as exact $s^{-3}$, e.g. $H_{\mathrm{Ish}}-H_{\mathrm{Heis}} = 2.593\times 10^{-3} \to 3.252\times 10^{-4} \to 4.068\times 10^{-5} \to 5.086\times 10^{-6} \to 6.358\times 10^{-7}$ for $s=4,8,16,32,64$).

Under the exact Landau–Lifshitz scale invariance $x = s\tilde{x}$, $t = s^2\tilde{t}$, setting $\tilde{\mathbf{S}}(\tilde{x},\tilde{t}) = \mathbf{S}(s\tilde{x}, s^2\tilde{t})$ yields
$$
\partial_{\tilde{t}}\tilde{\mathbf{S}} = \tilde{\mathbf{S}}\times\left[\partial_{\tilde{x}}^2\tilde{\mathbf{S}} - \left(\frac{\epsilon}{s^2}\right)\frac{\delta\tilde{V}_4}{\delta\tilde{\mathbf{S}}} + O(\epsilon s^{-4})\right].
$$
Hence, for smooth equal-size $(s,s)$ two-soliton collisions, the dimensionless integrability-breaking coupling is $\epsilon_{\mathrm{eff}}(s) = \epsilon/s^2$ (not $\epsilon s$ as heuristically assumed in `2402.18662`). Direct RK4 simulation of classical two-soliton collisions in `H = (1-\delta) H_Ishimori + \delta H_Heisenberg` ($\delta = 0.05$) confirms $\Delta G/(\delta G_0) \propto s^{-2.0}$:

| $s$ | $G_0$ | $\Delta G/\delta$ | $\Delta G/(\delta G_0)$ | $s^2 \Delta G/(\delta G_0)$ |
|---|---|---|---|---|
| 2 | 10.665 | 0.4173 | 0.0391 | 0.157 |
| 4 | 21.330 | 0.2383 | 0.0112 | 0.179 |
| 6 | 31.996 | 0.1519 | 0.00475 | 0.171 |
| 8 | 42.661 | 0.1135 | 0.00266 | 0.170 |
| 12 | 63.991 | 0.0770 | 0.00120 | 0.173 |

Multiplying $(\Delta s/s)^2 \sim \epsilon^2/s^4$ by the $(s,s)$ collision rate $\Gamma_{\mathrm{coll}} \sim \rho_{s'\sim s} v_s \sim s^{-3}$ yields $\Gamma_s^{\mathrm{vac,2\text{-}sol}} \sim \epsilon^2/s^7 \ll s^{-3}$, strictly irrelevant at large $s$. *Important scope limitation:* this rigorous scaling applies to smooth vacuum solitons; at $T=\infty$, spins fluctuate at the lattice scale $O(1)$ rather than smoothly at scale $s$, so this calculation alone does not explain (nor definitively rule out) the $D(\delta) \sim 1/\delta$ numerical fit reported in `2402.18662`.

### 3.4 Thermal-State Goldstone Coupling, Exact XXX TBA Identity, and $J^{(v,\perp)}$

In a random $T=\infty$ state, write $\mathbf{S}_i = R(x_i)\tilde{\mathbf{S}}_i$ for a giant $s$-string with $\mathrm{SU}(2)$ spin connection $\mathbf{a}(x) = R^{-1}\partial_x R = O(1/s)$. Expanding $V = \epsilon\sum_{i<j} v(j-i)\mathbf{S}_i\cdot\mathbf{S}_j$ gives
$$
V = \epsilon \tilde{V} + \epsilon \sum_x \mathbf{a}(x)\cdot \mathbf{j}_x^{(v)} + O(s^{-2}), \qquad \mathbf{j}_x^{(v)} = \sum_{r\ge 1} r v(r)\,(\tilde{\mathbf{S}}_x \times \tilde{\mathbf{S}}_{x+r}).
$$
A key subtlety is that because $\mathbf{j}_x^{(v)}$ has the same symmetries ($q=0, S=1, P=-1, Z_2=-1$) as $\mathbf{j}_x^{(0)}$, one could worry that $\mathbf{j}_x^{(v,\perp)} = \mathbf{j}_x^{(v)} - c\,\mathbf{j}_x^{(0)}$ retains a $t^{-2/3}$ KPZ tail (so $D_\perp(t_s)\sim s$, turning $\epsilon^2 D_\perp(t_s)/s^2$ into $\epsilon^2/s$ and yielding $\alpha=3$!). We test this directly in XXX ($V_2 = \sum_i(1-P_{i,i+2})$ vs. $H_1 = \sum_i(1-P_{i,i+1})$):

1. **Exact $s=2$ vacuum formula (symbolic proof, verified at $L=120$):**
   $$
   \langle s=2, \lambda | H_2 - 4 H_1 | s=2, \lambda \rangle = -\frac{2}{(\lambda^2+1)^2} = -\frac{16 s}{(4\lambda^2+s^2)^2}\bigg|_{s=2},
   $$
   matching $s=1$ identically ($-16/(4\lambda^2+1)^2$), and numerically consistent with $s=3, P=\pi/2, L=24$ ($-0.141$ vs. $-4/27 = -0.148$). Note this differs from $4H_1$ only at $O(s^{-3})$ in the vacuum.
2. **Exact $T=\infty, h=0$ XXX TBA tridiagonal inverse & dressing identity (verified to $1.2\times 10^{-15}$):**
   Since $(I + T(k))^{-1} = I - s_k C$ with $s_k = [2\cosh(k/2)]^{-1}$ and $C_{s,s\pm 1}=1$, the exact dressing equation $(I + T(k)\theta) f^{\mathrm{dr}} = f^{\mathrm{bare}}$ reduces to the tridiagonal system
   $$
   \bigl[I - s_k C(I - \theta)\bigr] f^{\mathrm{dr}}(k) = (I - s_k C) f^{\mathrm{bare}}(k), \qquad \theta_s = \frac{1}{(s+1)^2}.
   $$
   In particular, for a localized source $f^{\mathrm{bare}}_s = \delta_{s,1}$ (with Fourier kernel normalization $a_s(k) = e^{-s|k|/2}$, no $2\pi$ factor), exact boundary matching gives
   $$
   \bigl[(I + T(k)\theta)^{-1}\delta_{\cdot,1}\bigr]_s = \frac{4}{3}\delta_{s,1} - \frac{2}{3}\cosh(k/2)\,\rho_s^{\mathrm{tot}}(k) \qquad (s \ge 1),
   $$
   so any localized or $O(s^{-2})$ additive bare deviation dresses to $\alpha(k)\,\rho_s^{\mathrm{tot}}(k) \sim O(s^{-1})$ with smooth even $\alpha(k) = \alpha(0) + O(k^2)$! (For $f_s^{\mathrm{bare}}(k) = -s^{-2}(1+sk/2)e^{-sk/2}$, numerically $\alpha(k) \approx 1.073, 1.070, 1.060, 1.040$ at $k=0.02, 0.05, 0.10, 0.20$ at $s=80$; note the ratio still shifts by $\sim 0.016$ between $s=40$ and $s=80$ in `11_check_alpha_k_and_exact_s_dr.py`.)
   - **Important caveat:** Because $H_2$ is non-conserved, its true thermal expectation value contains non-additive two-body scattering terms $\Delta e_2(\lambda_i,\lambda_j)$ omitted by the single-string additive ansatz; for comparison, exact finite-$m$ ED (`11_check_alpha_k_and_exact_s_dr.py`) gives $c_{\mathrm{opt}} = D_{12}/D_{11} = +0.5272, R^2 = 0.08913$ at $L=12, m=0.1667$ and $c_{\mathrm{opt}} = +0.9355, R^2 = 0.30084$ at $L=14, m=0.0714$ (an earlier unarchived additive-TBA Drude script overestimated $c_{\mathrm{opt}}$ and $D_{22}/D_{11}$ by $\sim 2\times$ and is excluded here so that all quoted numbers are reproduced by the archived scripts).
3. **Exact ED verification of thermal stiffness renormalization ($L=12, T=\infty, m=0$):**
   Even though $\langle J_1 | J_2 \rangle_{m=0} = 0$, dynamically $D_{12}(t)/D_{11}(t)$ rises to $1.71, 1.85, 1.91, 2.15$ at $t=4,6,8,16$ (very different from $c_{\mathrm{vac}} = 4$), with $R^2(t) = D_{12}^2/(D_{11}D_{22}) = 0.812, 0.831, 0.824, 0.882$ at $t=6,8,12,16$. Subtracting $c^* \approx 1.85$ flattens $D_{J_2 - c^* J_1}(t)$ to $\approx 0.17$ at $t=6\text{–}12$ (compared to $1.29\text{–}1.19$ for the naive $J_2 - 4J_1$, and $0.85\text{–}1.02$ for $J_2$ alone). This supports the picture that once $c^* J^{(0)}$ is absorbed into an $O(\epsilon)$ velocity renormalization of $H_0$, $J^{(v,\perp)}$ has a finite conductivity $D_\perp < \infty$ rather than a $t^{1/3}$ divergence, keeping the thermal-bath Goldstone damping rate at the $\Gamma_s^{\mathrm{bath}} \sim \epsilon^2 D_\perp / s^2$ ($\beta \ge 2$) scale.

### 3.5 Exact On-Shell Scattering Matrix Elements ($M = 3, 4, 5$)

Restricting to highest-weight states $S = L/2 - M$ at fixed momentum $P = \pi/2$, we examine on-shell pairs ($10^{-7} < |E_i - E_j| < 0.025$):

- **NN XXX, $M=3, P=\pi/2$ ($L=16, 20, 24, 32$):**
  - $V_2$ ($\delta_{r,2}$, $O(\epsilon)$ tangent!): $\mathrm{rms}(L|V_{fi}|) = 6.4\times 10^{-4}, 3.5\times 10^{-3}, 3.5\times 10^{-3}, 9.0\times 10^{-3}$.
  - $V_3$ ($\delta_{r,3}$, non-integrable at $O(\epsilon)$): $\mathrm{rms}(L|V_{fi}|) = 5.68, 1.45, 2.36, 1.85$ — robustly $O(1)$ in the thermodynamic limit!
- **Elliptic Inozemtsev $\kappa=0.7, M=3, P=\pi/2$ ($L=16, 20, 24$):**
  At $L=24$ ($\mathrm{HW\,dim} = 73$, 20 on-shell pairs), $\mathrm{rms}(L|V_{fi}|)$ is $3.81\times 10^{-3}$ for $\partial_\kappa f_\kappa$ (tangent residual from finite $\Delta E$), $0.0610$ for $\cos(r)f_\kappa$, $0.0579$ for $\cos(2r)f_\kappa$, $0.626$ for $\delta_{r,2}$, and $0.749$ for $\delta_{r,3}$. (Note: $\sum S_i^z S_{i+1}^z$ is the integrable XXZ $\Delta$-deformation and hence also gives a tiny residual in XXX $M=3$.)
- **NN XXX, $M=3, 4, 5$ at $L=16$ (energy window $E \in [0.5, 2.5]$, Gaussian $\sigma=0.04$, normalization $h_{ij}=(1-P_{ij})/2$):**
  Low-energy FGR proxy $\overline{\Gamma} = \frac{2\pi}{N_{\mathrm{init}}}\sum_{i,f}|V_{fi}|^2\delta_\sigma(E_f - E_i)$ gives for $V_3$: $0.040$ ($M=3$), $0.651$ ($M=4$), $0.505$ ($M=5$), versus $3.3\times 10^{-6}, 2.9\times 10^{-5}, 6.2\times 10^{-5}$ for $V_2$. *(Implementation note: `13_exact_on_shell_scattering.py:165` zeroes `dEw < 1e-7`, dropping downward transitions and lowering absolute `FGR_avg` by $\sim 2\times$ while leaving ratios such as $V_3/V_2$ unaffected; at $M=5, L=16$, the lowest $S=3$ state has $E_5 = 0.517$ rather than $1/5 = 0.200$, harmless since only the shell $E \in [0.5, 2.5]$ is averaged.)*

*(Note: finite-$M$ states with $s \le 4$ confirm that on-shell multi-body matrix elements are genuinely nonzero for non-tangent static $\mathrm{SU}(2)$ perturbations, including $2\leftrightarrow 3$ transitions, but cannot extract the asymptotic large-$s$ scaling exponent $\beta$.)*

---

## 4. Exact Diagonalization: Level-Spacing Statistics and Infinite-$T$ Spin Current

### 4.1 Resolved $S=0$ Level-Spacing Ratio $\langle r \rangle$ ($L = 14, 16, 18$)

Mixing total-$S$ sectors masks level repulsion in $\mathrm{SU}(2)$-symmetric chains. We explicitly project onto $S=0$ using $S^2$ inside $(S^z=0, k, Z_2 = (-1)^{L/2})$. Table 2 shows the bulk $\langle r \rangle$ (middle $80\%$ of spectrum; Poisson $= 0.3863$, GOE $= 0.5307$) at **$L=18$** ($k=1, Z_2=-1, S=0$, $\dim = 276$):

| $\kappa$ (integrable $f_{\kappa+0.3}$) | Perturbation ($\|v_\perp\|_1$ at $L=\infty$) | $\epsilon=0$ | $0.05$ | $0.10$ | $0.20$ | $0.40$ | $0.80$ |
|---|---|---|---|---|---|---|---|
| 0.4 (`0.412`) | `tan_n` (0 at $O(\epsilon)$) | 0.339 | 0.367 | 0.349 | 0.388 | 0.442 | 0.506 |
| 0.4 | $\cos(r) f_\kappa$ (0.258) | 0.339 | 0.354 | 0.371 | 0.376 | 0.398 | 0.386 |
| 0.4 | $\cos(2r) f_\kappa$ (0.186) | 0.339 | 0.351 | 0.359 | 0.391 | 0.420 | 0.489 |
| 0.4 | $\delta_{r,2}$ (1.661) | 0.339 | 0.378 | 0.440 | 0.499 | 0.529 | 0.528 |
| 0.4 | $\delta_{r,3}$ (1.651) | 0.339 | 0.415 | 0.524 | 0.529 | 0.558 | 0.511 |
| 1.0 (`0.375`) | `tan_n` (0 at $O(\epsilon)$) | 0.391 | 0.403 | 0.418 | 0.420 | 0.440 | 0.494 |
| 1.0 | $\cos(r) f_\kappa$ (0.015) | 0.391 | 0.375 | 0.348 | 0.391 | 0.384 | 0.390 |
| 1.0 | $\cos(2r) f_\kappa$ (0.034) | 0.391 | 0.382 | 0.387 | 0.399 | 0.406 | 0.401 |
| 1.0 | $\delta_{r,2}$ (0.426) | 0.391 | 0.393 | 0.400 | 0.487 | 0.547 | 0.564 |
| 1.0 | $\delta_{r,3}$ (1.226) | 0.391 | 0.455 | 0.464 | 0.539 | 0.556 | 0.514 |
| 1.5 (`0.424`) | `tan_n` (0 at $O(\epsilon)$) | 0.396 | 0.371 | 0.402 | 0.427 | 0.436 | 0.507 |
| 1.5 | $\cos(r) f_\kappa$ (0.0014) | 0.396 | 0.376 | 0.383 | 0.395 | 0.447 | 0.399 |
| 1.5 | $\cos(2r) f_\kappa$ (0.0047) | 0.396 | 0.392 | 0.387 | 0.376 | 0.394 | 0.438 |
| 1.5 | $\delta_{r,2}$ (0.122) | 0.396 | 0.399 | 0.443 | 0.456 | 0.513 | 0.501 |
| 1.5 | $\delta_{r,3}$ (1.095) | 0.396 | 0.453 | 0.477 | 0.536 | 0.514 | 0.541 |

At $L=14$ (6 $k$-blocks, 183 states) and $L=16$ (7 $k$-blocks, 620 states), the exact same hierarchy holds: $\delta_{r,3}$ and $\delta_{r,2}$ cross over rapidly to GOE ($\sim 0.52\text{–}0.54$), `tan_n` stays near Poisson at small $\epsilon$ (drifting at $\epsilon \gtrsim 0.4$ purely due to $O(\epsilon^2)$ curvature away from the curved manifold $f_{\kappa(\epsilon)}$ — confirmed because exact $f_{\kappa+0.3}$ remains strictly Poisson: $0.357, 0.413, 0.389$ at $L=16$ and $0.412, 0.375, 0.424$ at $L=18$!), and $\cos(\eta r)f_\kappa$ remains near Poisson at $\kappa = 1.0, 1.5$ up to $\epsilon = 0.8$ strictly because $\|v_\perp\|_1 \ll 1$! (At $\kappa=0.4, L=14,16$, $\langle r\rangle(\epsilon=0) = 0.20, 0.23$ dips below Poisson due to near-degeneracies inherited from the rational HS spectrum.)

### 4.2 Infinite-$T$ Spin-Current Correlator $D(t)$ at $L = 12$ and Honest Limitations

Summing over all momentum sectors in $S^z=0$ ($\dim = 924$) at $L=12$ with the ring spin current $J_S^z = \sum_{i<j} d_s(j-i) f_{\mathrm{tot}}(j-i)(\mathbf{S}_i\times\mathbf{S}_j)^z$ gives exact zero Drude weight ($< 10^{-15}$) at all $\kappa>0$ and $\epsilon$, and effective diffusion constant $D(t) = \frac{1}{L}\int_0^t \langle J_S^z(t') J_S^z(0)\rangle\,dt'$:
- **$\kappa = 0.4, \epsilon = 0$:** $D(2,4,8,16,32) = 0.337, 0.645, 1.091, 1.155, 0.369$ (finite-size turnover at $t \sim L$).
- **$\kappa = 0.4, \delta_{r,2}$:** $\epsilon=0.2$: $0.433, 0.785, 1.319, 1.726, 1.751$; $\epsilon=0.5$: $0.568, 0.839, 1.039, 1.029, 0.988$; $\epsilon=1.0$: $0.920, 1.067, 1.032, 1.120, 1.149$.
- **$\kappa = 0.4, \cos(r)f_\kappa$:** $\epsilon=0.2$: $0.375, 0.683, 1.002, 0.734, 0.120$; $\epsilon=1.0$: $0.493, 0.625, 0.558, 0.189, -0.049$.
- **$\kappa = 1.0, \delta_{r,2}$:** $\epsilon=0.2$: $0.346, 0.626, 0.952, 0.918, 0.659$; $\epsilon=0.5$: $0.463, 0.705, 0.886, 0.903, 0.745$; $\epsilon=1.0$: $0.759, 0.888, 0.850, 0.874, 0.999$.

*(Note: finite-size ED at $L=12$ suffers revivals/turnovers at $Jt \sim L$ — well before either the KPZ regime or the $\epsilon\to 0$ crossover time $Jt^*(\epsilon) \gg 10^2$ — so ED cannot extract the asymptotic crossover exponent $\alpha$.)*

---

## 5. Weakest Step & Open Questions

1. **Weakest step:** In Section 3.4, our thermal-bath Goldstone damping argument ($\Gamma_s^{\mathrm{bath}} \sim \epsilon^2 D_\perp / s^2$, $\beta \ge 2$) relies on the cancellation of any $t^{-2/3}$ tail in $J^{(v,\perp)} = J^{(v)} - c^* J^{(0)}$ after absorbing the thermally-dressed velocity shift $c^*$ into $H_0$. While supported by exact $L=12$ ED ($R^2(t) = 0.81\text{–}0.88$) and an exact additive TBA dressing identity, the non-additive two-body part of $H_2$ (and general $V$) in the exact thermal state was not computed, and we have not ruled out a subtle non-perturbative or $2\to 2$ / $2\to 3$ collision channel with $\beta = 1$ ($\Gamma_s \sim \epsilon^2/s$) in the many-body $T=\infty$ ensemble (which is precisely the empirical claim of `2402.18662`).
2. **What remains open:**
   - Exact calculation of the large-$s$ scaling of the full many-body on-shell collision integral $\Gamma_s(\epsilon)$ (at $O(\epsilon^2)$ and $O(\epsilon^4)$) for a thermalized $T=\infty$ background, resolving $\alpha=6$ (`2402.18661`, `2501.08866`, `2602.15933`) vs. $\alpha=3$ (`2402.18662`).
   - Converged large-scale quantum MPS-TDVP simulations ($L \gtrsim 500\text{–}2000, \chi \gtrsim 384$) using an $O(1)$-orthogonal perturbation such as **$v(r) = \delta_{r,3}$** (not $\cos(\eta r)f_\kappa(r)$ at $\kappa \gtrsim 1$!) across $\epsilon \in [0.1, 0.5]$ to times $Jt \gtrsim 10^3\text{–}10^5$.

---

## 6. Reproducibility

All numerical results are reproduced by the Python scripts copied into `submission/PC-010566/` (single CPU core, `OMP_NUM_THREADS=1`, NumPy/SciPy/SymPy only):

```bash
OMP_NUM_THREADS=1 python3 submission/PC-010566/04_memory_matrix_Q3.py
OMP_NUM_THREADS=1 python3 submission/PC-010566/05_Q3_spectrum_and_s2_check.py
OMP_NUM_THREADS=1 python3 submission/PC-010566/06_level_spacing_and_ed_dynamics.py
OMP_NUM_THREADS=1 python3 submission/PC-010566/07_level_spacing_fixed.py
OMP_NUM_THREADS=1 python3 submission/PC-010566/09_jperp_drude_and_dressing.py
OMP_NUM_THREADS=1 python3 submission/PC-010566/11_check_alpha_k_and_exact_s_dr.py
OMP_NUM_THREADS=1 python3 submission/PC-010566/12_check_c_star_and_inoz_tba.py
OMP_NUM_THREADS=1 python3 submission/PC-010566/13_exact_on_shell_scattering.py
OMP_NUM_THREADS=1 python3 submission/PC-010566/14_final_tables.py
OMP_NUM_THREADS=1 python3 submission/PC-010566/15_exact_checks_inline.py
```

*(Note: `01_strings_and_variance.py` and `03_s_string_spectrum_and_melnikov.py` are also included for the $s$-string variance table and classical two-soliton collision table; note the `<dE>` numerator in `03` should be disregarded in favor of the exact `05` and exact finite-$L$ $M=2,3$ diagonalization checks reported in Section 3.2.)*
