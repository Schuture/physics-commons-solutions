# PC-014114: Does the Coupled Double-Scaled SYK OTOC Reproduce the $\mathrm{SL}(2,\mathbb{C})$ de Sitter Crossing Kernel?

## Verdict

**No.** Under the standard factorized chord-diagrammatic prescription of Narovlansky–Verlinde (`arXiv:2310.16994`, Eq. (2.11), Sec. 3.1) and Narovlansky (`arXiv:2506.02109`, Eq. (2.1), Eq. (C.1)), the coupled double-scaled SYK (DSSYK) out-of-time-ordered correlator (OTOC) crossing kernel does **not** coincide with the symmetric $\mathrm{SL}(2,\mathbb{C})$ $6j$ crossing kernel of Kim–Marini–Tietto–Verlinde–Xu (`arXiv:2612.04480`, Eqs. (70), (91)–(93), (106)–(120)) — neither at finite $q = e^{-\lambda}$, nor in the classical $q \to 1^-$ (Schwarzian/JT) limit at general energies, nor in the infinite-temperature ($E_0 = 0$, $s_0 = \frac{\pi}{2\lambda}$) limit of `2310.16994`, nor in the heavy-observer ($M \to \infty$) probe limit (with or without the displaced-screen shifts $t \to t \pm i\pi/2$).

Beyond establishing disagreement, we evaluate both the exact infinite-temperature crossing kernel of `2310.16994` and the heavy-observer time-domain OTOC of `2506.02109` in closed integral/Bessel form, proving the exact structural relationship between the two models:

1. **Shockwave-kernel dictionary ($J_0 \mapsto 2K_0$):** In the heavy-observer probe limit ($M = s_0 \to \infty$ for `2506.02109`; $M_{\mathrm{eff}} = 1/\lambda \to \infty$ for `2310.16994`), the $\mathrm{SL}(2,\mathbb{C})$ scattering kernel $(2M)^{2iQ}\Gamma(iQ)/\Gamma(1-iQ)$ transforms into the compact $S^1$ impact-parameter integral $J_0(zpq) = \int_{-\pi}^{\pi} \frac{d\phi}{2\pi} e^{-izpq\cos\phi}$. In coupled DSSYK, equating $H_L = H_R$ enforces $Q_L = Q_R = Q$, turning the single-copy kernel $(2M)^{iQ}\Gamma(iQ)$ into its multiplicative self-convolution $(2M)^{2iQ}\Gamma(iQ)^2$ (plus its conjugate and two mixed $\Gamma(iQ)\Gamma(-iQ)$ terms). Its exact position-space transform is the non-compact Bessel kernel
   $$2 K_0(izpq) = \int_{-\infty}^{\infty} d\eta\, e^{-izpq\cosh\eta} = -\pi Y_0(zpq) - i\pi J_0(zpq),$$
   which obeys the exact difference equation $I_{++}(u) - I_{++}(u - i\pi) = -2\pi i B(e^u/2)$ (and $\operatorname{Im} I_{++}(u) = -\pi B(e^u/2)$ for real $u$).
2. **Double poles, $\log(2M)$ prefactor, and mixed terms:** Because $\Gamma(iQ)/\Gamma(1-iQ) = \frac{i\sinh(\pi Q)}{\pi}\Gamma(iQ)^2$, coupled DSSYK lacks the $\frac{i}{\pi}\sinh(\pi Q)$ zero factor that softens the poles of $\Gamma(iQ)^2$ at $Q = in$ ($n \in \mathbb{Z}_{\ge 0}$) to simple poles. As a result, the $\log(s_0)$-leading coefficient of every $n$-th pole in `2506.02109` Eq. (6.5) at $d=3$, $T = \frac{1}{2\pi}$, $t_{31} = t_{42} = -i\pi$, $s_0 = M$ matches the $n$-th asymptotic coefficient of $B(e^t/(4M))$ identically (up to $4^{-n}$ from $(2M)^{-2n}$ vs $(4M)^{-2n}$), **but** the full integral differs at $O(1)$ by linear-$t$, digamma, and Neumann ($Y_0$) terms, carries an overall $\frac{\log s_0}{4\pi^2 T}$ factor (with a linear decay $1 - t/t_{\mathrm{scr}}$ across $0 < t < t_{\mathrm{scr}}$), and contains two mixed $\Gamma(iQ)\Gamma(-iQ)$ terms that fail to factorize at finite times and dominate the $t = O(1)$ behavior.
3. **Exact sign and unitarity obstructions:** For all real principal-series labels $(s_1, s_2, s_3, s_4, s, s') \in \mathbb{R}^6$, the coupled-DSSYK crossing kernel equals $\big|R^{(q)}(\theta_i; \frac{1}{2}+is, \frac{1}{2}+is')\big|^2 \ge 0$ (strictly nonnegative, non-unitary under the $H_L = H_R$ projection since off-diagonal overlaps are strictly positive), whereas the $\mathrm{SL}(2,\mathbb{C})$ $6j$ symbol is unitary (with the spin sum $n \in \mathbb{Z}$), real (in the branch-cut-free phase convention), and indefinite in sign (both at finite $s_i$ and in the heavy-observer limit $M \to \infty$).
4. **Opposite scrambling/anti-scrambling pattern under displaced-screen shifts:** Under the antipodal (`yVyWyVyW`, $\tau = 0$) configuration, $\mathcal{F}_{\mathrm{OTOC}}^{\mathrm{SL}(2,\mathbb{C})}(t)$ scrambles ($-a e^{2t}/(4M)^2$, from $J_0$) while shifting $t \to t \pm i\pi/2$ produces anti-scrambling that is real at early times $t \ll t_{\mathrm{scr}}$ ($+a e^{2t}/(4M)^2$, from $I_0$) and turns complex for $t \sim t_{\mathrm{scr}}$ and beyond (Table 6). In coupled DSSYK (`2310.16994` at $\beta = 0$, or `2506.02109` at $\tau = 0$), the $n=1$ $2K_0(zpq)$ term carries the opposite ($+a$) sign, while shifting $t \to t + i\pi/2$ yields a complex correlator even for $t = O(1)$ whose real $O(e^{2t})$ part has the $-a$ sign and whose imaginary part at $t \gtrsim t_{\mathrm{scr}}$ tracks $-\pi B(e^t/(4M))$ (matching $\tau = 0$ rather than $\tau = -\pi/2$).

---

## 1. Scope and Assumptions

- **Models compared:**
  1. **$\mathrm{dS}_3$ probe-limit worldline amplitudes** of Kim–Marini–Tietto–Verlinde–Xu (`arXiv:2612.04480`): spinless principal-series representations $s_i, s, s' \in \mathbb{R}_+$ with $\Delta_s = 1 + 2is$, $m_s^2 = 1 + 4s^2$, $\mathcal{E}(s) = \sqrt{1+4s^2} \simeq 2s$, $\ell_{\mathrm{dS}} = 1$, $T_{\mathrm{dS}} = \frac{1}{2\pi}$ ($\beta = 2\pi$), Plancherel measure $\mu(\alpha) = 4u^2 + n^2$ ($\alpha = u - in/2$), propagator factor $\rho(s) = 1/\Gamma(1\pm 2is)$, and antipodal Green function $G_A(t) = \frac{\sin(2st)}{2s\sinh t}$ ($G_A(0) = 1$), $G_P(t) = G_A(t + i\pi)$.
  2. **Coupled (doubled) DSSYK of Narovlansky–Verlinde (`arXiv:2310.16994`)**: two copies with $H_L = H_R$, $q = e^{-\lambda} = e^{-2p^2/N}$, $\tilde{q}_A = q^{\Delta_A}$ (note: the quantum group of each copy's $6j$ symbol in Berkooz–Isachenkov–Narovlansky–Torrents `arXiv:1811.02584` Eq. (6.1) is $\mathcal{U}_{q^{1/2}}(\mathfrak{su}(1,1))$, while the base of $\Gamma_q$ and ${}_8W_7$ is $q$), physical operators $\mathcal{O}_\Delta^{\mathrm{phys}}(\tau) = \int dt\,\mathcal{O}^L_{1-\Delta}(t)\mathcal{O}^R_\Delta(\tau - t)$, maximal-entropy state $E_0 = 0$ ($s_0 = \frac{\pi}{2\lambda}$, $s_j = s_0 - \omega_j/2$, $\mathbb{J}=1$).
  3. **Coupled (doubled) DSSYK of Narovlansky (`arXiv:2506.02109`)**: same equal-energy projection $\Pi = \int \frac{d\eta}{2\pi} e^{i\eta(H^{(1)}-H^{(2)})}$ and Weyl-invariant operators $\mathcal{O}_\Delta(t) = \frac{1}{2\pi}\int dt'\,\mathcal{O}^{(1)}_{1-\Delta}(t')\mathcal{O}^{(2)}_\Delta(t - t')$, evaluated in the finite-temperature lower-edge holographic-semiclassical limit ($\lambda \to 0$, $s_0 \approx \frac{2\pi T}{\lambda \mathbb{J}} \gg 1$, $\lambda s_0 \ll 1$, $s_j = s_0 + \omega_j$ with $\omega_j = O(1)$).
- **Crucial assumption (inherited from `2310.16994` and `2506.02109`):** We use the factorized chord-diagrammatic prescription in which left and right disorder averages factorize (independent self-averaging, i.e., no cross-copy Hamiltonian chord contractions $\overline{J_{L,I} J_{R,I}}$ between $H_L$ and $H_R$). Note that replacing $J^{\mathcal{O}_L} J^{\mathcal{O}_R}$ by a single Gaussian coupling $J^{\mathcal{O}_{\mathrm{phys}}}_{i_1\dots i_{l+r}}$ leaves the matter-chord intersection weight unchanged (for even $p$, $\{\psi^L_i, \psi^R_j\} = 0$ yields $(-1)^{p^2} = +1$, giving $q^{(1-\Delta_1)(1-\Delta_2)} q^{\Delta_1\Delta_2}$). Whether exact $J_L = J_R$ Hamiltonian cross-contractions could modify the crossing kernel is explicitly outside the scope of this result and recorded under `still_open`.
- **Conventions mapping:** For $\Delta_1 = \frac{1}{2} + is$, $\Delta_2 = \frac{1}{2} + is'$ (so $\mu = 1 - 2\Delta = -2is$, $m^2 = 4\Delta(1-\Delta) = 1 + 4s^2$, matching `2612.04480` identically):
  - In `2506.02109` at $T = T_{\mathrm{dS}} = \frac{1}{2\pi}$: $E(s_0 + \omega) - E(s_0) = 4\pi T\omega = 2\omega$, so $\omega_j$ maps directly to $\epsilon_j$ ($\mathcal{E}(s) = 2s$), and $s_0$ maps directly to $M$. Its two-point function is the *podal* (Bunch–Davies) correlator $G_P(t) = G_A(t + i\pi)$.
  - In `2310.16994` at $E_0 = 0$, $\mathbb{J} = 1$: $E(s_0 - \omega/2) = -\frac{2\sin(\lambda\omega/2)}{\sqrt{\lambda(1-q)}} = -\omega + O(\lambda^2)$, so $s_j = \frac{\pi}{2\lambda} + \epsilon_j$ ($\omega_j = -2\epsilon_j$) gives $E_j = 2\epsilon_j$ and $W = \frac{\omega_1+\omega_3-\omega_2-\omega_4}{2} = -Q$. Its two-point function is the *antipodal* correlator $G_A(t)$. The effective heavy-observer mass parameter is $M_{\mathrm{eff}} = \frac{1}{\lambda}$ (so $2M_{\mathrm{eff}} = \frac{2}{\lambda}$).
- **Branch-cut-free evaluation of `2612.04480` Eq. (91) (`\label{my vertex q def}`):** For real spinless labels $s_i \in \mathbb{R}$, the phase factor $\mathsf{V}(v)$ printed in `2612.04480` Eq. (91) has $\Gamma(\frac{1}{2} + i\sigma\cdot s)/\Gamma(\frac{1}{2} - i\sigma\cdot s^*)$, which is correct as printed (since $(i\sigma\cdot s)^* = -i\sigma\cdot s^*$, matching $\mathrm{G}(x) = \sqrt{\Gamma(\frac{1}{2}+x)/\Gamma(\frac{1}{2}+x^*)}$ in Eq. (30), `\label{3j symbol definition}`). Evaluating it in the branch-cut-free form $\mathsf{V}(v) = \exp\!\left[\frac{1}{2}\sum_{\sigma_1\sigma_2\sigma_3=-1}\big(\log\Gamma(\frac{1}{2}+x_\sigma)-\log\Gamma(\frac{1}{2}-x_\sigma)\big)\right]$ avoids principal-root sign jumps of $\sqrt{\cdot}$, making the $\mathrm{SL}(2,\mathbb{C})$ $6j$ symbol strictly real, smooth, and invariant under shadow, tetrahedral, and Regge transformations to $\le 1.01 \times 10^{-36}$ at 40 dps (Table 1), and matching the heavy-observer amplitude Eq. (106) with sign $+1$ (converging as $1 + O(M^{-2})$).

---

## 2. Exact Crossing Kernel at Finite $q$ and Classical $q \to 1^-$ (JT) Limit

### 2.1 Coupled-DSSYK crossing kernel is $|R^{(q)}|^2$

For a single DSSYK copy (`1811.02584` Eqs. (5.1), (5.8), (6.1)), the crossed four-point amplitude between energy eigenstates $\theta_1,\theta_2,\theta_3,\theta_4 \in [0,\pi]$ ($\theta_j = \lambda s_j$) and matter weights $\tilde{q}_a = q^{\Delta_a}$ is governed by the $\mathcal{U}_{q^{1/2}}(\mathfrak{su}(1,1))$ $6j$ symbol (Askey–Wilson function / ${}_8W_7$ basic hypergeometric series) $R^{(q)}_{\theta_4\theta_2}\!\begin{bmatrix}\theta_3 & \Delta_2 \\ \theta_1 & \Delta_1\end{bmatrix}$, normalized by
$$\int_0^\pi \frac{d\theta_1}{2\pi}\,(q, e^{\pm 2i\theta_1}; q)_\infty\, R^{(q)}_{\theta_4\theta_2}\!\begin{bmatrix}\theta_3' & \Delta_2 \\ \theta_1 & \Delta_1\end{bmatrix}^* R^{(q)}_{\theta_4\theta_2}\!\begin{bmatrix}\theta_3 & \Delta_2 \\ \theta_1 & \Delta_1\end{bmatrix} = \frac{(q;q)_\infty}{(e^{\pm 2i\theta_3}; q)_\infty}\, 2\pi\delta(\theta_3 - \theta_3').$$
Inserting resolutions of the identity in the $H_L = H_R$ subspace $\sum_E |E\rangle_L |E\rangle_R \langle E|_L \langle E|_R$ into $\langle E_4|\mathcal{O}_2^{\mathrm{phys}} \Pi_{E_3} \mathcal{O}_1^{\mathrm{phys}} \Pi_{E_2} \mathcal{O}_2^{\mathrm{phys}} \Pi_{E_1} \mathcal{O}_1^{\mathrm{phys}}|E_4\rangle$ with factorized $L$ and $R$ averages multiplies two copies of the single-copy amplitude evaluated at the **same** four energy labels $\theta_1, \theta_2, \theta_3, \theta_4$, with weights $(1-\Delta_1, 1-\Delta_2)$ in copy $L$ and $(\Delta_1, \Delta_2)$ in copy $R$. This reproduces `2506.02109` Eq. (C.1) exactly.

For real $q \in (0,1)$, real $\theta_j$, and 3D de Sitter principal-series weights $\Delta_1 = \frac{1}{2} + is$, $\Delta_2 = \frac{1}{2} + is'$ ($s, s' \in \mathbb{R}$), we have $1 - \Delta_a = \Delta_a^*$. Because the single-copy crossing kernel satisfies $R^{(q)}(\theta_j; \Delta_1^*, \Delta_2^*) = \big[R^{(q)}(\theta_j; \Delta_1, \Delta_2)\big]^*$ (verified numerically to $1.73\times 10^{-24}$ at $q = 0.5$ and $3.50\times 10^{-41}$ as $q \to 1^-$), the coupled-DSSYK crossing kernel for real principal-series weights is identically the **modulus squared**:
$$\mathcal{K}^{\mathrm{cDSSYK}}_q(\theta_1,\theta_2,\theta_3,\theta_4; s, s') = \left|R^{(q)}_{\theta_4\theta_2}\!\begin{bmatrix}\theta_3 & \tfrac{1}{2}+is' \\ \theta_1 & \tfrac{1}{2}+is\end{bmatrix}\right|^2 \ge 0.$$
(For real complementary-series weights $0 < \Delta_a < 1$, emphasized in `2506.02109`, one has $1 - \Delta_a \neq \Delta_a^*$, so the kernel is instead the real product $R^{(q)}(\theta_j; \Delta_1,\Delta_2) R^{(q)}(\theta_j; 1-\Delta_1,1-\Delta_2)$ rather than $|R^{(q)}|^2$; it still disagrees completely with the $\mathrm{SL}(2,\mathbb{C})$ $6j$ symbol — e.g., as checked by independent verification, at $(s_1,s_2,s_3,s_4)=(0.4,0.7,1.1,0.9)$ with $(\Delta_1,\Delta_2)=(0.3,0.4)$ and $(0.3,0.2)$ the ratios are $2.313\times 10^{-5}$ and $4.569\times 10^{-6}$, and at $(0.2,0.5,0.8,1.3)$ with $(0.3,0.4)$ the ratio is $6.243\times 10^{-5}$. Setting $\Delta_L = \Delta_R = \Delta$ instead yields $[R^{(q)}(\theta_j; \Delta_1,\Delta_2)]^2$, which is complex for principal-series weights — e.g. $0.0318 + 0.3493i$ at $q = 0.5$ — ruling out that variant as well.)

### 2.2 Three structural obstructions vs the $\mathrm{SL}(2,\mathbb{C})$ $6j$ symbol

Taking $q \to 1^-$ at fixed $s_i, s, s' \in \mathbb{R}$ (the Schwarzian/JT limit of `2506.02109` Eq. (C.1), obtained via the Mellin–Barnes–Agarwal integral in `2506.02109` App. D), the single-copy kernel reduces to the unitary $\mathrm{SL}(2,\mathbb{R})$ $6j$ symbol (Wilson function), which by Whipple/Bailey transformation is a sum of **two** balanced ${}_4F_3(1)$ series, $W_{\mathrm{SL}(2,\mathbb{R})} = c_1 F_1 + c_2 F_2$. Squaring gives
$$\mathcal{K}^{\mathrm{cDSSYK}}_{\mathrm{JT}}(s_1,s_2,s_3,s_4; s, s') = \left|\left\{\begin{matrix} s_1 & s_2 & s' \\ s_3 & s_4 & s \end{matrix}\right\}_{\mathrm{SL}(2,\mathbb{R})}\right|^2 = |c_1 F_1 + c_2 F_2|^2 = |c_1|^2 |F_1|^2 + |c_2|^2 |F_2|^2 + 2\operatorname{Re}(c_1 c_2^* F_1 F_2^*).$$
By contrast, for spinless real labels ($p_j^* = -p_j$, $v_r^* = -v_r$), the $\mathrm{SL}(2,\mathbb{C})$ $6j$ symbol (`2612.04480` Eq. (93), `\label{eq:OTOC:residues}`) is the **diagonal** sum over all four vertices:
$$S_{\mathrm{SL}(2,\mathbb{C})}(p, v) = \pi^3 \sum_{r=1}^4 R_r(p, v)\left[{}_4F_3\!\left(\begin{matrix}\{\tfrac{1}{2}-p_j+v_r\}_{j=1}^4 \\ \{1-v_j+v_r\}_{j\ne r}\end{matrix}; 1\right)\right]^2, \qquad R_r = \prod_{j\ne r}\frac{\Gamma(v_j-v_r)}{\Gamma(1-v_j+v_r)}\prod_{j=1}^4\frac{\Gamma(\tfrac{1}{2}-p_j+v_r)}{\Gamma(\tfrac{1}{2}+p_j-v_r)}.$$
This reveals three independent structural mismatches that persist for **all** $q \in (0,1]$:
1. **Functional mismatch & cross terms:** $\mathcal{K}^{\mathrm{cDSSYK}}_{\mathrm{JT}}$ contains the mixed interference term $2\operatorname{Re}(c_1 c_2^* F_1 F_2^*)$ and has $\Gamma(v_j - v_r)^2$ factors instead of $\Gamma(v_j - v_r)/\Gamma(1 - v_j + v_r)$. Table 2 shows the ratio $\mathcal{K}^{\mathrm{cDSSYK}}_{\mathrm{JT}} / \left\{\begin{smallmatrix}s_1&s_2&s'\\s_3&s_4&s\end{smallmatrix}\right\}_{\mathbb{C}}$ varies across orders of magnitude (e.g. from $+0.00270$ to $+2771.47$ to $-253224.56$ at fixed $(s_1,s_2,s_3,s_4,s)$ as $s'$ varies).
2. **Sign obstruction:** $\mathcal{K}^{\mathrm{cDSSYK}}_q = |R^{(q)}|^2 \ge 0$ is strictly nonnegative everywhere on real principal-series parameters $(s_1,s_2,s_3,s_4,s,s') \in \mathbb{R}^6$, at every $q \in (0,1]$ and in the heavy-observer limit $M \to \infty$. By contrast, the branch-cut-free $\mathrm{SL}(2,\mathbb{C})$ $6j$ symbol smoothly changes sign — e.g. from $+5.87733550$ at $s' = 2.1$ to $-2.50569442$ at $s' = 2.4$ (no vertex degeneracies occur for $s' > 1.3$ at $s_1=0.4, s_2=0.7, s_3=1.1, s_4=0.9, s=0.6$) — and in the heavy-observer limit $\mathbf{A}_{\mathrm{OTOC}}^{\mathrm{SL}(2,\mathbb{C})} = 2\mathcal{N}\operatorname{Re}\!\left[(2M)^{2iQ}\frac{\Gamma(iQ)}{\Gamma(1-iQ)}\Psi_s\Psi_t^*\right]$ oscillates infinitely often in sign as $M \to \infty$ (Table 2).
3. **Non-unitarity and missing spin sum:** In $\mathcal{H}_L \otimes \mathcal{H}_R$, the uncrossing operator $\mathcal{S}_L \otimes \mathcal{S}_R$ is unitary on $(s_{2L}, s_{2R}) \mapsto (s_{4L}, s_{4R})$. Imposing $H_L = H_R$ restricts both indices to the diagonal $s_{2L}=s_{2R}=s_2$, $s_{4L}=s_{4R}=s_4$ (equivalently suppressing the discrete $\mathrm{SL}(2,\mathbb{C})$ spin $n \in \mathbb{Z}$, since $s_L - s_R = -in$). Because the resulting kernel $|R^{(q)}(s_2, s_4)|^2$ is strictly positive, its off-diagonal inner product $\int_0^\infty d\mu(s_2)\,\mathcal{K}(s_2, s_4)\mathcal{K}(s_2, s_4')$ is strictly positive for all $s_4 \neq s_4'$ rather than vanishing — verified in Table 3 for both $\mu_R(s) = 2s\sinh(2\pi s)/\pi$ (converging to $0.07328744$) and $\mu_C(s) = 4s^2$ (converging to $0.00846934$). By contrast, unitarity of the $\mathrm{SL}(2,\mathbb{C})$ $6j$ symbol (`2612.04480` App. C, `\label{6j orthogonality}`) holds specifically because it sums over all spinning representations $n \in \mathbb{Z}$.

---

## 3. Exact Infinite-Temperature Limit of Narovlansky–Verlinde (`2310.16994`)

In `2310.16994`, the model sits at the **center** of the spectrum ($E_0 = 0$, $s_0 = \frac{\pi}{2\lambda}$), not the lower band edge of `2506.02109`. Writing $s_j = \frac{\pi}{2\lambda} - \frac{\omega_j}{2}$ (so $y_j = (\pi - \theta_j)/\lambda = \frac{\pi}{2\lambda} + \frac{\omega_j}{2}$ in `1811.02584` Eq. (5.4)), we have $q^{\pm i\pi/\lambda} = -1$, and:
- **Lemma:** For fixed $x, y \in \mathbb{C}$, as $\lambda \to 0^+$ ($q = e^{-\lambda} \to 1^-$),
  $$\frac{\Gamma_q(x \pm i\pi/\lambda)}{\Gamma_q(y \pm i\pi/\lambda)} = (1-q)^{y-x}\frac{(-q^y;q)_\infty}{(-q^x;q)_\infty} \longrightarrow \left(\frac{2}{\lambda}\right)^{x-y}$$
  with **zero** phase factor (unlike $\Gamma(x \pm iM)/\Gamma(y \pm iM) \sim M^{x-y} e^{\pm i\frac{\pi}{2}(x-y)}$ at the lower band edge).

Substituting into the Mellin–Barnes integral `1811.02584` Eq. (5.4) (where $\Gamma(u+1-l_a+\cdots)\Gamma(-u+l_a+\cdots) \sim e^{-2\pi|\operatorname{Im} u|}$ exponentially suppresses $|\operatorname{Im} u| \sim \pi/\lambda$!), all $\Gamma/\Gamma_q$ ratios cancel to $1$ and the two shifted factors $\Gamma_q(u - 2iy_4)\Gamma_q(u + i(y_1+y_3-y_4+y_2))$ supply $(2/\lambda)^{2u}$. Closing the contour to the left picks up the two $O(1)$ poles at $u = 0$ and $u = -iW$ (with $W = \frac{\omega_1+\omega_3-\omega_2-\omega_4}{2} = -Q$ for $\epsilon_j = -\omega_j/2$), giving for each single copy (up to an $\omega_j$-independent normalization constant):
$$A_{\mathrm{NV}}^{(1\text{-copy})}(\omega_j; \Delta_1, \Delta_2) \sim -\left(\frac{2}{\lambda}\right)^{iW}\Gamma(iW)\,\Gamma\!\big(\Delta_1+i\tfrac{\omega_{23}}{2}\big)\Gamma\!\big(\Delta_1+i\tfrac{\omega_{41}}{2}\big)\Gamma\!\big(\Delta_2+i\tfrac{\omega_{21}}{2}\big)\Gamma\!\big(\Delta_2+i\tfrac{\omega_{43}}{2}\big) + (\omega_j \to -\omega_j,\, W \to -W).$$
Table 4 verifies this formula numerically against the exact finite-$q$ Mellin–Barnes integral `1811.02584` Eq. (5.4) from $\lambda = 0.2$ down to $\lambda = 0.0025$, showing clean $O(\lambda)$ convergence ($|\text{ratio}-1| = 0.5158 \to 0.2498 \to 0.1228 \to 0.0486 \to 0.0242 \to 0.0121 \to 0.0060$).

Multiplying the two copies ($\Delta_1 = \frac{1}{2}+is$, $\Delta_2 = \frac{1}{2}+is'$ and $1-\Delta_a = \Delta_a^*$, swapping $\Delta_1 \leftrightarrow \Delta_2$ to match vertex labels $(12s),(23s'),(34s),(41s')$) yields, with $M_{\mathrm{eff}} = \frac{1}{\lambda}$ and $Q = \epsilon_1 - \epsilon_2 + \epsilon_3 - \epsilon_4$:
$$\mathbf{A}_{\mathrm{OTOC}}^{\mathrm{NV\,(2310)}}(\mathbf{s}) \propto \Big[(2M_{\mathrm{eff}})^{2iQ}\Gamma(iQ)^2\Psi_s\Psi_t^* + (2M_{\mathrm{eff}})^{-2iQ}\Gamma(-iQ)^2\Psi_s^*\Psi_t + \Gamma(iQ)\Gamma(-iQ)\big(|\Phi_1|^2 + |\Phi_2|^2\big)\Big],$$
where $\Phi_1 = \Gamma(\frac{1}{2}+is+i\epsilon_{12})\Gamma(\frac{1}{2}+is+i\epsilon_{34})\Gamma(\frac{1}{2}+is'+i\epsilon_{32})\Gamma(\frac{1}{2}+is'+i\epsilon_{14})$ and $\Phi_2 = \Phi_1|_{s\to -s,\, s'\to -s'}$. Note the **exact** correspondence with `2506.02109` Eq. (C.6): the $\beta = 0$ infinite-temperature model of `2310.16994` with $M_{\mathrm{eff}} = 1/\lambda$ is **identical** in its energy-space crossing kernel and time-domain OTOC to the $\tau = 0$ (`yVyWyVyW`, $t_1 = \frac{i}{4T}$, $t_2 = t$, $t_3 = -\frac{i}{4T}$, $t_4 = t - \frac{i}{2T}$) correlator of `2506.02109` Eq. (C.6) with $s_0 = M_{\mathrm{eff}}$ and $2\pi T = 1$! (Indeed, in `2506.02109` Eq. (C.6), setting $2\pi T = 1$ and $t_{31} = t_{42} = -i\pi$, $t_{43} = t - i\pi/2$ sets $2\pi - 2it_{31} = 2\pi - 2it_{42} = 0$ and $\pi - 2it_{43} = -2it$, eliminating all $e^{\pm\pi\omega_j}$ factors.)

---

## 4. Exact Evaluation of the Heavy-Observer Integral (`2506.02109` Eq. (C.6) & `2310.16994`)

Setting $t_{13} = t_{24} = 0$ (in `2310.16994`, or $t_{31} = t_{42} = -i\pi$ in `2506.02109` with $2\pi T = 1$ and $s_0 = M$), we integrate over $\omega$ and $\nu$ in closed form using Barnes's first lemma:
- For the `++` and `--` terms:
  $$\int_{-\infty}^\infty \frac{d\omega}{2\pi}\,\Gamma\!\big(\tfrac{1}{2}+i\omega-\tfrac{iQ}{2}\pm is\big)\Gamma\!\big(\tfrac{1}{2}-i\omega-\tfrac{iQ}{2}\pm is\big) = \frac{\Gamma(1-iQ)^2\Gamma(1-iQ\pm 2is)}{\Gamma(2-2iQ)} \equiv \psi_s(Q),$$
  which is identical to the wavefunction factor in `2612.04480` Eq. (116).
- For the mixed `+-` and `-+` terms:
  $$\int_{-\infty}^\infty \frac{d\omega}{2\pi}\,\Gamma\!\big(\tfrac{1}{2}+i\omega-\tfrac{iQ}{2}+is\big)\Gamma\!\big(\tfrac{1}{2}-i\omega-\tfrac{iQ}{2}+is\big)\Gamma\!\big(\tfrac{1}{2}-i\omega+\tfrac{iQ}{2}-is\big)\Gamma\!\big(\tfrac{1}{2}+i\omega+\tfrac{iQ}{2}-is\big) = \Gamma(1\pm i(Q-2s)) \equiv \tilde\psi_s(Q).$$

Thus the complete, exact 4-term heavy-observer OTOC of coupled DSSYK (for $L = \log(2M)$ and complex time $z = t - i\tau$) is:
$$\begin{aligned}
F_{\mathrm{cDSSYK}}(z) &= \rho(s)\rho(s')\int_{-\infty}^\infty \frac{dQ}{2\pi}\, e^{-2iQz}\Big[
e^{2iQL}\Gamma(iQ)^2\psi_s(Q)\psi_{s'}(Q)
+ e^{-2iQL}\Gamma(-iQ)^2\psi_s(-Q)\psi_{s'}(-Q) \\
&\qquad\qquad\qquad\qquad\qquad + \Gamma(iQ)\Gamma(-iQ)\big(\tilde\psi_s(Q)\tilde\psi_{s'}(Q) + \tilde\psi_s(-Q)\tilde\psi_{s'}(-Q)\big)
\Big].
\end{aligned}$$
The integrand is **analytic at $Q = 0$**: the double poles cancel via
$$\frac{e^{2iQL}}{(iQ)^2} + \frac{e^{-2iQL}}{(-iQ)^2} + \frac{2}{(iQ)(-iQ)} = \frac{4\sin^2(QL)}{Q^2} \xrightarrow{Q\to 0} 4L^2,$$
whose Fourier transform is the exact triangle function $2\max(L - |t|, 0)$. Normalizing by $G(0)^2$ multiplies $F_{\mathrm{cDSSYK}}$ by $\frac{1}{8\pi^2 T}$, reproducing `2506.02109`'s $\frac{2L}{8\pi^2 T} = \frac{\log(2s_0)}{4\pi^2 T}$ prefactor exactly!

### 4.1 Exact $2K_0$ shockwave kernel vs `2612.04480`'s $J_0$ kernel

Consider Term 1 (`++`) in terms of the scrambling variable $u = t - L = t - \log(2M)$, with $w = -iQ$ ($\operatorname{Re} w \in (-1,0)$):
$$I_{++}(u) = \rho(s)\rho(s')\int_{c-i\infty}^{c+i\infty}\frac{dw}{2\pi i}\, e^{(2u+i\pi)w}\,\Gamma(-w)^2\,\psi_s(iw)\psi_{s'}(iw).$$
Compare with the Mellin–Barnes representation of `2612.04480` Eqs. (117)–(118) (`\label{eq:OTOC-result}`, `\label{eq:B-integral}`; $z = e^u/2 = e^t/(4M)$):
$$B\!\left(\frac{e^u}{2}\right) = \rho(s)\rho(s')\int_{c-i\infty}^{c+i\infty}\frac{dw}{2\pi i}\, e^{2uw}\,\frac{\Gamma(-w)}{\Gamma(1+w)}\,\psi_s(iw)\psi_{s'}(iw).$$
Using the exact Mellin–Barnes transforms $\int \frac{dw}{2\pi i}(x/2)^{2w}\Gamma(-w)^2 = 2K_0(x)$ and $\int \frac{dw}{2\pi i}(x/2)^{2w}\frac{\Gamma(-w)}{\Gamma(1+w)} = J_0(x)$, together with $\int_0^\infty dp\,p^{2w+1}K_{2is}(p)^2 = 2^{2w-1}\psi_s(iw)$ and $2K_0(ix) = -\pi Y_0(x) - i\pi J_0(x)$, we obtain the **exact closed-form shockwave identity**:
$$I_{++}(u) = 4\rho(s)\rho(s')\int_0^\infty dp\,dq\, p K_{2is}(p)^2 q K_{2is'}(q)^2\,\Big[2K_0\!\left(i\frac{e^u pq}{2}\right)\Big] = -\pi\widetilde{B}\!\left(\frac{e^u}{2}\right) - i\pi B\!\left(\frac{e^u}{2}\right),$$
where $\widetilde{B}(z)$ replaces $J_0(zpq)$ by the Neumann function $Y_0(zpq)$, and shifting $u \to u - i\pi/2$ removes the factor of $i$:
$$I_{++}\!\left(u - \frac{i\pi}{2}\right) = 4\rho(s)\rho(s')\int_0^\infty dp\,dq\, p K_{2is}(p)^2 q K_{2is'}(q)^2\,\Big[2K_0\!\left(\frac{e^u pq}{2}\right)\Big].$$
Consequently $I_{++}(u)$ satisfies the **exact difference equation**
$$I_{++}(u) - I_{++}(u - i\pi) = -2\pi i\, B\!\left(\frac{e^u}{2}\right), \qquad \operatorname{Im} I_{++}(u) = -\pi\, B\!\left(\frac{e^u}{2}\right) \;\;(u \in \mathbb{R}).$$
All of these identities arise directly from Euler's reflection formula $e^{i\pi w}\Gamma(-w)^2 = \frac{-2\pi i}{1-e^{-2\pi i w}}\frac{\Gamma(-w)}{\Gamma(1+w)}$. In position space, while $\mathrm{dS}_3$ averages $e^{-izpq\cos\phi}$ over the compact circle $\phi \in [-\pi,\pi]$ to yield $J_0(zpq)$, coupled DSSYK integrates $e^{-izpq\cosh\eta}$ over the non-compact line $\eta \in (-\infty,\infty)$ (multiplicative Mellin convolution of two single-copy $e^{-y}$ shockwave phases under $Q_L = Q_R$) to yield $2K_0(izpq)$.

### 4.2 Why `2506.02109` Eq. (6.5) appeared to match the $n$-th expansion term — and where it breaks

The double-pole residue of $I_{++}(u - i\pi/2)$ at $w = n \in \mathbb{Z}_{\ge 0}$ is
$$-\frac{e^{2nu}}{(n!)^2}\Big[2u - 2\psi(n+1) + \frac{d}{dw}\log\big(\psi_s(iw)\psi_{s'}(iw)\big)\Big|_{w=n}\Big]\rho(s)\rho(s')\psi_s(in)\psi_{s'}(in).$$
Note that in `2506.02109` Eq. (6.5) (evaluated at $d=3$, $T = \frac{1}{2\pi}$, $t_{31} = t_{42} = -i\pi$, $s_0 = M$, where $G_{3+2n,2s}(-i\pi) = \frac{\Gamma(n+1\pm 2is)}{(4\pi)^{(3+2n)/2}\Gamma(n+3/2)}$), the $\log(s_0)$-leading coefficient of $\frac{(-1)^n}{(n!)^2}(e^t/(2M))^{2n}$ matches $4^{-n}$ times the $\frac{(-1)^n}{(n!)^2}(e^t/(4M))^{2n}$ coefficient of $B(e^t/(4M))$ **exactly** for all $n \ge 0$ (verified for $n=0,1,2,3$ in Table 5, and the time-dependent ratios $g_\Delta, g'_\Delta$ of `2506.02109` Eqs. (6.6)–(6.7) match $G_{5,2s}/G_{3,2s}$ to $< 1.2\times 10^{-31}$). However, this apparent agreement is an artifact of retaining only the $\log(s_0)$ piece of the double-pole residue of $I_{++}$:
1. At $t = O(t_{\mathrm{scr}})$ ($u = t - L = O(1)$), $2\log(2M) - 2t = -2u$ is $O(1)$ (not $O(\log M)$), so the linear-$t$ and digamma terms are of the **same order** as the $\log(2M)$ term.
2. At $t \ll t_{\mathrm{scr}}$, the linear decay $-2t$ (from the triangle $2\max(L - |t|, 0)$) dominates over $O(e^{2t}/M^2)$.
3. At $t = O(1)$, the mixed terms $\Gamma(iQ)\Gamma(-iQ)\big(\tilde\psi_s\tilde\psi_{s'} + \text{c.c.}\big)$ contribute an $O(1)$ fast-decaying component (Table 6).
4. At finite $t$ (not near $t_{\mathrm{scr}}$), `2506.02109` Sec. C.2 shows the mixed terms do not even factorize into two-point functions, and the leading factorized term carries $\frac{\log s_0}{4\pi^2 T}$.
5. **Sign reversal under the displaced-screen dictionary:**
   - At `yVyWyVyW` ($\tau = 0$, $t_{31}=t_{42}=-i\pi$, $t_{43} = t - i\pi/2$ in `2506.02109`, or $\beta = 0$ in `2310.16994`): `2612.04480` Eq. (134) (Sec. 5.2) has $1 - \frac{2a}{(4M)^2}\cosh(2t)$ (**scrambling**, $a = \frac{(1+4s^2)(1+4s'^2)}{9}$), whereas `2506.02109` Eq. (6.5) has $e^{2t_{43}} = -e^{2t}$, giving **anti-scrambling** $+a e^{2t}/(4s_0)^2$ (coming from $2K_0(e^{t-L}pq/2)$).
   - After the displaced-screen shift $t \to t + i\pi/2$ ($\tau = -\pi/2$): `2612.04480` Eq. (120) yields $\mathcal{F}_{12}(t) = 1 + \frac{2a}{(4M)^2}\cosh(2t) + \cdots$ (anti-scrambling that is real at early times $t \ll L$, growing above $1$ near $t \sim L$, and turning complex for $t \sim L$ and beyond before decaying), whereas coupled DSSYK yields a **complex** correlator already at $t = O(1)$, dominated at $t = 0,1$ by the mixed terms ($+53.61$ at $t=0$, $-4.06 - 22.13i$ at $t=1$) and satisfying $\operatorname{Im} F_{\mathrm{cDSSYK}}(t + i\pi/2) \approx -\pi B(e^t/(4M))$ for $t \gtrsim L$ (matching $\tau = 0$, not $\tau = -\pi/2$, Table 6).
   - Even at the self-dual boundary point $s = s' = 0$ ($\Delta_1 = \Delta_2 = \frac{1}{2}$, which lies in both the principal series and the complementary series $0 < \Delta < 1$ considered in `2506.02109`), $F_{\mathrm{cDSSYK}}(t)/F_{\mathrm{cDSSYK}}(0)$ drops to $0.297$ at $t = 6$ while $\mathcal{F}_{\mathrm{OTOC}}^{\mathrm{SL}(2,\mathbb{C})}(t) = 0.922$ (Table 6).

---

## 5. High-Precision Numerical Verification Tables

All numbers below are produced directly by [verify_pc014114.py](file://verify_pc014114.py) and stored in [verification_data.json](file://verification_data.json).

### Table 1: Symmetry & Heavy-Limit Verification of $\mathrm{SL}(2,\mathbb{C})$ and $\mathrm{SL}(2,\mathbb{R})$ $6j$ Symbols (40 dps)
Base point: $(s_1,s_2,s_3,s_4,s,s') = (0.4, 0.7, 1.1, 0.9, 0.6, 0.3)$.

| Check | Value / Residual |
|---|---|
| $\mathrm{SL}(2,\mathbb{C})$ $6j$ base value | $97.398845556706974877589 + 8.16434\times 10^{-38}i$ |
| Shadow $s_1 \to -s_1$ diff | $7.92264\times 10^{-37}$ |
| Shadow $(s_1,s_4) \to (-s_1,-s_4)$ diff | $7.64314\times 10^{-37}$ |
| Tetrahedral $(s_2,s_3,s_4,s_1,s',s)$ diff | $8.14622\times 10^{-37}$ |
| Regge $s_i \to \frac{1}{2}\sum s_j - s_i$ diff | $1.01388\times 10^{-36}$ |
| $\mathrm{SL}(2,\mathbb{R})$ $6j$ tetrahedral diff | $2.56688\times 10^{-41}$ |
| $\mathrm{SL}(2,\mathbb{R})$ $6j$ conj. $(s,s') \to (-s,-s')$ diff | $3.50311\times 10^{-41}$ |

Heavy-observer $r=1,3$ terms vs `2612.04480` Eq. (106) ($\epsilon = (0.3,-0.1,0.2,-0.4)$, $s=0.8$, $s'=0.5$, using $\Psi_s\Psi_t^*$; note the larger $\operatorname{Im}$ values at $M = 20, 80$ occur because $\mathbf{A}_{\mathrm{hv}}$ sits near zeros of $\cos(2Q\log 2M + \phi)$, whereas the full 4-term ratio $\mathbf{A}_{\mathrm{full}}/\mathbf{A}_{\mathrm{hv}}$ is strictly real — e.g. $1.0033, 0.9914, 1.00018, 1.00010$ as checked by independent verification):

| $M$ | $\mathbf{A}_{\mathrm{hv}}^{\mathrm{SL}(2,\mathbb{C})}$ | $\mathbf{A}_{r=1,3} / \mathbf{A}_{\mathrm{hv}}$ |
|---:|---:|---:|
| 10 | $+8.178347101\times 10^{-6}$ | $1.002367827 - 0.000905051i$ |
| 20 | $-4.399685643\times 10^{-9}$ | $1.000466907 + 0.0053954i$ |
| 30 | $-8.591398656\times 10^{-9}$ | $1.0002599 - 7.66554\times 10^{-6}i$ |
| 40 | $-2.021890305\times 10^{-9}$ | $1.00014689 - 3.88221\times 10^{-5}i$ |
| 80 | $-1.05174167\times 10^{-11}$ | $1.000037486 - 4.51082\times 10^{-5}i$ |

### Table 2: Exact Finite-$s_i$ Comparison ($\mathcal{K}^{\mathrm{cDSSYK}}_{\mathrm{JT}} = |6j_{\mathrm{SL}(2,\mathbb{R})}|^2$ vs $6j_{\mathrm{SL}(2,\mathbb{C})}$, 25 dps)

| $(s_1,s_2,s_3,s_4,s,s')$ | $\mathcal{K}^{\mathrm{cDSSYK}}_{\mathrm{JT}} = \|6j_{\mathbb{R}}\|^2$ | $6j_{\mathrm{SL}(2,\mathbb{C})}$ | Ratio $\mathcal{K}/6j_{\mathbb{C}}$ |
|---|---:|---:|---:|
| $(0.4,0.7,1.1,0.9,0.6,0.3)$ | $0.26299662214311$ | $+97.398845556707$ | $+0.002700202663$ |
| $(0.4,0.7,1.1,0.9,0.6,0.75)$ | $4.0266681480956$ | $+97.142209049701$ | $+0.041451272186$ |
| $(0.4,0.7,1.1,0.9,0.6,2.1)$ | $16288.830517851$ | $+5.8773354999531$ | $+2771.46515083$ |
| $(0.4,0.7,1.1,0.9,0.6,2.4)$ | $68866.20794896$ | $-2.5056944239576$ | $-27483.8812309$ |
| $(0.4,0.7,1.1,0.9,0.6,3.0)$ | $1391957.1612418$ | $-5.4969278995979$ | $-253224.562277$ |
| $(0.2,0.5,0.8,1.3,0.4,0.95)$ | $10.428973052246$ | $+79.942578790313$ | $+0.130455799776$ |
| $(1.0,1.2,0.7,0.5,0.3,0.75)$ | $0.28522286054227$ | $+105.89945248066$ | $+0.002693336499$ |
| $(0.3,0.8,1.5,0.6,1.1,0.45)$ | $4.2699208065367$ | $+72.471064168153$ | $+0.058918974843$ |
| $(0.5,0.9,1.3,0.7,0.2,0.85)$ | $0.13664885428675$ | $+49.118344539394$ | $+0.002782032977$ |

Heavy-observer sign check ($\epsilon = (0.3,-0.1,0.2,-0.4)$, $s=0.8$, $s'=0.5$): $\mathbf{A}_{\mathrm{SL}(2,\mathbb{C})}$ flips sign repeatedly ($M=10: +8.178\times 10^{-6}$, $M=20: -4.400\times 10^{-9}$, $M=30: -8.591\times 10^{-9}$, $M=50: -5.129\times 10^{-10}$, $M=100: +9.271\times 10^{-13}$), while $|z_1 + z_2|^2 > 0$ throughout ($0.1372, 0.0349, 0.0250, 0.0823, 0.1816$).

### Table 3: Non-Unitarity Convergence of $\mathcal{K}^{\mathrm{cDSSYK}}_{\mathrm{JT}}$ ($s_1=0.4, s_3=1.1, s=0.6, s'=0.3, s_4=0.9 \neq s_4'=1.4$)

| $s_2^{\max}$ | $N$ | $\int d\mu_R\,\mathcal{K}(s_2,s_4)\mathcal{K}(s_2,s_4')$ | $\int d\mu_C\,\mathcal{K}(s_2,s_4)\mathcal{K}(s_2,s_4')$ | Tail ($\mu_R$ integrand) |
|---:|---:|---:|---:|---:|
| 3.0 | 80 | $0.0732870658$ | $0.0084689867$ | $1.093\times 10^{-7}$ |
| 4.0 | 120 | $0.0732872905$ | $0.0084691957$ | $9.087\times 10^{-11}$ |
| 5.0 | 160 | $0.0732873853$ | $0.0084692902$ | $8.950\times 10^{-14}$ |
| 6.0 | 200 | $0.0732874389$ | $0.0084693438$ | $9.481\times 10^{-17}$ |

### Table 4: Exact Finite-$q$ Infinite-Temperature Limit (`2310.16994`, $\theta_j = \frac{\pi}{2} - \frac{\lambda\omega_j}{2}$, $\omega = (0.4,-0.2,0.7,-0.5)$, $s=0.6, s'=0.3$)

| $\lambda$ | $R^{(q)}_{\mathrm{full}} / A_{\mathrm{NV}}^{(1\text{-copy})}$ | $\|R^{(q)}_{\mathrm{full}}/A_{\mathrm{NV}}^{(1\text{-copy})} - 1\|$ |
|---:|---:|---:|
| 0.2000 | $1.08120797 + 0.50937927i$ | $5.1581\times 10^{-1}$ |
| 0.1000 | $1.06526416 + 0.24109937i$ | $2.4978\times 10^{-1}$ |
| 0.0500 | $1.03830663 + 0.11666901i$ | $1.2280\times 10^{-1}$ |
| 0.0200 | $1.01661661 + 0.04567974i$ | $4.8608\times 10^{-2}$ |
| 0.0100 | $1.00851804 + 0.02267094i$ | $2.4218\times 10^{-2}$ |
| 0.0050 | $1.00431093 + 0.01129288i$ | $1.2088\times 10^{-2}$ |
| 0.0025 | $1.00216838 + 0.00563574i$ | $6.0385\times 10^{-3}$ |

Quadrature convergence at $\lambda = 0.01$: $(N=200, T=7.0) \to 4.4751069964 - 1.2570546959i$; $(N=400, T=9.0)$ and $(N=800, T=12.0)$ both give $4.4751068905 - 1.2570543608i$.

### Table 5: Exact $2K_0$ Shockwave Identity, Difference Equation, and `2506.02109` Series Match ($s=0.8, s'=0.5$)

| $u$ | $B(e^u/2)$ | $I_{++}(u)$ | $\|(I_{++}(u)-I_{++}(u-i\pi))+2\pi i B\|$ | $K_0(izpq)$ grid err | $I_{++}(u-i\pi/2)$ | $K_0(zpq)$ grid err |
|---:|---:|---:|---:|---:|---:|---:|
| $-4.0$ | $0.9999336602$ | $9.6472362204 - 3.1413842411i$ | $3.09\times 10^{-37}$ | $3.83\times 10^{-11}$ | $9.6484861188$ | $3.82\times 10^{-11}$ |
| $-2.0$ | $0.9963991045$ | $5.6283334201 - 3.1302801067i$ | $3.14\times 10^{-37}$ | $3.43\times 10^{-11}$ | $5.6675981556$ | $3.42\times 10^{-11}$ |
| $-1.0$ | $0.9743375265$ | $3.5594798447 - 3.0609716154i$ | $2.96\times 10^{-38}$ | $3.23\times 10^{-11}$ | $3.7429658722$ | $3.21\times 10^{-11}$ |
| $0.0$ | $0.8457676948$ | $1.4098604837 - 2.6570575766i$ | $8.13\times 10^{-31}$ | $3.03\times 10^{-11}$ | $2.0261433390$ | $3.01\times 10^{-11}$ |
| $1.0$ | $0.4495927172$ | $-0.2149908472 - 1.4124371774i$ | $2.47\times 10^{-31}$ | $2.83\times 10^{-11}$ | $0.7928824460$ | $2.81\times 10^{-11}$ |
| $2.0$ | $0.0627705461$ | $-0.3334186641 - 0.1971994866i$ | $1.56\times 10^{-31}$ | $2.63\times 10^{-11}$ | $0.1986047029$ | $2.61\times 10^{-11}$ |

Grid convergence at $u = 0.0$ (error floor $\approx 3\times 10^{-11}$ is set by the lower cutoff $p_{\min} = 10^{-6}$): $N=400, 800, 1200, 2000$ all yield $1.409860483711 - 2.657057576599i$ (error $3.03\text{--}3.05\times 10^{-11}$).
Narovlansky `2506.02109` Eq. (6.5) $G_{5,2s}/G_{3,2s}$ check at $t = 0.5 - i\pi/2$: `chk_g_err = 6.46e-32`, `chk_gp_err = 1.20e-31`; and $4^n c_{2506}^{(n)} / c_{\mathrm{SL}(2,\mathbb{C})}^{(n)} = 1.0$ identically for $n = 0, 1, 2, 3$ ($c_{\mathrm{SL}(2,\mathbb{C})} = 1.0,\; 0.791111111111,\; 4.15175111111,\; 88.1526909388$).

### Table 6: Full 4-Term Coupled-DSSYK Time-Domain OTOC vs $\mathrm{SL}(2,\mathbb{C})$ Heavy-Observer OTOC ($M = M_{\mathrm{eff}} = 100$, $L = \log 200 \approx 5.2983$)

Cross-check between midpoint real-axis quadrature and independent 25-dps `mpmath` contour integral ($\operatorname{Im} Q = 0.2$): diff $= 5.79\times 10^{-13}$ at $(0,0)$ and $2.30\times 10^{-12}$ at $(0,-\pi/2)$. Midpoint convergence at $(t=2.0, \tau=-\pi/2)$: $(Q_{\max}, N) = (12, 4001), (18, 8001), (24, 16001)$ all give $7.858391830522 + 3.543128760098i$; $(30, 24001)$ gives $7.858391830525 + 3.543128760100i$.

**($s = 0.8$, $s' = 0.5$, screen $\tau = 0$):**

| $t$ | $F_{\mathrm{cDSSYK}}(t)$ | $F_{\mathrm{cDSSYK}}(t)/F_{\mathrm{cDSSYK}}(0)$ | $\mathcal{F}_{\mathrm{OTOC}}^{\mathrm{SL}(2,\mathbb{C})}(t)$ |
|---:|---:|---:|---:|
| 0.0 | $16.81506281$ | $1.00000000$ | $0.99999011$ |
| 1.0 | $12.35457924$ | $0.73473286$ | $0.99996280$ |
| 2.0 | $8.01606770$ | $0.47671946$ | $0.99973007$ |
| 3.0 | $6.21902008$ | $0.36984816$ | $0.99801182$ |
| 4.0 | $4.31356563$ | $0.25652986$ | $0.98560630$ |
| 5.0 | $2.50099684$ | $0.14873550$ | $0.90639388$ |
| 6.0 | $1.09410444$ | $0.06506693$ | $0.59344084$ |
| 7.0 | $0.31570491$ | $0.01877513$ | $0.14297713$ |
| 8.0 | $0.05761428$ | $0.00342635$ | $-0.00457753$ |
| 10.0 | $0.00152840$ | $0.00009089$ | $+0.00043003$ |

**($s = 0.8$, $s' = 0.5$, displaced screen $\tau = -\pi/2$, $t \to t + i\pi/2$; note $\mathcal{F}_{\mathrm{OTOC}}^{\mathrm{SL}(2,\mathbb{C})}(t + i\pi/2)$ is evaluated via Mellin–Barnes analytic continuation of $B(e^{\pm(t+i\pi/2)-L}/2)$, cross-checked against `2612.04480` App. B Eq. (170) / `B_splitrot`):**

| $t$ | $F_{\mathrm{cDSSYK}}(t + i\pi/2)$ | $\mathcal{F}_{\mathrm{OTOC}}^{\mathrm{SL}(2,\mathbb{C})}(t + i\pi/2)$ |
|---:|---:|---:|
| 0.0 | $+53.61003519 + 0.00000000i$ | $+1.00000989 - 0.00000000i$ |
| 1.0 | $-4.06117055 - 22.12777306i$ | $+1.00003721 - 0.00000000i$ |
| 2.0 | $+7.85839183 + 3.54312876i$ | $+1.00027017 - 0.00000000i$ |
| 3.0 | $+7.01236796 - 4.05840083i$ | $+1.00200138 - 0.00000000i$ |
| 4.0 | $+4.03817374 - 3.05976209i$ | $+1.01511660 - 0.00000000i$ |
| 5.0 | $+2.05936367 - 2.84204706i$ | $+1.13951627 - 0.00591560i$ |
| 6.0 | $+0.13000314 - 1.86459081i$ | $+1.41813595 - 1.20672994i$ |
| 7.0 | $-0.42172895 - 0.44939885i$ | $-1.01536185 - 0.56508687i$ |

**($s = s' = 0$, i.e., $\Delta_1 = \Delta_2 = \frac{1}{2}$ overlap of principal and complementary series, $\tau = 0$):**

| $t$ | $F_{\mathrm{cDSSYK}}(t)$ | $F_{\mathrm{cDSSYK}}(t)/F_{\mathrm{cDSSYK}}(0)$ | $\mathcal{F}_{\mathrm{OTOC}}^{\mathrm{SL}(2,\mathbb{C})}(t)$ |
|---:|---:|---:|---:|
| 0.0 | $13.28368314$ | $1.00000000$ | $0.99999861$ |
| 1.0 | $12.77171655$ | $0.96145899$ | $0.99999477$ |
| 2.0 | $11.43837324$ | $0.86108447$ | $0.99996208$ |
| 4.0 | $7.74229144$ | $0.58284223$ | $0.99795385$ |
| 5.0 | $5.79722959$ | $0.43641733$ | $0.98582810$ |
| 6.0 | $3.94762668$ | $0.29717862$ | $0.92167442$ |

---

## 6. Reproducibility

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  python3 submission/PC-014114/verify_pc014114.py
```

Outputs all six tables to stdout and writes `submission/PC-014114/verification_data.json` (runtime ~6.5 min on 1 CPU thread; requires `mpmath 1.3.0`, `numpy 2.2.6`, `scipy 1.15.3`).

---

## 7. Opened Sources

- D. Kim, T. Marini, D. Tietto, H. Verlinde, and J. Xu, *Diagrammatic rules for de Sitter worldline correlators: Some positive news for static patch observers*, [arXiv:2612.04480](https://arxiv.org/abs/2612.04480) (full LaTeX source `dS3-OTOC-HV3a.tex` and `ref.bib` downloaded and read; cites `Verlinde:2026SYK` as "Work in progress").
- V. Narovlansky, *Towards a microscopic description of de Sitter dynamics*, [arXiv:2506.02109](https://arxiv.org/abs/2506.02109) (full LaTeX source `main.tex`, updated May 2026, downloaded and read).
- V. Narovlansky and H. Verlinde, *Double-scaled SYK and de Sitter Holography*, [arXiv:2310.16994](https://arxiv.org/abs/2310.16994) (full LaTeX source `ds-syk-green.tex` downloaded and read).
- M. Berkooz, M. Isachenkov, V. Narovlansky, and G. Torrents, *Towards a full solution of the large $N$ double-scaled SYK model*, [arXiv:1811.02584](https://arxiv.org/abs/1811.02584) (full LaTeX source `Double_scaled_SYK.tex` downloaded and read; Secs. 5–6, Eq. (5.1), (5.4), (5.8), (6.1)).
- Literature search through Dec 2026 confirmed no prior work solves this comparison (checked `arXiv:2611.23453`, `arXiv:2607.14215`, `arXiv:2607.13137`, `arXiv:2607.14042`, `arXiv:2605.03037`, `arXiv:2604.21014`, `arXiv:2511.08743`, `arXiv:2605.05291`; none evaluates the coupled-DSSYK OTOC crossing kernel or compares it to `2612.04480`).
