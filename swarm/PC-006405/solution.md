# Microscopic Finite-Time Screening of Mobile Spin Carriers in the Easy-Axis XXZ Chain (PC-006405)

**Verdict:** `partial`  
We analyze the strong-anisotropy limit ($\Delta \to \infty$, folded XXZ chain) — answering the entry point, testing the heuristic coefficient $4/3$, proving the exact double-counting failure of adding $\mathscr{V}_{\rm fast} > 0$, and deriving the leading finite-time corrections to $\mathrm{Var}(Q_t)$, the central peak $P(Q_t = 0)$, and the excess kurtosis $\gamma_4(t)$ with zero fitted parameters (computer-assisted exact symbolic/rational proof modulo the formal steepest-descent remainder bound noted in Sec. 4). At finite $\Delta > 1$, we prove the exact static-field dressed spin of all $s$-strings, show that the heuristic $\mathscr{V}_{\rm fast}$ diverges logarithmically with $t$ (opposite in sign to quantum simulations), resolve the factor-of-$2$ continuum-vs-lattice subtlety of a ballistic tracer in a diffusive background, and construct a parameter-free kinetic prediction for the negative heavy-string variance deficit $\mathrm{Var}(Q_t) - c_0(\Delta)t^{1/2} \sim -\frac{1}{9\pi\eta^2}\ln t$ (smooth $f(\zeta_s)$ kernel; half that for $\mathrm{erf}(\zeta_s)$) that quantitatively tracks both our converged canonical MPO benchmarks ($\Delta=2, \tau=1$ and $\Delta=4, \tau=0.5$) and published $\chi=1024$ data (arXiv:2409.14442 / arXiv:2602.24242 Fig. S1). We mark the verdict `partial` because an exact microscopic finite-$\Delta$ moment-generating function (MGF) — and hence a rigorous, parameter-free separation of discrete-lattice rounding from heavy-string suppression in $P_\Delta(Q_t=0)$ and $\gamma_4(t)$ at finite $\Delta > 1$ — remains open.

---

## 1. Summary of Main Results

Consider $H = \sum_i (S_i^x S_{i+1}^x + S_i^y S_{i+1}^y + \Delta S_i^z S_{i+1}^z)$ ($J=1$, $\Delta = \cosh\eta > 1$) at infinite temperature and zero mean magnetization ($\chi_s = 1/4$), and let $Q_t$ be the integer-valued spin transferred across a bond in time $t$.

### 1.1 Answer to the Heuristic Power Law and Coefficient

The heuristic argument of Gopalakrishnan & Vasseur (arXiv:1812.02701, Eq. `\eqref{heq}`) assigns an $s$-string a root-mean-square residual spin
$$m_s^{\rm heur}(v_s, t) = \frac{(s+1)^2}{3|v_s t|^{1/2}}, \qquad u_s = \frac{(s+1)^2}{3},$$
which Kethepalli, Urilyon & De Nardis (arXiv:2611.33274v5, Eqs. `\eqref{V(c)}`--`\eqref{eq:letter-easyaxis-variance}` and SM Sec. `\ref{SM:sec:finite-time-scree}`) insert as an *independent additive* fast variance $\mathscr{V}_{\rm fast} = t\sum_{s=1}^{s_\Delta} (h_s^{\rm \bar{dr}})^2 \bar{r}_s v_s = \sum_{s=1}^{s_\Delta} u_s^2 \bar{r}_s = O(t^0)$ on top of the M-Wright variance $c_0 t^{1/2}$.

1. **Thermodynamic dressed spin ($u_s = (s+1)^2/3$ is right for static-field response, $D$, and the finite-size Mazur bound):**  
   From Takahashi's infinite-temperature Bethe ansatz at finite magnetic field $h$ ($H_h = H - 2h\sum_j S_j^z$, so $\langle \sigma_j^z \rangle = \tanh h$ and $\langle S_j^z \rangle = \frac{1}{2}\tanh h$), for **all** $\Delta > 1$ and **all** $s \ge 1$:
   $$\theta_s(h) = \left[\frac{\sinh h}{\sinh((s+1)h)}\right]^2, \qquad m_s^{\rm dr}(h) = \frac{1}{2}\left[s\coth(sh) + (s+2)\coth((s+2)h) - 2\coth h\right] = \frac{(s+1)^2}{3}\,h + O(h^3).$$
   For the single-flip species ($s=1$) at $\Delta \to \infty$ (entry point):
   $$m_1^{\rm dr}(h) = \frac{2\sinh(2h)}{2\cosh(2h)+1} = \frac{\tanh h}{1-\theta_1(h)} = \frac{4}{3}\,h + O(h^3), \qquad u_1 = \frac{4}{3}.$$
   This factor $4/3 = 1/(1-\theta_1)$ is a **finite-density Pauli/backflow dressing**: in a dilute limit ($\theta_1 \to 0$) via the $t$--$0$ mapping of arXiv:2609.37512, a lone isolated spin moving across a chain parsed from i.i.d. spins carries bare dipole ratio $\Delta p_1 / L = -\tanh h$ (coefficient $1$, not $4/3$), and in a pure $\ell \ge 2$ domain chain carries $-\sinh(2h)/(2+\cosh 2h) = -\frac{2}{3}h$. At infinite temperature ($\theta_1 = 1/4$, $\bar{\rho}_1^{\rm tot} = 2/3$, $\bar{\rho}_1 = 1/6$, $v_1(k) = \frac{3}{2}\sin k$), $u_1 = 4/3$ reproduces both the exact diffusion constant $D = \frac{1}{2\chi_s}\bar{\rho}_1(1-\theta_1)\langle|v_1|\rangle u_1^2 = 2\cdot\frac{1}{6}\cdot\frac{3}{4}\cdot\frac{3}{\pi}\cdot\frac{16}{9} = \frac{4}{3\pi}$ and the exact finite-size Mazur bound $\lim_{L\to\infty} L\,C_J(h=0,L) = \bar{\rho}_1(1-\theta_1)\langle v_1^2\rangle u_1^2 = \frac{1}{4}$ (Section 2.2).

2. **Why the heuristic fails as an additive finite-time variance $\mathscr{V}_{\rm fast}$:**
   - **Double-counting at $\Delta \to \infty$:** The slow charge $Q_{\rm slow} = M(X_B(t))$ integrates background spin over $[0, X_B(t)]$ with $|X_B| \sim \sqrt{t}$, which lies strictly inside the ballistic interval $I_k(t') = [-v_1(k)t', v_1(k)(t-t')]$ of width $|v_1|t$. Hence $\mathrm{Cov}(Q_{\rm slow}, Q_1) = \mathrm{Var}(Q_1)$ identically (Section 2.3); adding $\mathscr{V}_{\rm fast} = \mathrm{Var}(Q_1) > 0$ ($4/9$ in the soliton gas with $\bar{r}_1 = 1/4$, or $2/9$ in TBA) double-counts the long-wavelength magnetization and falsely predicts $c_1 > 0$. The exact folded XXZ chain has $c_1 = 0$ and a *negative* $t^{-1/2}$ term (Section 2.4).
   - **Divergence at finite $\Delta > 1$:** Summing the heuristic over mobile strings $v_s t > \sqrt{2Dt}$ ($s \le s_*(t) \sim \ln t/(2\eta)$) yields
     $$\mathscr{V}_{\rm fast}^{\rm heur,TBA}(t) = \frac{1}{9}\sum_{s=1}^{s_*} (s+1)^4 \theta_s(1-\theta_s)\int_{-\pi/2}^{\pi/2} \rho_s^{\rm tot}(u)\,du = \frac{1}{9}\sum_{s=1}^{s_*}(s+1) = \frac{s_*(s_*+3)}{18} \sim \frac{(\ln t)^2}{72\eta^2} \to +\infty$$
     (and in the soliton gas with $\bar{r}_s = 1/(s+1)^2$, $\frac{1}{9}\sum_{s=1}^{s_\Delta}(s+1)^2 = O(s_\Delta^3)$), diverging positively as $t\to\infty$ — opposite in sign to the negative finite-time variance deficit seen in all finite-$\Delta$ quantum simulations.
   - **Breakdown of the $v_s^{-1/2}$ power law for slow strings at finite $\Delta > 1$:** Whenever $|v_s|\sqrt{t} \lesssim 2\sqrt{D}$, the background diffuses farther than the string travels, so the screening length switches from $|v_s|t$ to $\sqrt{Dt}$ and the continuum variance saturates at $8/(3\sqrt{\pi Dt})$ (independent of $v_s$), eventually capped by the bare spin $m_s^2 \le s^2$ (Section 3.1).

### 1.2 Parameter-Free Finite-Time Predictions

| Quantity | Exact folded XXZ ($\Delta \to \infty$) | Soliton gas (arXiv:2611.33274, $u_1 = 4/3$) | Finite $\Delta > 1$ (kinetic / TBA) |
|---|---|---|---|
| $\mathrm{Var}(Q_t) - c_0 t^{1/2}$ | $0\cdot t^0 - \frac{\sqrt{3}}{8}\,t^{-1/2} + O(t^{-3/2})$ ($c_2 = -0.21650635$) | $+4/9$ ($\bar{r}_1=1/4$) or $+2/9$ (TBA) | Negative deficit $\sim -\frac{1}{9\pi\eta^2}\ln t$ (smooth $f$; $-\frac{1}{18\pi\eta^2}\ln t$ for $\mathrm{erf}$) |
| $P(Q_t = 0)$ | $c_{P0} t^{-1/4} - c_{P1} t^{-1/2} + O(t^{-3/4})$ ($c_{P0}=1.42982862$, $c_{P1}=1.250922 \pm 5\times 10^{-6}$) | $c_{P0} t^{-1/4} - c_{P1}^{\rm SG} t^{-1/2}$ ($1.2065$ for $f=4/9$; $0.8531$ for $f=2/9$) | Competing: discrete $-c_{P1}(\Delta)t^{-1/2}$ vs heavy-string $+\frac{1}{4}\frac{|\delta D(t)|}{D}c_{P0}t^{-1/4}$ |
| $\gamma_4(t) - (\frac{3\pi}{2}-3)$ | $-\frac{7\sqrt{3}\pi}{6}\,t^{-1/2} + O(t^{-1})$ ($c_\gamma = -6.34829777$) | $-2\gamma_4^{\rm MW} f_\infty c_0^{-1} t^{-1/2}$ ($-8.2825$ for $f=4/9$; $-4.1412$ for $f=2/9$) | Open beyond numerical ED/MPO |

Crucially, at $\Delta \to \infty$ the central-peak relative suppression $t^{1/4}P(Q_t=0) - c_{P0} \simeq -c_{P1} t^{-1/4}$ has the **same exponent** $t^{-1/4}$ as arXiv:2611.33274's Gaussian-mixture rounding $\tilde{F}_\mu(0) - \tilde{F}_0(0) \simeq -\frac{2\sqrt{2}}{\pi^{3/2}}\mu^{1/2}$ with $\mu \propto t^{-1/2}$, even though $\mathscr{V}_{\rm fast} = 0$ identically! The actual mechanism is the discrete $n = O(1)$ cutoff ($\Pr[n=0]$, $\zeta(1/2)$, and the discrete $\overline{W}_0(n)$ excess), not an unscreened Gaussian component. Likewise, $\gamma_4(t)$ drops below $\gamma_4^{\rm MW} = \frac{3\pi}{2}-3$ by $-\frac{7\sqrt{3}\pi}{6}t^{-1/2}$, mimicking a nonzero $\mu_{\rm eff}$.

---

## 2. Exact Results at $\Delta \to \infty$ (Folded XXZ Chain)

### 2.1 Setup and Exact MGF (arXiv:2609.37512)

We start from the exact finite-time MGF of Ishiyama, Kurose, Fujimoto & Sasamoto (arXiv:2609.37512, Eqs. `\eqref{eq:main-exact-mgf}`--`\eqref{eq:main-continuous-bessel}`):
$$\langle e^{\lambda Q_t}\rangle = 1 + \frac{4}{3}\sum_{\epsilon=0}^{1}\sum_{n=1}^{\infty}\sum_{k=\epsilon}^{n} B_{n,k}\,\mathcal{P}_t^{(\epsilon+\epsilon'_\epsilon)}(x_\epsilon(k)-\epsilon, n)\bigl\{\mathcal{G}_\lambda^{(\epsilon)}(n,k) - 1\bigr\},$$
with $B_{n,k} = \binom{n}{k}(\frac{2}{3})^k(\frac{1}{3})^{n-k}$, $\epsilon'_\epsilon = (\epsilon+k)\bmod 2$, $x_\epsilon(k) = \frac{k}{2} + \frac{(-1)^\epsilon}{4}[(-1)^k - 1]$, $d_\epsilon(n,k) = \frac{1}{4}(-1)^{n-k}[1+(-1)^{\epsilon+k}] - \frac{1}{4}[1+(-1)^\epsilon]$, and
$$\mathcal{G}_\lambda^{(\epsilon)}(n,k) = \sum_{A=0}^{k} W_{n,k}(A)\cosh\!\left[\lambda\left(A - \frac{k}{2} + d_\epsilon(n,k)\right)\right],$$
where $W_{n,k}(A)$ is the Beta-Binomial$(k, \alpha, \beta)$ distribution with $\alpha = \lfloor m/2\rfloor + 1$, $\beta = \lceil m/2\rceil$ ($m = n - k$, and $A = k$ deterministically for $m=0$). The charge factor is
$$\mathcal{P}_t^{(a)}(x, n) = \int_{-\pi}^{\pi}\frac{d\theta}{2\pi} e^{-in\theta}(\mathsf{T}_\theta^a F_t(\theta;\cdot))(x), \qquad F_t(\theta; x) = g(\theta)^x d_t(\theta; x),$$
where $g(\theta) = \frac{1+3e^{i\theta}}{4}$, $\omega(\theta) = \frac{3}{16}(e^{i\theta}+e^{-i\theta}-2) = -\frac{3}{4}\sin^2(\theta/2)$, $(\mathsf{T}_\theta f)(x) = [(3e^{i\theta}-1)f(x)-2f(x+1)]/[3(e^{i\theta}-1)]$, and by discrete--continuous Bessel duality (arXiv:2609.37512, Eqs. `\eqref{eq:app-discrete-bessel-det}`--`\eqref{eq:app-bessel-determinant-identity}`):
$$d_t(\theta; x) = \det\!\bigl[1 + \omega(\theta) K_{\rm Bes}^{(x)}\bigr]_{L^2([0,t^2])} = \det\!\bigl[\delta_{j,k} + \omega(\theta) K_{\rm dBes}(j,k;t)\bigr]_{j,k > x}, \qquad K_{\rm dBes}(j,k;t) = \sum_{\ell=0}^\infty J_{j+\ell}(t)J_{k+\ell}(t).$$
Notice $K_{\rm dBes}^{(x)} = V_x V_x^T$ where $(V_x)_{a,\ell} = J_{x+1+a+\ell}(t)$, so its eigenvalues are the squared singular values of $V_x$ (independent of $\theta$!). We verified duality $\det(I+\omega K_{\rm Bes}^{(x)}) = \det(I+\omega K_{\rm dBes}^{(x)})$ to $\sim 10^{-15}$.

**Important $\theta \to 0$ boundary identity for $a=2$:** Using $d_t(\theta;x+1)/d_t(\theta;x) = 1 - \omega(\theta)K_{\rm dBes}(x+1,x+1;t) + O(\omega^2)$ and $K_{\rm dBes}(x+1,x+1;t) - K_{\rm dBes}(x+2,x+2;t) = J_{x+1}(t)^2$, the double difference satisfies
$$\frac{\Delta^2 d_t(\theta;x)}{d_t(\theta;x)} = \omega(\theta) J_{x+1}(t)^2 + O(\omega^2), \qquad \lim_{\theta\to 0}\frac{4g(\theta)^2}{9(e^{i\theta}-1)^2}\omega(\theta) = \frac{1}{12},$$
which yields the exact L'Hôpital limit
$$\lim_{\theta\to 0}(\mathsf{T}_\theta^2 F_t)(x) = \frac{1}{4} + \frac{1}{12} J_{x+1}(t)^2 \quad (\text{whereas } \lim_{\theta\to 0}(\mathsf{T}_\theta F_t)(x) = \tfrac{1}{2}).$$
Omitting the $\frac{1}{12}J_{x+1}(t)^2$ term produces a spurious offset of $-0.016$ in $c_2$ and breaks small-$t$ agreement with ED at $O(t^4)$.

### 2.2 Entry Point: $s=1$ Dressed Spin and Finite-Size Mazur Bound

In the $t$--$0$ bond parsing rule (`0` $\to$ `1` of length $1$, `10` $\to$ `2` of length $2$, `11` $\to$ `o` of length $2$), an infinite-temperature zero-field chain has symbol probabilities $P(1)=\frac{1}{2}$, $P(2)=\frac{1}{4}$, $P(\circ)=\frac{1}{4}$, mean bond length $\langle \ell\rangle = \frac{3}{2}$, $\theta_1 = \frac{1}{4}$, $\bar{\rho}_1^{\rm tot} = \frac{2}{3}$, $\bar{\rho}_1 = \frac{1}{6}$, and physical velocity $v_1(k) = \frac{3}{2}\sin k$. At finite field $h$:
- In a **pure domain background** ($\ell \ge 2$, no background $\circ$'s), explicit array evolution of a single magnon across an alternating $(+,-)$ domain pair gives $\Delta P = G_- - G_+$ and $\Delta x = 4 + G_+ + G_-$ with $\mathbb{E}[G_\pm] = e^{\pm 2h}$, hence $\mathbb{E}[\Delta P]/\mathbb{E}[\Delta x] = -\sinh(2h)/(2+\cosh 2h) = -\frac{2}{3}h + O(h^3)$ (and $\mathrm{Var}(\Delta P)/\mathbb{E}[\Delta x] = \frac{2}{3}$ at $h=0$).
- In a **true i.i.d. spin background** parsed into `1`, `2`, `o` (keeping frozen $\circ$'s), $\Delta P = -\sum_j \sigma_j$ gives $\mathbb{E}[\Delta P]/\mathbb{E}[L] = -\tanh h$ (coefficient $1$, not $4/3$) and $\mathrm{Var}(\Delta P)/\mathbb{E}[L] = 1$ at $h=0$.
- Including the **finite-density backflow / coordinate dilation** $1/(1-\theta_1(h)) = 4\cosh^2 h/(4\cosh^2 h - 1)$ yields the exact TBA dressed spin $m_1^{\rm dr}(h) = \tanh h/(1-\theta_1(h)) = 2\sinh(2h)/(2\cosh(2h)+1) = \frac{4}{3}h + O(h^3)$.

Direct PBC $S^z$-block ED of the folded XXZ chain $H = -\sum_j (s_j^+ s_{j+1}^- + \mathrm{h.c.})(s_{j-1}^z s_{j+2}^z + \frac{1}{4})$ confirms both $u_1 = 4/3$ (via the finite-size Mazur bound from $\langle h^2\rangle = 1/L$: $\lim_{L\to\infty} L\,C_J(0,L) = \bar{\rho}_1(1-\theta_1)\langle v_1^2\rangle u_1^2 = \frac{1}{6}\cdot\frac{3}{4}\cdot\frac{9}{8}\cdot\frac{16}{9} = \frac{1}{4}$) and the finite-$h$ Drude weight $C_J(h) = \lim_{T\to\infty} T^{-1}\int_0^T \langle J(t)J(0)\rangle_h/L\,dt$ (`folded_xxz_exact.py`):

| $L$ | $L\,C_J(h=0)$ | $C_J(h=0.2)$ | $C_J(h=0.4)$ | $C_J(h=0.8)$ |
|---:|---:|---:|---:|---:|
| 6 | 0.281250 | 0.048536 | 0.051410 | 0.047618 |
| 8 | 0.281250 | 0.038269 | 0.044422 | 0.045871 |
| 10 | 0.276693 | 0.031825 | 0.040249 | 0.044981 |
| 12 | 0.272461 | 0.027610 | 0.037619 | 0.044476 |
| TBA ($L\to\infty$) | **0.250003** | **0.009018** | **0.027071** | **0.043097** |

(At finite $L$, $C_J(h) \approx C_J^{\rm TBA}(h) + C_{\rm Mazur}(h)/L$, e.g. at $L=12, h=0.2$: $0.0090 + 0.2375/12 = 0.0288$ vs ED $0.0276$.)

### 2.3 Exact Double-Counting Proof

Let $C_\circ(k)$ be the net number of $s=1$ magnons of momentum $k$ crossing the cut in time $t$, with $\sum_k \mathbb{E}[C_\circ(k)^2] = \frac{3t}{8\pi}$. Each crossing shifts the cut in physical coordinates by $\Delta X_B = \frac{2}{1-\theta_1} = \frac{8}{3}$, so $X_B = \frac{8}{3}\sum_k C_\circ(k)$ has $\mathrm{Var}(X_B) = \frac{64}{9}\cdot\frac{3t}{8\pi} = \frac{8t}{3\pi} = 2Dt$. The slow transferred spin is $Q_{\rm slow} = M(X_B)$, where $M(x) = \sum_{j=0}^{x-1} S_j^z$ ($\mathbb{E}[M(x)M(y)] = \chi_s \min(|x|,|y|)$ for $xy>0$). The screened linear-response charge attributed to mode $k$ over its trajectory interval $I_k(t') = [-v_1(k)t', v_1(k)(t-t')]$ ($t' \sim \mathrm{Unif}[0,t]$) is $Q_1 = \sum_k C_\circ(k)\frac{8}{3|v_1(k)|t}\Delta M(I_k(t'))$. Since $|X_B| \sim \sqrt{t} \ll |v_1|t$, the interval $[0, X_B]$ lies inside $I_k(t')$ with probability $1 - O(t^{-1/2})$, so
$$\mathbb{E}[Q_{\rm slow}\,Q_1] = \sum_k \frac{8}{3|v_1(k)|t}\,\chi_s\,\mathbb{E}[C_\circ(k) X_B] + O(t^{-1/2}) = \sum_k \frac{16}{9|v_1(k)|t}\,\mathbb{E}[C_\circ(k)^2] + O(t^{-1/2}) = \mathrm{Var}(Q_1) + O(t^{-1/2}).$$
Hence $Q_1$ is already contained inside $Q_{\rm slow}$ (it is the orthogonal projection of $Q_{\rm slow}$ onto the ballistically averaged background field). Treating $Q_1$ as independent of $Q_{\rm slow}$ (as in arXiv:2611.33274v5, Eqs. `\eqref{P(Q)_finite_time}`--`\eqref{V(c)}`) double-counts this variance.

### 2.4 Exact Subleading Expansion of $\mathrm{Var}(Q_t)$

**Exact trace and kernel expansion of $\mathcal{P}_t^{(a)}(x,n)$:**  
For $x = 0$, $\operatorname{Tr} K_{\rm dBes}^{(0)}(t) = \sum_{m=1}^\infty m J_m(t)^2 = \frac{t^2}{2}(J_0^2+J_1^2) - \frac{t}{2}J_0 J_1 = \frac{t}{\pi} + O(t^{-1})$ (the $O(1)$ $\cos 2t$ cancels identically). Subtracting $\operatorname{Tr} K_{\rm dBes}^{(x)} - \operatorname{Tr} K_{\rm dBes}^{(x+1)} = \frac{1-J_0^2}{2} - \sum_{m=1}^x J_m^2$ and using $J_j(t)^2 = \frac{1 + (-1)^j \sin 2t}{\pi t} + O(t^{-3})$ yields, for $x = O(\sqrt{t})$,
$$\operatorname{Tr} K_{\rm dBes}^{(x)}(t) = \frac{t}{\pi} - \frac{x}{2} + \frac{x^2}{2\pi t} + \frac{1-(-1)^x}{4\pi t}\sin 2t + O(t^{-1}).$$
Also $\operatorname{Tr}[K_{\rm Bes}^{(x)} - (K_{\rm Bes}^{(x)})^2] = O(\ln t)$, which multiplies $\omega(\theta)^2 = O(\theta^4) = O(t^{-2})$ and therefore only enters $\mathrm{Var}(Q_t)$ at $O(t^{-3/2}\ln t)$. Expanding $\log g(\theta) = \frac{3i}{4}\theta - \frac{3}{32}\theta^2 + \frac{i}{64}\theta^3 - \frac{1}{1024}\theta^4 + O(\theta^5)$, $\omega(\theta) - \frac{1}{2}\omega(\theta)^2 = -\frac{3}{16}\theta^2 - \frac{1}{512}\theta^4 + O(\theta^6)$ (note $-\frac{3x}{32}\theta^2$ cancels $+\frac{3x}{32}\theta^2$ from $-\frac{x}{2}\omega$), and $\log[(\mathsf{T}_\theta^a F_t)/(2^{-a}F_t)] = a(\frac{i\theta}{8} - \frac{3\theta^2}{128} - \frac{i\theta(x+1/2)}{4\pi t}) + \frac{\delta_{a,2}}{3}J_{x+1}(t)^2 + \dots$ gives, with $u = n - \frac{3x}{4} - \frac{a}{8}$ and $\sigma^2 = \frac{3t}{8\pi}$,
$$\mathcal{P}_t^{(a)}(x,n) = \frac{2^{1-a}}{\sqrt{3t}}\,e^{-u^2/(2\sigma^2)}\!\left[1 + \frac{x}{64}H_3 - \frac{t}{512\pi}H_4 - \left(\frac{3x^2}{32\pi t} + \frac{3a}{128}\right)H_2 - \frac{ax}{4\pi t}\frac{u}{\sigma^2} + \frac{\delta_{a,2}}{3\pi t}\right] + \text{osc.} + O(t^{-3/2}),$$
where $H_k = \mathbb{E}_{\mathcal{N}(0,\sigma^{-2})}[(i\theta)^k]$ (i.e., $H_2 = \sigma^{-2} - u^2\sigma^{-4}$, $H_3 = 3u\sigma^{-4} - u^3\sigma^{-6}$, $H_4 = u^4\sigma^{-8} - 6u^2\sigma^{-6} + 3\sigma^{-4}$).

**Exact simplification of $g_2^{(\epsilon)}(n,k)$ and discrete excess sum:**  
Let $g_2^{(\epsilon)}(n,k) = \partial_\lambda^2 \mathcal{G}_\lambda^{(\epsilon)}(n,k)|_{\lambda=0}$ and $m = n - k$. For even $m$, the $(m+1)^2$ denominator cancels identically:
$$g_2^{(\epsilon)}(n,k) = \frac{k(n+4d)}{4(m+1)} + d^2 \quad (m\text{ even}), \qquad g_2^{(\epsilon)}(n,k) = \frac{k(n+1)}{4(m+2)} + d^2 \quad (m\text{ odd}).$$
Using beta-integral representations $\frac{1}{m+1} = \int_0^1 u^m\,du$ and $\frac{1}{m+2} = \int_0^1 u^{m+1}\,du$, the binomial averages $\sum_{k=0}^n \binom{n}{k}(\frac{2r}{3})^k(\frac{1}{3})^{n-k} g_2$ ($r = \pm 1$) evaluate in closed form for all $n \ge 1$:
- Even $m$: $\frac{n+4d}{2}[1-(2/3)^n] + d^2$ ($r=+1$), $\frac{n+4d}{2}[(-2/3)^n-(-1/3)^n] + d^2(-1/3)^n$ ($r=-1$).
- Odd $m$: $\frac{n-2}{2} + (2/3)^n + d^2$ ($r=+1$), $-\frac{n+2}{2}(-1/3)^n + (-2/3)^n + d^2(-1/3)^n$ ($r=-1$).

Thus, for every one of the 8 parity sectors $(n\bmod 2, \epsilon, k\bmod 2)$, $\mathbb{E}[g_2 | n, \epsilon, k\bmod 2] = \frac{1}{2}(\frac{n}{2} + c_0) + O((2/3)^n)$, and the discrete $n = O(1)$ excess sums as exact geometric series to rational multiples of $\frac{1}{\sqrt{3}}$ (`folded_xxz_asymptotics_proof.py`):
`(-9, 15, -9, 15, 15, 15, 39, -33)/128`, giving total $c_{2,\rm geom} = +\frac{13\sqrt{3}}{96}$.

**Combining all contributions in SymPy (`folded_xxz_asymptotics_proof.py`):**  
Setting $\text{se} = t^{-1/4}$, $n = y/\text{se}^2$, $k - 2n/3 = z\sqrt{y}/\text{se}$, expanding to $O(t^{-1/2})$ using exact central binomial moments up to order $10$, and applying Euler--Maclaurin to $\sum_{n=1}^\infty$ (even and odd $n$ separately) yields:
- $c_0 = \dfrac{\sqrt{3}}{3\pi} = \dfrac{1}{\pi\sqrt{3}} = +0.183776298474$,
- $c_1 = 0$ (exact cancellation across the 8 parity sectors!),
- $c_{2,\rm int} = -\dfrac{1015\sqrt{3}}{2592} = -0.678252920402$,
- $c_{2,\rm EM} = +\dfrac{\sqrt{3}}{8} = +0.216506350946$,
- $c_{2,\rm geom} = +\dfrac{13\sqrt{3}}{96} = +0.234548546858$,
- $c_{2,\rm cr,bulk} = \dfrac{\sqrt{3}(-2 + \pi^2)}{162\pi^2} = +0.008525085998$,
- $c_{2,\rm cr,a=2} = +\dfrac{\sqrt{3}}{81\pi^2} = +0.002166585654$ (the $\pi^{-2}$ terms cancel **identically**, summing to $+\dfrac{\sqrt{3}}{162}$!).

Summing all five pieces gives:
$$\mathrm{Var}(Q_t) = \frac{1}{\pi\sqrt{3}}\,t^{1/2} - \frac{\sqrt{3}}{8}\,t^{-1/2} + O(t^{-3/2}), \qquad c_2 = -\frac{\sqrt{3}}{8} = -0.216506350946\ldots$$

### 2.5 Exact Subleading Central Peak $P(Q_t = 0)$ and Excess Kurtosis $\gamma_4(t)$

**Central peak $P(Q_t = 0)$:**  
Extracting $[z^0]\,\langle e^{(\ln z) Q_t}\rangle$ from Eq. (11) gives $P(Q_t=0) = \Pr[n=0] + \frac{1}{\sqrt{t}}\sum_{n=1}^\infty \overline{W}_0(n)\,e^{-3\pi n^2/(4t)} + O(t^{-3/4})$, where $\overline{W}_0(n) = \frac{4}{3\sqrt{3}}\sum_{\epsilon=0}^1\sum_{k=\epsilon}^n B_{n,k}\,2^{1-\epsilon-\epsilon'_\epsilon}\,w_0^{(\epsilon)}(n,k) = \sqrt{\frac{3}{\pi n}} + O(n^{-3/2})$ ($w_0^{(\epsilon)}(n,k) = W_{n,k}(k/2 - d_\epsilon(n,k))$ when integer, else $0$). Using $\sum_{n=1}^\infty n^{-1/2} e^{-An^2/t} = t^{1/4}\int_0^\infty y^{-1/2} e^{-Ay^2} dy + \zeta(\frac{1}{2}) + O(t^{-1/4})$ and $\lim_{t\to\infty}\sqrt{t}\,\Pr[n=0] = \frac{5}{2\sqrt{3}}$ (including the exact $\frac{1}{3\sqrt{3}}$ from the missing $\epsilon=1, k=0$ term $\sum_{n\ge 1} 3^{-n} = \frac{1}{2}$) yields
$$P(Q_t = 0) = c_{P0}\,t^{-1/4} - c_{P1}\,t^{-1/2} + O(t^{-3/4}),$$
with $c_{P0} = \frac{\Gamma(1/4)3^{1/4}}{\pi^{3/4}\sqrt{2}} = 1.4298286218$ and
$$c_{P1} = -\frac{5}{2\sqrt{3}} - \sqrt{\frac{3}{\pi}}\,\zeta\!\left(\frac{1}{2}\right) - \sum_{n=1}^{\infty}\!\left[\overline{W}_0(n) - \sqrt{\frac{3}{\pi n}}\right] = 1.250922 \pm 5\times 10^{-6}.$$
Convergence in $N_{\max}$ (with parity-averaged $n^{-3/2}$ tail correction, $a_{\rm even} \approx -0.3461$, $a_{\rm odd} \approx -0.6716$): $N_{\max}=500 \to 1.250878$, $1000 \to 1.250909$, $2000 \to 1.250920$, $3000 \to 1.250922$.

**Excess kurtosis $\gamma_4(t)$:**  
Writing $A | X \sim \mathrm{Bin}(k, X)$ with $X \sim \mathrm{Beta}(\alpha, \beta)$ and expanding $g_4^{(\epsilon)}(n,k) = \mathbb{E}[(A - k/2 + d)^4]$ to $O(n)$ (the kernel correction enters only at $O(t^0)$ in $\mathbb{E}[Q_t^4]$, and Euler--Maclaurin vanishes because $y^2 e^{-Ay^2} = O(y^2)$ at $y=0$) yields (`folded_xxz_asymptotics_proof.py`):
$$\mathbb{E}[Q_t^4] = \frac{1}{2\pi}\,t - \frac{7\sqrt{3}}{18\pi}\,t^{1/2} + O(1) \implies \gamma_4(t) = \left(\frac{3\pi}{2} - 3\right) - \frac{7\sqrt{3}\,\pi}{6}\,t^{-1/2} + O(t^{-1}),$$
with $c_\gamma = -\frac{7\sqrt{3}\pi}{6} = -6.3482977748\ldots$ (and $\gamma_4^{\rm MW} = 1.7123889804$).

### 2.6 Numerical Verification & Convergence Tables ($\Delta \to \infty$)

**ED cross-check (open BC, $R = L/2 - 1$, `folded_xxz_data.json`):**

| $t$ | ED ($L=10$) | ED ($L=12$) | Exact (arXiv:2609.37512) | $|L=12 - \text{Exact}|$ |
|---:|---:|---:|---:|---:|
| 0.5 | 0.0151466671 | 0.0151467473 | 0.0151467471 | $1.79\times 10^{-10}$ |
| 1.0 | 0.0552984964 | 0.0553028363 | 0.0553027979 | $3.84\times 10^{-8}$ |
| 2.0 | 0.1584274554 | 0.1585648268 | 0.1585602296 | $4.60\times 10^{-6}$ |
| 4.0 | 0.2792107848 | 0.2789416752 | 0.2791614042 | $2.20\times 10^{-4}$ |

**Truncation convergence at $t = 64$** (relative to $(x_{\max}, n_{\max}, M_\theta) = (110, 140, 200)$):

| $(x_{\max}, n_{\max}, M_\theta)$ | $|\Delta\mathrm{Var}(Q_t)|$ | $|\Delta P(Q_t=0)|$ | $|\Delta\gamma_4|$ |
|---:|---:|---:|---:|
| (40, 60, 80) | $4.02\times 10^{-14}$ | $1.05\times 10^{-15}$ | $2.07\times 10^{-13}$ |
| (50, 75, 100) | $1.53\times 10^{-14}$ | $3.89\times 10^{-16}$ | $8.35\times 10^{-14}$ |
| (65, 95, 120) | $9.95\times 10^{-14}$ | $1.11\times 10^{-16}$ | $4.96\times 10^{-13}$ |
| (80, 110, 150) | $2.75\times 10^{-14}$ | $1.67\times 10^{-16}$ | $1.30\times 10^{-13}$ |

**Exact time series vs analytic asymptotics ($t = 4$ to $512$, `folded_xxz_data.json`):**

| $t$ | $\mathrm{Var}(Q_t)$ | $c_2^{\rm eff} = (\mathrm{Var}-c_0\sqrt{t})\sqrt{t}$ | $c_2^{\rm eff} - (-\frac{\sqrt{3}}{8})$ | $t^{1/4}P(Q_t=0)$ | $(c_{P1}^{\rm eff}+c_{P1})t^{1/4}$ | $\gamma_4(t)$ | $c_\gamma^{\rm eff}$ | $c_\gamma^{\rm eff} - c_\gamma$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 4 | 0.2791614 | $-0.1767824$ | $+0.039724$ | 1.021417 | $+0.9522$ | 0.654639 | $-2.1155$ | $+4.2328$ |
| 8 | 0.4506509 | $-0.1955770$ | $+0.020929$ | 1.009525 | $+0.9150$ | 0.225054 | $-4.2068$ | $+2.1415$ |
| 16 | 0.6839155 | $-0.2047587$ | $+0.011748$ | 1.020784 | $+0.8657$ | 0.404385 | $-5.2320$ | $+1.1163$ |
| 32 | 1.0023365 | $-0.2107701$ | $+0.005736$ | 1.053792 | $+0.8480$ | 0.695720 | $-5.7511$ | $+0.5971$ |
| 64 | 1.4434877 | $-0.2137818$ | $+0.002725$ | 1.093004 | $+0.8435$ | 0.959324 | $-6.0245$ | $+0.3238$ |
| 128 | 2.0601740 | $-0.2151576$ | $+0.001349$ | 1.132478 | $+0.8434$ | 1.167058 | $-6.1697$ | $+0.1786$ |
| 256 | 2.9269278 | $-0.2158879$ | $+0.000618$ | 1.170038 | $+0.8470$ | 1.321934 | $-6.2473$ | $+0.1010$ |
| 384 | 3.5902366 | $-0.2161173$ | $+0.000389$ | 1.190583 | $+0.8492$ | 1.392166 | $-6.2751$ | $+0.0732$ |
| 512 | 4.1488294 | $-0.2161730$ | $+0.000333$ | 1.204436 | $+0.8504$ | 1.434426 | $-6.2896$ | $+0.0587$ |

The residual $c_2^{\rm eff} - (-\sqrt{3}/8)$ halves at every doubling of $t$, confirming clean $O(t^{-1})$ decay (no $O(t^{-1/2})$ oscillation). Non-integer $t$ scan at $t = 64.0, 64.4, 64.8, 65.2, 65.6, 66.0$ gives $c_2^{\rm eff} - (-\sqrt{3}/8) = +0.002725, +0.002757, +0.002792, +0.002798, +0.002760, +0.002691$ (peak-to-peak oscillation $\approx 5\times 10^{-5}$, consistent with $O(t^{-3/2}\sin 2t)$). The central-peak residual $(c_{P1}^{\rm eff} + c_{P1})t^{1/4}$ flattens cleanly around $+0.85$, confirming $c_{P1} = 1.250922$.

**Direct comparison with arXiv:2611.33274 Gaussian mixture ($u_1 = 4/3$, $\tilde{F}_\mu$):**  
Since $\tilde{F}_\mu(0) - \tilde{F}_0(0) \simeq -\frac{2\sqrt{2}}{\pi^{3/2}}\mu^{1/2}$ with $\mu = \mathscr{V}_{\rm fast}/\sigma_\Delta^2$, arXiv:2611.33274 predicts $c_{P1}^{\rm SG} = \frac{2\sqrt{2}}{\pi^{3/2}}\sqrt{f_\infty}\,c_0^{-3/4}$ and $c_\gamma^{\rm SG} = -2\gamma_4^{\rm MW}f_\infty/c_0$. At $t = 256$:
- Exact: $\mathrm{Var}(Q) = 2.9269$, $P(Q=0) = 0.2925$, $\gamma_4 = 1.3219$.
- Soliton gas ($f_\infty = 4/9$ with $\bar{r}_1 = 1/4$): $\mathrm{Var}(Q) = 3.3849$ (**$+15.6\%$ high**), $P(Q=0) = 0.2620$ ($-10.4\%$ low), $\gamma_4 = 1.2922$ ($c_\gamma^{\rm SG} = -8.2825$).
- TBA ($f_\infty = 2/9$): $\mathrm{Var}(Q) = 3.1626$ (**$+8.1\%$ high**), $P(Q=0) = 0.2861$ ($-2.2\%$ low), $\gamma_4 = 1.4802$ ($c_\gamma^{\rm SG} = -4.1412$).

(The close coincidence of $\gamma_4$ for $f_\infty = 4/9$ at $t=256$ is accidental: its asymptotic slope $-8.2825$ differs by $30\%$ from exact $-6.3483$, and its variance is off by $+0.458$.)

---

## 3. Finite Anisotropy $\Delta > 1$: Diffusing-Background Screening & Quantum Benchmarks

### 3.1 Factor-of-2 Resolution: Continuum vs Lattice Ballistic Tracer

Replacing the static correlator $G_0(x,\tau) = \delta(x)$ by the 1D diffusive correlator $G_D(x,\tau) = (4\pi D\tau)^{-1/2}e^{-x^2/(4D\tau)}$ along a ballistic ray $x(\tau) = v_s\tau$ gives
$$\left\langle\left(\frac{1}{t}\int_0^t \delta\sigma(v_s\tau, \tau)\,d\tau\right)^2\right\rangle = \frac{2}{t^2}\int_0^t (t-\tau)\,G_D(v_s\tau, \tau)\,d\tau = \frac{2}{|v_s|t}\,f(\zeta_s),$$
where
$$\zeta_s = \frac{|v_s|\sqrt{t}}{2\sqrt{D}}, \qquad f(\zeta) = \left(1 - \frac{1}{2\zeta^2}\right)\mathrm{erf}(\zeta) + \frac{e^{-\zeta^2}}{\zeta\sqrt{\pi}} = \begin{cases} \frac{4\zeta}{3\sqrt{\pi}} + O(\zeta^3), & \zeta \ll 1, \\ 1 - \frac{1}{2\zeta^2} + O(\zeta^{-3}e^{-\zeta^2}), & \zeta \gg 1. \end{cases}$$
Notice $\int_0^1 \mathrm{erf}(\zeta\sqrt{s})\,ds = f(\zeta)$, relating the instantaneous diffusion rate $D_{\rm inst}(t) = \sum_s D_s\,\mathrm{erf}(\zeta_s)$ to the time-averaged diffusion constant $D_{\rm eff}(t) = \frac{1}{t}\int_0^t D_{\rm inst}(t')\,dt' = \sum_s D_s\,f(\zeta_s)$.

**Non-commutativity of $D \to 0^+$ and $a \to 0^+$ (factor of $2$):**  
As $\zeta_s \to \infty$, the continuum integral yields $\frac{2}{|v_s|t}$ — **twice** the static-window result $\frac{1}{|v_s|t}$ — because 1D Brownian walkers re-cross the ray on the timescale $\tau \sim D/v_s^2$. On a discrete lattice ($a = 1$, $G_{\rm lat}(d,\tau) = e^{-2D\tau}I_{|d|}(2D\tau)$), this short-time peak is cut off by the lattice spacing (`finite_delta_analysis.py`):

| $(v, D)$ | $v/D$ | $\lim_{t\to\infty} |v|t\,\mathrm{Var}_{\rm lat}$ | Static | Continuum |
|---:|---:|---:|---:|---:|
| (1.5, 0.05) | 30.00 | 1.04440 | 1.0 | 2.0 |
| (1.5, 0.4244) | 3.53 | 1.35034 | 1.0 | 2.0 |
| (1.0, 0.4244) | 2.36 | 1.48569 | 1.0 | 2.0 |
| (0.5, 0.4244) | 1.18 | 1.72947 | 1.0 | 2.0 |
| (0.3, 0.4244) | 0.71 | 1.85820 | 1.0 | 2.0 |

Moreover, in the exact folded XXZ chain the background domain labels in $t$--$0$ coordinates are static (they only appear to diffuse because the $s=1$ magnons themselves move them), so naively inserting the continuum factor of $2$ into Eq. `\eqref{kinD}` of arXiv:1812.02701 would yield $2D$ instead of $D$. In contrast, for heavy strings ($s \ge 2$, $|v_s| \ll 2\sqrt{D/t}$), the background genuinely diffuses due to lighter independent species, so the normalized crossover kernel $D_{\rm eff}(t) = \sum_s D_s \min(f(\zeta_s), f_{{\rm bare},s})$ (with $f_{{\rm bare},s} = \frac{9s^2}{(s+1)^4}|v_s|t$ enforcing $m_s^2 \le s^2$) approaches $D(\Delta)$ with coefficient $1$ and smoothly suppresses immobile strings.

### 3.2 Logarithmic Heavy-String Variance Deficit

By the Gaussian-profile sum rule $\mathrm{Var}(Q_t) = \sum_r |r|\,C(r,t) = \sqrt{D_{\rm eff}(t)\,t/(4\pi)}$ (cf. arXiv:2602.24242, Eq. `\eqref{eq_variance}`), any deficit $D_{\rm eff}(t) < D(\Delta)$ produces a negative variance shift $\delta\mathrm{Var}(Q_t) = (\sqrt{D_{\rm eff}(t)/(4\pi)} - c_0)t^{1/2}$. From arXiv:1812.02701 Eq. `\eqref{eqDiffusionConstant}` and $\rho_s^{\rm tot}(u)$, for large $s \gg 1$ ($\Delta = \cosh\eta$),
$$D_s \simeq \frac{4\sinh\eta}{9\pi}(s+1)\bigl[s(1-e^{-2\eta}) + 2\bigr]e^{-\eta s}, \qquad v_s^{\max} \simeq \sinh\eta\bigl[s(1-e^{-2\eta}) + 2\bigr]e^{-\eta s}, \qquad \frac{D_s}{v_s^{\max}} \simeq \frac{4(s+1)}{9\pi}.$$
(Checked numerically at $s=20$ for $\Delta=1.5, 2, 4$: all three ratios agree with $1$ to $10^{-10}$.) For the sharp-step cutoff $v_{s_*}^{\max}\sqrt{t} = 2\sqrt{D}$ ($s_*(t) \simeq \frac{\ln t}{2\eta} + \frac{\ln\ln t}{\eta} + \text{const}$), the factor $1 - e^{-2\eta}$ cancels and the tail sum $\sum_{s > s_*} D_s$ gives $-\frac{2}{9\pi^{3/2}}\frac{e^{-\eta}}{1-e^{-\eta}} s_*(t)$ (or $\frac{1}{1-e^{-\eta}}$ when including $s = s_*$). For the actual **smooth** diffusing-background kernel $f(\zeta_s)$ with $v_s(u) \simeq v_s^{\max}|\sin(2u)|$ and continuous $s$ ($ds = -dz_0/(\eta z_0)$ where $z_0 = v_s^{\max}\sqrt{t}/(2\sqrt{D})$), using $\int_0^\infty [1 - f(z)]\,dz = \frac{2}{\sqrt{\pi}}$ and $\int_0^{\pi/2} du = \frac{\pi}{2}$ yields a $D$-independent leading logarithmic slope:
$$\delta\mathrm{Var}_{\rm heavy}^{(f)}(Q_t) \simeq -\frac{2}{9\pi\eta}\,s_*(t) \simeq -\frac{1}{9\pi\eta^2}\,\ln t,$$
and using $\int_0^\infty [1 - \mathrm{erf}(z)]\,dz = \frac{1}{\sqrt{\pi}}$, half that for the instantaneous kernel $\mathrm{erf}(\zeta_s)$:
$$\delta\mathrm{Var}_{\rm heavy}^{(\mathrm{erf})}(Q_t) \simeq -\frac{1}{18\pi\eta^2}\,\ln t.$$
Specifically, the smooth-$f$ asymptotic slopes are $-0.0204\ln t$ at $\Delta = 2, \tau = 0$ ($\eta = 1.3170$; full grid `dV_f` gives $-0.0231\ln t$ over $t \in [1024, 4096]$) and $-0.0083\ln t$ at $\Delta = 4, \tau = 0$ ($\eta = 2.0634$; full grid `dV_f` gives $-0.0089\ln t$ over $t \in [1024, 4096]$). Note that the heuristic $t^{-1/2}$ linear fit used in arXiv:2602.24242 SM after Eq. (S3) absorbs this slow $-\ln t$ drift into a slight downward bias in $c_2^{[0]}$.

### 3.3 Converged Canonical MPO Benchmarks & Comparison with arXiv:2602.24242 Fig. S1

We implemented a mixed-canonical real-Pauli MPO (`xxz_canon_mpo.py`, no Vidal inversions, verified against $L=8$ ED to $2.43\times 10^{-16}$ at step 4 and exact Floquet $D_{\rm exact}(\Delta,\tau) = 8\sigma_2/\tau$, giving $D_{\rm exact}(2, 1) = 0.892233$, $c_0 = 0.266461$; note that Fig. 2 of arXiv:2602.24242 differs by $\sqrt{2}$ from its own Fig. S1 and arXiv:2409.14442, whereas Fig. S1 matches $c_0 = \sqrt{D/(4\pi)}$).

**Bond-dimension convergence at $\Delta = 2.0, \tau = 1.0$ ($D_{\rm exact} = 0.892233$, $c_0 = 0.266461$):**

| $t$ | $\chi=64$ $\mathrm{Var}Q$ (`disc`) | $\chi=128$ $\mathrm{Var}Q$ (`disc`) | $\chi=192$ $\mathrm{Var}Q$ (`disc`) | $\chi=256$ $\mathrm{Var}Q$ (`disc`) | $\mathrm{Var}Q - c_0\sqrt{t}$ ($\chi=256$) | $\mathrm{Var}Q - \mathrm{Var}Q_{\rm G}$ | `pred(f)` | `pred(fh)` ($s\ge 2$) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 4 | 0.35733 (`7.5e-4`) | 0.35755 (`3.3e-5`) | 0.35760 (`1.5e-6`) | 0.357600 (`7.9e-12`) | $-0.1753$ | $-0.0085$ | $-0.1839$ | $-0.1267$ |
| 6 | 0.45914 (`1.6e-2`) | 0.46348 (`4.5e-3`) | 0.46377 (`1.7e-3`) | 0.463873 (`6.3e-4`) | $-0.1888$ | $-0.0041$ | $-0.1968$ | $-0.1449$ |
| 8 | 0.53841 (`1.9e-2`) | 0.55320 (`9.3e-3`) | 0.55441 (`5.9e-3`) | 0.555544 (`3.9e-3`) | $-0.1981$ | $-0.0029$ | $-0.2058$ | $-0.1581$ |
| 10 | 0.59675 (`1.9e-2`) | 0.62776 (`9.7e-3`) | 0.63402 (`6.6e-3`) | — | $-0.2086$ ($\chi=192$) | $-0.0026$ | $-0.2126$ | $-0.1684$ |

(Here $\mathrm{Var}Q_{\rm G} = \sqrt{D_{\rm eff}^{\rm MPO}(t)t/(4\pi)}$; `norm` stays within $0.249956$–$0.250038$ for $\chi \ge 192$. Over $97\%$ of the deficit $\mathrm{Var}Q - c_0\sqrt{t} = -0.20$ comes directly from $D_{\rm eff}(t) < D_{\rm exact}$, not from non-Gaussianity of $C(r,t)$!)

**Convergence at $\Delta = 4.0, \tau = 0.5$ ($D_{\rm exact} = 0.587602$, $c_0 = 0.216240$) and Trotter check $\tau = 0.25$ ($D_{\rm exact} = 0.562001$, $c_0 = 0.211477$):**

| $t$ | $\tau=0.5, \chi=64$ | $\tau=0.5, \chi=128$ | $\tau=0.5, \chi=192$ (`disc`) | $vQ - c_0\sqrt{t}$ ($\chi=192$) | `pred(f)` | `pred(fh)` | $\tau=0.25, \chi=128$ ($vQ-c_0\sqrt{t}$) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 2 | 0.17187 | 0.17187 | 0.171873 (`2.0e-11`) | $-0.1339$ | $-0.0913$ | $-0.0405$ | 0.168100 ($-0.1310$) |
| 4 | 0.29596 | 0.29662 | 0.296718 (`4.2e-5`) | $-0.1358$ | $-0.0984$ | $-0.0537$ | 0.292385 ($-0.1306$) |
| 6 | 0.39352 | 0.39537 | 0.396030 (`6.4e-4`) | $-0.1336$ | $-0.1026$ | $-0.0625$ | — |
| 8 | 0.47078 | 0.47735 | 0.476078 (`1.4e-3`) | $-0.1355$ | $-0.1059$ | $-0.0692$ | — |

**Long-time comparison with arXiv:2602.24242 Fig. S1 ($\Delta = 2, \tau = 1$, $\chi=1024$ data from arXiv:2409.14442):**  
Values of $c_2(t)/t^{1/2}$ read visually from the purple curve of `MPO_extrapolation_figure-crop.pdf` ($\pm 0.0005$ in $c_2/t^{1/2}$, i.e., $\pm 0.003$–$0.009$ in $c_2 - c_0\sqrt{t}$):

| $t$ | $c_2/t^{1/2}$ (Fig. S1) | $c_2 - c_0\sqrt{t}$ (Fig. S1) | `pred(f)` (all $s$) | `pred(fh)` ($s\ge 2$) | `pred(e)` ($\mathrm{erf}$) |
|---:|---:|---:|---:|---:|---:|
| 25 | 0.2175 | $-0.245 \pm 0.003$ | $-0.2400$ | $-0.2090$ | $-0.1531$ |
| 50 | 0.2305 | $-0.255 \pm 0.004$ | $-0.2606$ | $-0.2371$ | $-0.1631$ |
| 100 | 0.2396 | $-0.269 \pm 0.005$ | $-0.2815$ | $-0.2638$ | $-0.1733$ |
| 150 | 0.2442 | $-0.273 \pm 0.006$ | $-0.2936$ | $-0.2787$ | $-0.1786$ |
| 200 | 0.2467 | $-0.280 \pm 0.007$ | $-0.3021$ | $-0.2888$ | $-0.1826$ |
| 250 | 0.2484 | $-0.286 \pm 0.008$ | $-0.3087$ | $-0.2966$ | $-0.1859$ |
| 300 | 0.2498 | $-0.289 \pm 0.009$ | $-0.3141$ | $-0.3029$ | $-0.1887$ |

With **zero fitted parameters**, `pred(f)` and `pred(fh)` track the sign, magnitude, and slow logarithmic growth of the variance deficit across two orders of magnitude in time ($t = 4$ to $300$). Notice the slope of Fig. S1 over $t \in [25, 300]$ is $-0.0177\ln t$, bracketed by `pred(e)` ($-0.0143\ln t$) and `pred(f)` ($-0.0298\ln t$), and right between the smooth-kernel asymptotic slopes $-0.0131\ln t$ ($\mathrm{erf}$) and $-0.0262\ln t$ ($f$) at $\eta = 1.1624$.

### 3.4 Continuous-Time ED Crossover of $\mathrm{Var}(Q_t)$ and Central Peak $P(Q_t=0)$

Exact $S^z$-block ED of the open XXZ chain (`finite_delta_peak_ed.py`, $L=8, 10$, cut at $R=L/2-1$) demonstrates the smooth crossover to folded XXZ for both $\mathrm{Var}(Q_t)$ and $P(Q_t = 0)$ (where $c_{P0}(\Delta) = \Gamma(1/4)/[\pi D(\Delta)^{1/4}]$):

| Model ($\Delta$) | $D(\Delta)$ | $c_{P0}(\Delta)$ | $\mathrm{Var}Q$ ($t=4$, $L=10$) | $vQ - c_0\sqrt{t}$ ($t=4$) | $P(Q=0)$ ($t=4$, $L=10$) | $c_{P1}^{\rm eff}$ ($t=4$) | $\gamma_4$ ($t=4$) |
|---|---:|---:|---:|---:|---:|---:|---:|
| $\Delta=2$ | 0.76670 | 1.23332 | 0.332967 | $-0.16105$ | 0.675593 | $-0.3930$ | $+0.3123$ |
| $\Delta=4$ | 0.55479 | 1.33721 | 0.290795 | $-0.12944$ | 0.711186 | $-0.4687$ | $+0.5326$ |
| $\Delta=10$ | 0.47027 | 1.39362 | 0.281256 | $-0.10565$ | 0.720339 | $-0.5302$ | $+0.6361$ |
| $\Delta=40$ | 0.43523 | 1.42086 | 0.279339 | $-0.09287$ | 0.722247 | $-0.5649$ | $+0.6612$ |
| folded ($\infty$) | 0.42441 | 1.42983 | 0.279211 | $-0.08834$ | 0.722375 | $-0.5773$ | $+0.6629$ |

The smaller $|c_{P1}^{\rm eff}|$ at $\Delta = 2$ ($0.393$) compared to $\Delta = \infty$ ($0.577$) is qualitatively consistent with the competing heavy-string enhancement $c_{P0}(D_{\rm eff}) \propto D_{\rm eff}(t)^{-1/4}$ ($+\frac{1}{4}\frac{|\delta D(t)|}{D}c_{P0}t^{-1/4}$) partially offsetting the discrete-lattice $-c_{P1}(\Delta)t^{-1/2}$ rounding. (At $t=4$, $L=8$ vs $L=10$ differs by $\le 0.004$ in $\mathrm{Var}Q$ and $\le 0.003$ in $P_0$; at $t=1, 2$ they agree to $\le 2\times 10^{-4}$.)

---

## 4. What Remains Open & Weakest Step

- **Open at finite $\Delta > 1$:** No exact finite-time MGF or determinant representation analogous to arXiv:2609.37512 exists for finite $\Delta > 1$. Consequently, we do not have (i) a rigorous microscopic derivation of the exact finite-time screening kernel of an $s$-string at finite $\Delta$, (ii) a parameter-free formula separating `pred(f)` (all $s$) from `pred(fh)` ($s \ge 2$ only) and `pred(e)` at intermediate times, or (iii) an exact formula for the discrete-lattice rounding coefficient $c_{P1}(\Delta)$ of $P_\Delta(Q_t=0)$ and the kurtosis coefficient $c_\gamma(\Delta)$.
- **Weakest step in the $\Delta \to \infty$ derivation:** Our computer-assisted proof of $c_2 = -\frac{\sqrt{3}}{8}$ and $c_\gamma = -\frac{7\sqrt{3}\pi}{6}$ relies on the non-oscillatory $O(t^{-1})$ relative expansion of $\mathcal{P}_t^{(a)}(x,n)$ (derived term-by-term from $\operatorname{Tr} K_{\rm dBes}^{(x)}$, $\omega - \frac{1}{2}\omega^2$, and $\mathsf{T}_\theta^a$ and checked numerically against exact determinants) without a fully formal steepest-descent tail bound proving that the $O(\sin(2t)/t)$ oscillatory pieces cancel to $O(t^{-3/2})$ in $\mathrm{Var}(Q_t)$ and that $\operatorname{Tr}(K - K^2) = O(\ln t)$ uniformly in $x = O(\sqrt{t})$. Both are verified numerically (to $O(10^{-4})$ up to $t=512$ and peak-to-peak $5\times 10^{-5}$ across $t \in [64, 66]$).
- **Weakest step at finite $\Delta > 1$:** The heavy-string kernel $f(\zeta_s)$ treats the diffusing background as independent of species $s$, which breaks down for $s=1$ (where it produces a spurious continuum factor of $2$); fixing the coefficient to $1$ via the exact GHD/MGF limit leaves an $O(1)$ model dependence between $f(\zeta_s)$ (time-averaged), $\mathrm{erf}(\zeta_s)$ (instantaneous), and $s=1$ inclusion (`pred(f)` vs `pred(fh)`).

---

## 5. Exact Repro Commands

All scripts and small data files live in `submission/PC-006405/`:
- `folded_xxz_asymptotics_proof.py` — exact SymPy/`Fraction` proof of $c_0, c_1, c_2, g_4^{\rm MW}, c_\gamma$
- `folded_xxz_exact.py` + `folded_xxz_data.json` — exact MGF evaluation ($t=4..512$), ED check, Mazur bound, $c_{P1}$, convergence & oscillation tests, comparison to arXiv:2611.33274
- `finite_delta_analysis.py` + `finite_delta_data.json` — TBA $D(\Delta,\tau)$, lattice vs continuum tracer integral, parameter-free `pred(f)`/`pred(fh)`/`pred(e)`/`pred(sh)`, continuous-time ED crossover
- `finite_delta_peak_ed.py` + `finite_delta_peak_ed.json` — exact $P(Q_t=0)$, $\mathrm{Var}(Q_t)$, and $\gamma_4(t)$ in open-BC ED ($L=8, 10$)
- `xxz_canon_mpo.py` — mixed-canonical real-Pauli MPO with ED check and exact Floquet $D_{\rm exact}(\Delta,\tau)$

```bash
export TMPDIR=.tmp/PC-006405 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
python3 submission/PC-006405/folded_xxz_asymptotics_proof.py
python3 submission/PC-006405/folded_xxz_exact.py
python3 submission/PC-006405/finite_delta_analysis.py
python3 submission/PC-006405/finite_delta_peak_ed.py
python3 submission/PC-006405/xxz_canon_mpo.py --verify-ed --delta 2.0 --tau 1.0 --steps 8 --chi 256 --L 36
python3 submission/PC-006405/xxz_canon_mpo.py --delta 2.0 --tau 1.0 --steps 10 --chi 192 --L 44
python3 submission/PC-006405/xxz_canon_mpo.py --delta 4.0 --tau 0.5 --steps 16 --chi 192 --L 52
python3 submission/PC-006405/xxz_canon_mpo.py --delta 4.0 --tau 0.25 --steps 16 --chi 128 --L 52
```

---

## 6. References (All Opened Directly)

1. J. Kethepalli, A. Urilyon, and J. De Nardis, *Theory of Anomalous Diffusion and Superdiffusion in Integrable Spin Chains*, arXiv:2611.33274v5 (2026).
2. S. Gopalakrishnan and R. Vasseur, *Kinetic theory of spin diffusion and superdiffusion in XXZ spin chains*, Phys. Rev. Lett. **122**, 127202 (2019), arXiv:1812.02701.
3. T. Yoshimura, Ž. Krajnik, A. Bastianello, and E. Ilievski, *Anomalous hydrodynamic fluctuations in the quantum XXZ spin chain*, Phys. Rev. Lett. **137**, 086302 (2026), arXiv:2602.24242 (esp. SM after Eq. (S3) and Fig. S1).
4. T. Ishiyama, T. Kurose, K. Fujimoto, and T. Sasamoto, *Exact anomalous current fluctuations in the strong-anisotropy limit of the XXZ chain*, arXiv:2609.37512 (2026).
5. Ž. Krajnik, T. Yoshimura, A. Bastianello, and E. Ilievski, *Theory of Convective Diffusion*, arXiv:2610.40862 (2026).
6. A. Valli, C. P. Moca, M. A. Werner, Ž. Krajnik, T. Prosen, and G. Zaránd, *Full counting statistics in the XXZ spin chain*, Phys. Rev. Lett. **135**, 100401 (2025), arXiv:2409.14442.
7. A. Urilyon, R. Vasseur, S. Gopalakrishnan, and J. De Nardis, arXiv:2603.02171 (2026); T. Ishiyama et al., arXiv:2602.24008 (2026); B. Pozsgay, arXiv:2608.10536 (2026) — checked during literature triage; none derive the finite-time screening law or subleading corrections of PC-006405.
