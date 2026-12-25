# A Planckian bound on the dynamical entropy rate for Gaussian pointers at every time step (PC-010133)

## 1. Summary

**Partial answer: a bound is proved for Gaussian pointers at every time step; the question is open for general measurements at fixed time step.**

We study the long-time Connes–Narnhofer–Thirring (CNT) dynamical entropy rate
$$s_{\mathrm{CNT}} = \lim_{n \to \infty} \lim_{V \to \infty} \frac{S_{\mathrm{CNT}}}{n\,\delta t}, \qquad S_{\mathrm{CNT}} = H(M_1,\dots,M_n) - \sum_{i=1}^n H(M_i) + \sum_{i=1}^n I(M_i : R)$$
(in natural units $\hbar = k_B = 1$, so temperature $T = 1/\beta$, and Shannon/von Neumann entropies in nats) for a non-critical short-range lattice Hamiltonian $H$ initialized in its Gibbs state $\rho = e^{-\beta H}/Z$ purified by the thermofield double (TFD) $|\sqrt{\rho}\rangle_{AR}$, under repeated stroboscopic monitoring at step $\delta t > 0$ of a mesoscopic fluctuation $Q = V^{-1/2}\sum_x (Q_x - \langle Q_x \rangle)$ by continuous, $V$-independent Kraus operators $\{K_m(Q)\}$.

Under the thermodynamic-limit emergent Gaussianity of $Q(t)$ established in Cao (arXiv:2507.20914v5, *Phys. Rev. Lett.* 137, 030402, 2026) and Cao (arXiv:2603.15753, *Phys. Rev. A*, 2026), we obtain the following (numbers are produced by [`reproduce_pc010133.py`](./reproduce_pc010133.py) and stored in [`data_summary.json`](./data_summary.json)):

1. **Gaussian pointers at any fixed $\delta t$ (Theorem 1, proved).** For $K_m(Q)\propto e^{-(\gamma Q-m)^2/4}$, every $\delta t>0$, every strength $\gamma>0$ and every bath spectral density $J(\omega)\ge0$,
   $$s_{\mathrm{CNT}}^{\mathrm{Gauss}}(\delta t, \gamma, J) \le \frac{1}{\pi}\int_0^{\pi/\delta t} d\omega\, g\!\left(\tfrac{1}{2}\coth\tfrac{\beta\omega}{2}\right) \le \frac{\pi}{3}\,\frac{k_B T}{\hbar} \approx 1.0472\,\frac{k_B T}{\hbar},$$
   with $g(\nu) = (\nu+\tfrac{1}{2})\ln(\nu+\tfrac{1}{2}) - (\nu-\tfrac{1}{2})\ln(\nu-\tfrac{1}{2})$. The same bound holds for stable Gaussian phase feedback $K_m(Q) \propto e^{-(\gamma Q - m)^2/4} e^{i\alpha m \gamma Q}$ (Section 5).

2. **Finite time steps exceed the small-step value (Theorem 2 and numerics).** With the definitions of $G_K$ and $G_R$ printed in arXiv:2507.20914, the fluctuation-dissipation theorem (FDT) reads $\operatorname{Im} G_R = \frac{1}{2}\tanh(\beta\omega/2)\, G_K$, not $\frac{1}{2}\tanh(\beta\omega)\,G_K$ as printed there. With the corrected relation our numerical optimum for real Gaussian pointers as $\delta t\to0$ is $0.2787\,k_BT/\hbar$ (the paper reports $0.375$). At finite $\delta t$, baths whose spectrum is mirror-symmetric about $\pi/\delta t$ have commuting stroboscopic observables and no measurement backaction. The numerical optimum in this class is $\beta s_{\mathrm{CNT}} = 0.4751$ at $\delta t\approx1.5\beta$, and an analytic upper bound for the class is $0.4772$. Hence any bound of the form $c\,k_BT/\hbar$ needs $c\ge0.475$.

3. **Small-step limit for other smooth measurements (derived, not fully proved).** For smooth families $K_m(\sqrt{\delta t}\,Q)$ with $p_m(0)>0$, zero mean phase drift and a stable effective Hamiltonian, we derive a rate formula **assuming convergence to the diffusive Gaussian limit**. Under this assumption, measurements without outcome-correlated phases do not exceed the real Gaussian optimum, while negative outcome-correlated phase feedback reaches $\beta s_{\mathrm{CNT}} = 0.3211 > 0.2787$; all cases obey $\beta s_{\mathrm{CNT}}\le0.9669$.

4. **Non-Gaussian measurements at finite $\delta t$.** Projective Gaussian readout is optimal on baths whose stroboscopic outcomes are independent and identically distributed. For other baths we only give examples (two-outcome and few-outcome measurements); they are not a bound.

**What is known about the constant.** For Gaussian pointers the optimal constant lies in $[0.475, \pi/3]$. For the full class of measurements in the question only $c\ge0.475$ is known; no upper bound is given for non-Gaussian $K_m$ at fixed $\delta t$ outside the i.i.d. commuting case.

---

## 2. Emergent Gaussianity, Free-Boson Representation, and Exact KMS FDT

By cluster decomposition and Lieb–Robinson bounds in any short-range non-critical thermal state $\rho = e^{-\beta H}/Z$ (arXiv:2507.20914v5 End Matter; arXiv:2603.15753 Appendix A), taking $V \to \infty$ at fixed $(n, \delta t)$ renders all multi-time correlation functions of $Q(t)$ — including cross-TFD correlators $\operatorname{Tr}[\sqrt{\rho}\, Q(t_1)\cdots Q(t_a)\sqrt{\rho}\, Q(s_1)\cdots Q(s_b)]$ — strictly Gaussian (Wick-factorized preserving operator order). Consequently, any monitoring protocol whose Kraus operators $\{K_m(Q)\}$ are continuous functions of $Q$ independent of $V$ has the exact same outcome statistics $p(m_1,\dots,m_n)$ and marginal Holevo informations $I(M_s : R)$ as a thermal bath of independent harmonic oscillators
$$H = \sum_j \omega_j a_j^\dagger a_j \quad (\omega_j > 0), \qquad Q = \sum_j \lambda_j x_j, \qquad x_j = \frac{a_j + a_j^\dagger}{\sqrt{2}}, \quad p_j = \frac{a_j - a_j^\dagger}{i\sqrt{2}},$$
with spectral density $J(\omega) = \pi \sum_j \lambda_j^2 \delta(\omega - \omega_j) \ge 0$ ($\omega > 0$) and thermal symplectic eigenvalues $\nu_j = \langle x_j^2 \rangle = \langle p_j^2 \rangle = \frac{1}{2}\coth(\beta\omega_j/2)$.

### Exact two-point functions and KMS FDT check
Using $x_j(t) = x_j \cos(\omega_j t) + p_j \sin(\omega_j t)$ and $[x_j(t), x_j(0)] = -i\sin(\omega_j t)$, the symmetric Keldysh correlator and causal response function are
$$C_K(t) := \frac{1}{2}\langle\{Q(t), Q(0)\}\rangle = \sum_j \lambda_j^2 \nu_j \cos(\omega_j t) = \int_0^\infty \frac{d\omega}{\pi}\, \frac{1}{2}\coth\!\left(\frac{\beta\omega}{2}\right) J(\omega)\cos(\omega t),$$
$$\chi_+(t) := \theta(t)\, i\langle[Q(t), Q(0)]\rangle = \theta(t)\sum_j \lambda_j^2 \sin(\omega_j t) = \theta(t)\int_0^\infty \frac{d\omega}{\pi}\, J(\omega)\sin(\omega t).$$
In Cao's convention (arXiv:2507.20914v5 / PRL 137, 030402 Eq. (15a)–(15b); Eq. (13) in v1),
$$G_K(\omega) = \int_{-\infty}^\infty C_K(t)\, e^{i\omega t}\, dt = \frac{1}{2}\coth\!\left(\frac{\beta|\omega|}{2}\right) J(|\omega|),$$
$$G_R(\omega) = \frac{i}{2}\int_0^\infty \langle[Q(t), Q(0)]\rangle\, e^{i\omega t}\, dt = \frac{1}{2}\int_0^\infty \chi_+(t)\, e^{i(\omega + i0^+)t}\, dt.$$
Using $\int_0^\infty \sin(\omega_j t) e^{i(\omega+i0^+)t} dt = \mathcal{P}\frac{\omega_j}{\omega_j^2 - \omega^2} + \frac{i\pi}{2}[\delta(\omega - \omega_j) - \delta(\omega + \omega_j)]$, we obtain
$$\operatorname{Im} G_R(\omega) = \frac{1}{4}\operatorname{sgn}(\omega) J(|\omega|) = \frac{1}{2}\tanh\!\left(\frac{\beta\omega}{2}\right) G_K(\omega). \tag{1}$$
**Correction to arXiv:2507.20914:** In arXiv:2507.20914 (after Eq. (15b) in v5 / Eq. (13) in v1), the text prints $\operatorname{Im} G_R(\omega) = \frac{1}{2}\tanh(\beta\omega) G_K(\omega)$ (and the public notebook `multitime-lattice2.ipynb` uses `GQ = GK * np.tanh(bws)`). In Section 1B of `reproduce_pc010133.py`, direct numerical Fourier transformation of $\chi_+(t)$ for $J(\omega) = \omega/(1+\omega^2)^2$ at $\omega = 1, \beta = 1$ yields $\operatorname{Im} G_R(1) = 0.062500$, matching $\frac{1}{2}\tanh(\beta\omega/2) G_K(1) = 0.062500$ exactly (whereas $\frac{1}{2}\tanh(\beta\omega) G_K(1) = 0.103003$).

Meanwhile, the TFD cross-correlator for each mode is $\langle x_j^R x_j^A(t) \rangle_{\mathrm{TFD}} = c_{\mathrm{TFD},j}\cos(\omega_j t)$ and $\langle p_j^R x_j^A(t) \rangle_{\mathrm{TFD}} = -c_{\mathrm{TFD},j}\sin(\omega_j t)$ with $c_{\mathrm{TFD},j} = \frac{1}{2\sinh(\beta\omega_j/2)}$ and $\nu_j^2 - c_{\mathrm{TFD},j}^2 = \frac{1}{4}$, confirming that the TFD weight $\frac{\beta\omega}{\sinh(\beta\omega)}$ in Eq. (16) of arXiv:2507.20914v5 (Eq. (14) in v1) is exact for $\rho = e^{-\beta H}/Z$.

---

## 3. Theorem 1: Finite-$\delta t$ Gaussian Identity and the $\frac{\pi}{3}$ Bound

Consider the general Gaussian pointer Kraus family (absorbing any constant scale factor into $\gamma > 0$, independent of $V$; arXiv:2507.20914v5 Eq. (14)):
$$K_m(Q) = \frac{1}{(2\pi)^{1/4}} e^{-(\gamma Q - m)^2 / 4}, \qquad m \in \mathbb{R}.$$
(Any general Gaussian pointer $(2\pi\sigma^2)^{-1/4} e^{-(Q - m)^2/(4\sigma^2)}$ is equivalent up to $m \mapsto m/\sigma$, $\gamma = 1/\sigma$, leaving $S_{\mathrm{CNT}}$ strictly invariant.)

### Step 1: Exact multi-time covariance matrix
Implementing $K_m(Q)$ via an auxiliary oscillator $(x_k, p_k)$ initialized in $|0\rangle$ ($\langle x_k^2 \rangle = \langle p_k^2 \rangle = \frac{1}{2}$, $[x_k, p_k] = i$) coupled by $U_k = e^{-i(\gamma/\sqrt{2}) p_k Q(t_k)}$ and reading $m_k = \sqrt{2}\, x_k$, Heisenberg evolution gives
$$\tilde m_j = \sqrt{2}\, x_j + \gamma Q(t_j) - \frac{\gamma^2}{\sqrt{2}} \sum_{k < j} p_k\, \chi_+(t_j - t_k),$$
yielding the exact $n \times n$ outcome covariance matrix $\Sigma_{jl} = \langle \tilde m_j \tilde m_l \rangle$:
$$\Sigma_{jl} = \delta_{jl} + \gamma^2 C_K((j - l)\delta t) + \frac{\gamma^4}{4} \sum_{k=1}^{\min(j,l)-1} \chi_+((j-k)\delta t)\chi_+((l-k)\delta t). \tag{2}$$
In `reproduce_pc010133.py` Section 1A, Eq. (2) matches direct $2(M+n)\times 2(M+n)$ symplectic matrix evolution ($M=40, n=5$) to $2.22 \times 10^{-16}$.

If $\sum_{r=1}^\infty \chi_+(r\delta t)^2 = \infty$, then $\Sigma_{ss} \to \infty$ as $s \to \infty$, so $I(M_s : R) \to 0$ while $H(M_1,\dots,M_n) - \sum_{s=1}^n H(M_s) \le 0$, giving $s_{\mathrm{CNT}} \le 0$. Assuming $\Delta_{\mathrm{ba}} := \frac{\gamma^4}{4}\sum_{r=1}^\infty \chi_+(r\delta t)^2 < \infty$ and $\langle Q^2 \rangle < \infty$, as $j, l \to \infty$ with $j - l$ fixed, $\Sigma_{jl}$ approaches the stationary Toeplitz matrix with symbol on $\theta \in [-\pi, \pi]$:
$$1 + X(\theta) := 1 + \tilde G_K^{(\delta t)}(\theta) + |\tilde G_R^{(\delta t)}(\theta)|^2,$$
where, by Poisson summation ($\chi_+(0^+) = 0$ for any bounded lattice operator $Q_x$),
$$\tilde G_K^{(\delta t)}(\theta) = \frac{\gamma^2}{\delta t}\sum_{k\in\mathbb{Z}} G_K\!\left(\frac{\theta + 2\pi k}{\delta t}\right), \qquad \tilde G_R^{(\delta t)}(\theta) = \frac{\gamma^2}{2}\sum_{r=1}^\infty \chi_+(r\delta t) e^{i r\theta} = \frac{\gamma^2}{\delta t}\sum_{k\in\mathbb{Z}} G_R\!\left(\frac{\theta + 2\pi k}{\delta t}\right).$$
Let $\mathbb{E}_\theta[f] := \int_{-\pi}^\pi \frac{d\theta}{2\pi} f(\theta)$. Then $\Sigma_\infty := \lim_{s\to\infty}\Sigma_{ss} = 1 + \mathbb{E}_\theta[X] = 1 + \gamma^2 C_K(0) + \Delta_{\mathrm{ba}}$, and Szegő's theorem yields
$$\lim_{n\to\infty} \frac{1}{n}\left[H(M_1,\dots,M_n) - \sum_{s=1}^n H(M_s)\right] = \frac{1}{2}\mathbb{E}_\theta[\ln(1 + X(\theta))] - \frac{1}{2}\ln(\Sigma_\infty). \tag{3}$$

### Step 2: Exact 1D Stieltjes integral identity for $I_\gamma(M_\infty : R)$
Since $(R, \tilde m_s)$ is a zero-mean Gaussian state and all ancillas are uncorrelated with $R$, the cross-covariance vector $\mathbf{v}_s = \langle \mathbf{z}_R \tilde m_s \rangle = \gamma \langle \mathbf{z}_R Q_A(t_s) \rangle_{\mathrm{TFD}}$ has block norm $\|\mathbf{v}_{s,j}\|^2 = \gamma^2 \lambda_j^2 c_{\mathrm{TFD},j}^2$, independent of $t_s$. By Gaussian Schur complement, $\Gamma_{R|m_s} = \Gamma_R - \frac{1}{\Sigma_{ss}}\mathbf{v}_s \mathbf{v}_s^T$ ($\Gamma_R = \bigoplus_j \nu_j I_2$). Because $\mathbf{v}_{s,j}^T \sigma_y \mathbf{v}_{s,j} = 0$, the squared symplectic eigenvalues $(\nu_j')^2$ satisfy $\det(\lambda^2 I - B) = 0$ for the rank-one perturbed symmetric matrix
$$B = \operatorname{diag}(\nu_j^2) - \frac{1}{\Sigma_{ss}} \mathbf{u}\mathbf{u}^T, \qquad u_j^2 = \gamma^2 \lambda_j^2 \nu_j c_{\mathrm{TFD},j}^2 = \gamma^2 \lambda_j^2 \nu_j \left(\nu_j^2 - \frac{1}{4}\right),$$
with $\operatorname{spec}(B) \subset [\frac{1}{4}, \infty)$. Using the exact elementary identity for $\nu, \nu' \ge \frac{1}{2}$,
$$g(\nu) - g(\nu') = \int_0^{1/2} ds\, \ln\!\left(\frac{\nu^2 - s^2}{(\nu')^2 - s^2}\right), \tag{4}$$
summing over all modes $j$, applying the Weinstein–Aronszajn determinant identity for $s^2 \in [0, \frac{1}{4})$, and passing to the continuum and $s \to \infty$ yields the **exact 1D Stieltjes identity**:
$$I_\gamma(M_\infty : R) = -\int_0^{1/2} ds\, \ln\!\left(1 - \frac{\gamma^2}{\Sigma_\infty}\int_{-\infty}^\infty \frac{d\omega}{2\pi} \frac{G_K(\omega)}{1 + (1 - 4s^2)\sinh^2(\beta\omega/2)}\right). \tag{5}$$
In `reproduce_pc010133.py` Section 1C, Eq. (5) agrees with direct eigenvalue computation of $B$ across $\gamma \in [0.5, 50]$ and $\Delta_{\mathrm{ba}} \in [0, 12]$ to $7.9\times 10^{-15}\text{--}1.7\times 10^{-14}$.

### Step 3: Exact Identity and Proof of the $\frac{\pi}{3}$ Bound
Combining Eqs. (3) and (5) with $\frac{1}{2}\ln\Sigma_\infty = \int_0^{1/2} ds\,\ln\Sigma_\infty$ gives the **exact finite-$\delta t$ Gaussian Master Identity**:
$$s_{\mathrm{CNT}}^{\mathrm{Gauss}}(\delta t, \gamma, J) = \frac{1}{\delta t}\int_0^{1/2} ds \left[\mathbb{E}_\theta\ln(1 + X(\theta)) - \ln\!\left(1 + \Delta_{\mathrm{ba}} + \gamma^2\int_{-\infty}^\infty \frac{d\omega}{2\pi}\, w_s(\omega)\, G_K(\omega)\right)\right], \tag{6}$$
where $w_s(\omega) := \frac{(1 - 4s^2)\sinh^2(\beta\omega/2)}{1 + (1 - 4s^2)\sinh^2(\beta\omega/2)} \in [0, 1)$. (Any static conserved atom $2\pi C_{\mathrm{stat}}\delta(\omega)$ has $w_s(0) = 0$ and drops out identically.)

**Theorem 1 (Finite-$\delta t$ Bound for Gaussian Pointers).** *For every $\delta t > 0$, $\gamma > 0$, and spectral density $J(\omega) \ge 0$ (even without invoking FDT/causality):*
$$s_{\mathrm{CNT}}^{\mathrm{Gauss}}(\delta t, \gamma, J) \le \frac{1}{\pi}\int_0^{\pi/\delta t} d\omega\, g\!\left(\frac{1}{2}\coth\!\left(\frac{\beta\omega}{2}\right)\right) \le \frac{\pi}{3}\,\frac{k_B T}{\hbar} \approx 1.04719755\,\frac{k_B T}{\hbar}. \tag{7}$$

*Proof.* Fix $s \in (0, \frac{1}{2})$. Since $w_s(\omega)$ is strictly increasing in $|\omega|$ and $\le 1$, for every $\theta \in [-\pi, \pi]$ and $k \in \mathbb{Z}$, $w_s(\frac{\theta + 2\pi k}{\delta t}) \ge w_s(\frac{\theta}{\delta t})$, so folding into $[-\pi, \pi]$ gives
$$1 + \Delta_{\mathrm{ba}} + \gamma^2\int_{-\infty}^\infty \frac{d\omega}{2\pi}\, w_s(\omega) G_K(\omega) \ge \mathbb{E}_\theta\!\left[w_s\!\left(\frac{\theta}{\delta t}\right)\,(1 + X(\theta))\right].$$
Applying Jensen's inequality ($\ln \mathbb{E}_\theta[\cdot] \ge \mathbb{E}_\theta[\ln(\cdot)]$) cancels $\mathbb{E}_\theta[\ln(1 + X(\theta))]$ identically, leaving $\mathbb{E}_\theta[-\ln w_s(\theta/\delta t)]$. Since $-\ln w_s(\omega) = \ln\frac{\nu(\omega)^2 - s^2}{1/4 - s^2}$, integrating over $s \in [0, \frac{1}{2}]$ via Eq. (4) ($g(\frac{1}{2}) = 0$) gives $g(\nu(\omega)) = g(\frac{1}{2}\coth(\frac{\beta|\omega|}{2}))$. Dividing by $\delta t$ and setting $\omega = \theta/\delta t$:
$$s_{\mathrm{CNT}}^{\mathrm{Gauss}}(\delta t, \gamma, J) \le \frac{1}{\pi}\int_0^{\pi/\delta t} d\omega\, g\!\left(\frac{1}{2}\coth\!\left(\frac{\beta\omega}{2}\right)\right) \le \frac{1}{\pi\beta}\int_0^\infty dy \left[\frac{y}{e^y - 1} - \ln(1 - e^{-y})\right] = \frac{\pi}{3\beta}. \quad \blacksquare$$

Without FDT (Section 3A of `reproduce_pc010133.py`), numerically maximizing the right-hand side of Eq. (6) reaches $0.992243\, k_B T/\hbar$ at $\delta t = 0.5\beta$, within $4.8\%$ of the analytic bound $1.042270\, k_B T/\hbar \le \frac{\pi}{3} k_B T/\hbar$.

---

## 4. Theorem 2: Corrected $\delta t \to 0$ FDT Bound and Stroboscopic QND Backaction Evasion

### 4.1 Numerical $\delta t \to 0$ FDT-constrained real-Gaussian optimum
Setting $\gamma = \sqrt{\delta t}$ and taking $\delta t \to 0$ in Eq. (6) recovers arXiv:2507.20914v5 Eq. (16) (Eq. (14) in v1):
$$s_{\mathrm{CNT}}(\delta t \to 0) = \frac{1}{2}\int_{-\infty}^\infty \frac{d\omega}{2\pi}\left[\ln(1 + \tilde G) - \tilde G + \frac{\beta\omega}{\sinh(\beta\omega)} G_K\right], \qquad \tilde G = G_K + |G_R|^2.$$
- Without FDT ($|G_R|^2 = 0$), split adaptive quadrature yields $c_{\mathrm{Gauss}}^{\mathrm{no\text{-}FDT}}(\delta t \to 0) = 0.574178436158$.
- With the **exact KMS FDT** $\operatorname{Im} G_R(\omega) = \frac{1}{2}\tanh(\beta\omega/2) G_K(\omega)$ and $\operatorname{Re} G_R = \mathcal{H}[\operatorname{Im} G_R]$, periodic-FFT optimization on a finite box $[-Y_{\max}, Y_{\max}]$ has both an $O(\Delta y)$ grid discretization error and a systematic $+0.0789/Y_{\max}^2$ periodic-Hilbert finite-box bias. Optimizing across 6 converged staggered-FFT grids (all `ok=True`, `reproduce_pc010133.py` Section 2C):

| $Y_{\max}$ | $N$ | $\Delta y$ | Exact KMS FDT $\frac{1}{2}\tanh(y/2)$ |
|---:|---:|---:|---:|
| 25.0 | 2048 | 0.02441 | 0.27749844 |
| 25.0 | 4096 | 0.01221 | 0.27816150 |
| 25.0 | 8192 | 0.00610 | 0.27849529 |
| 40.0 | 6554 | 0.01221 | 0.27808513 |
| 40.0 | 13108 | 0.00610 | 0.27841890 |
| 60.0 | 9830 | 0.01221 | 0.27805790 |
| **Joint fit ($\Delta y \to 0, Y_{\max} \to \infty$)** | — | **0** | **$0.27870(2)$** (`0.278701`, max resid $1.07\times 10^{-6}$) |

This is a numerical optimum on grids, not a proved bound. By comparison (at $Y_{\max} = 40$, $\Delta y \to 0$), Cao's printed $\frac{1}{2}\tanh(\beta\omega)$ yields $0.20581$, while the diagnostic $\frac{1}{4}\tanh(\beta\omega/2)$ yields $0.37320 \approx 0.375$.

### 4.2 Finite $\delta t > 0$ exceeds the $\delta t \to 0$ real-Gaussian FDT bound
Even for a smooth **non-QND** 2-pole Drude–Lorentz bath $J(\omega) = \frac{125\,\omega}{(\omega^2 + 0.5^2)(\omega^2 + 10^2)}$ at $\delta t = 0.5\beta, \gamma = 1$, direct finite-$n$ symplectic determinants ($n=80$) give $\beta s_{\mathrm{CNT}} = \mathbf{0.296863} > 0.27870$.

### 4.3 Stroboscopic QND mirror-symmetric baths
For any fixed $\delta t > 0$, choose any $J(\omega) \ge 0$ supported on $(0, \frac{2\pi}{\delta t})$ obeying mirror symmetry about $\omega = \frac{\pi}{\delta t}$:
$$J\!\left(\frac{2\pi}{\delta t} - \omega\right) = J(\omega), \qquad \omega \in \left(0, \frac{\pi}{\delta t}\right). \tag{8}$$
Then $\chi_+(r\delta t) = \int_0^{2\pi/\delta t} \frac{d\omega}{\pi} J(\omega)\sin(\omega r\delta t) \equiv 0$ for **every integer $r \ge 1$**, so $[Q(r\delta t), Q(0)] \equiv 0$ and measurement backaction vanishes identically ($\Delta_{\mathrm{ba}} = 0, \tilde G_R^{(\delta t)} \equiv 0$) for *every* Kraus family $\{K_m(Q)\}$, while exact KMS FDT holds for every mode. A lattice realization is a set of decoupled spins, $H=\sum_j h_j Z_j/2$ with $Q=V^{-1/2}\sum_j a_j X_j$, where the distribution of $(h_j,a_j)$ is chosen to reproduce $J$. Substituting Eq. (8) into Eq. (6) yields, in terms of $X(\omega) = \frac{\gamma^2}{2\delta t}[\coth(\frac{\beta\omega}{2}) + \coth(\frac{\beta}{2}(\frac{2\pi}{\delta t} - \omega))] J(\omega)$ on $(0, \frac{\pi}{\delta t})$:
$$s_{\mathrm{CNT}}^{\mathrm{QND}}(\delta t) = \frac{1}{\delta t}\int_0^{1/2} ds \left[\mathbb{E}_\omega\ln(1 + X(\omega)) - \ln\!\left(1 + \mathbb{E}_\omega[\bar w_s^{\mathrm{QND}}(\omega; \delta t)\, X(\omega)]\right)\right], \tag{9}$$
where $\bar w_s^{\mathrm{QND}}(\omega; \delta t) := \frac{w_s(\omega)\coth(\beta\omega/2) + w_s(\frac{2\pi}{\delta t}-\omega)\coth(\frac{\beta}{2}(\frac{2\pi}{\delta t}-\omega))}{\coth(\beta\omega/2) + \coth(\frac{\beta}{2}(\frac{2\pi}{\delta t}-\omega))}$. Applying Jensen's inequality yields an analytic upper bound for this class
$$\beta s_{\mathrm{CNT}}^{\mathrm{QND}}(\delta t) \le \mathrm{UB}_{\mathrm{QND}}(\delta t) := \frac{\beta}{\pi}\int_0^{\pi/\delta t} d\omega \int_0^{1/2} ds\, \ln\!\left(\frac{1}{\bar w_s^{\mathrm{QND}}(\omega; \delta t)}\right). \tag{10}$$
Moreover, $X(\omega) \equiv \text{const}$ yields the **analytic flat i.i.d. QND bath** ($C_K(r\delta t) = 0, \chi_+(r\delta t) = 0$ identically for all $r \ge 1$). Using singularity-removing $s = \frac{1}{2} - u^2$ quadrature (`n_u = 96`, converged to $\ge 8$ digits, Section 3B–3D of `reproduce_pc010133.py`):

| $\delta t / \beta$ | Flat i.i.d. QND ($\gamma\to\infty$) | Optimized QND ($\gamma\to\infty$) | Analytic $\mathrm{UB}_{\mathrm{QND}}(\delta t)$ | Unconstrained Gen. OPT ($M=640$) |
|---:|---:|---:|---:|---:|
| 0.10 | 0.269314 | 0.452071 | 0.455604 | — |
| 0.25 | 0.281872 | 0.453100 | 0.455606 | — |
| 0.50 | 0.307554 | 0.455235 | 0.456508 | 0.449629 |
| 1.00 | 0.371382 | 0.467051 | 0.470010 | 0.464048 |
| 1.49 | 0.409595 | **0.475063** | **0.477209** | — |
| 1.50 | 0.410022 | **0.475063** | 0.477183 | 0.472295 |
| 2.00 | **0.418608** | 0.467766 | 0.468820 | 0.464778 |
| 3.00 | 0.398133 | 0.431515 | 0.431769 | 0.428724 |
| 5.00 | 0.336161 | 0.356613 | 0.356640 | — |

*(Direct finite-$n$ symplectic checks, Section 3C: non-QND Drude-2 at $\delta t = 0.5\beta, n=80$ gives $0.296863$; flat i.i.d. QND at $\delta t = 2.0\beta, \gamma=50, n=60$ gives $0.417747$ with $\max|C_K| = 6.3\times 10^{-16}, \max|\chi_+| = 3.8\times 10^{-16}$; optimized QND at $\delta t = 1.50\beta, E[X]=10^5, n=80$ gives $0.475670$ with $\max|\chi_+| = 1.8\times 10^{-11}$, converging from above to the $n\to\infty$ value $0.475063$.)* Notice that taking $\delta t \to 0$ with weak scaling $\gamma = \sqrt{\delta t}$ on a QND mirror-symmetric bath gives only $0.189591$; it is specifically the combination of QND backaction evasion and strong-coupling ($\gamma \to \infty$) nonlinear Krein shift that produces $0.475063$.

---

## 5. Theorem 3: Small-Step Rate Formula for Smooth Non-Gaussian $K_m(\sqrt{\delta t}\, Q)$ and Outcome-Correlated Phase Feedback

**Status.** The results of this section for non-Gaussian families are derived assuming convergence of the measurement record to the diffusive Gaussian limit; this convergence is not proved here. They also require $p_m(0)>0$, zero mean phase drift and a stable effective Hamiltonian. For Gaussian pointers with Gaussian phase feedback the covariance formulas are exact.

Let $\{K_m(q)\}$ be any smooth Kraus family satisfying $\sum_m |K_m(q)|^2 = 1$ and $p_m(0) = |K_m(0)|^2 > 0$, scaled diffusively as $K_m(\epsilon Q)$ with $\epsilon = \sqrt{\delta t} \to 0$. Write $K_m(q) = \sqrt{p_m(q)}\, e^{i\phi_m(q)}$ with Taylor expansions near $q = 0$:
$$p_m(q) = p_m + p_m' q + \frac{1}{2} p_m'' q^2 + O(q^3), \qquad \phi_m(q) = \phi_m + \alpha_m q + \frac{1}{2}\gamma_m q^2 + O(q^3).$$
Assume zero linear phase drift $\bar\alpha := \sum_m p_m \alpha_m = 0$ (otherwise a deterministic kick produces a static displacement $\mu = 2\bar\alpha G_R(0) = O(1)$ shifting $\epsilon Q$). Define the classical Fisher information $\mathcal{I}_F := \sum_m \frac{(p_m')^2}{p_m}$, the coherent shift coefficient $\kappa_2 := \frac{1}{2}\sum_m(p_m\gamma_m + p_m'\alpha_m)$, and the orthogonal decomposition of the linear phase kick along the score $z_m := p_m'/p_m$:
$$\alpha_m = \alpha_{\mathrm{fb}}\, z_m + \alpha_m^\perp, \qquad \alpha_{\mathrm{fb}} := \frac{\sum_m p_m'\alpha_m}{\mathcal{I}_F}, \qquad \sum_m p_m z_m \alpha_m^\perp = 0, \qquad \eta_\perp := \frac{4\sum_m p_m (\alpha_m^\perp)^2}{\mathcal{I}_F} \ge 0.$$

### Step 1: $O(\delta t)$ Lindblad generator and Dyson/RPA KMS-FDT invariance
Expanding the Heisenberg measurement channel $\mathcal{D}_\epsilon(O) = \sum_m K_m(\epsilon Q)^\dagger O K_m(\epsilon Q)$ to $O(\epsilon^2)$ with $\bar\alpha = 0$ gives
$$\mathcal{D}_\epsilon(O) = O - i\epsilon^2 \kappa_2 [Q^2, O] - \frac{\epsilon^2}{8}\mathcal{J}_Q [Q, [Q, O]] + O(\epsilon^3), \qquad \mathcal{J}_Q = 4\sum_m |K_m'(0)|^2 = (1 + 4\alpha_{\mathrm{fb}}^2 + \eta_\perp)\mathcal{I}_F. \tag{11}$$
Because free Heisenberg evolution is $O \mapsto O + i\delta t [H, O] + O(\delta t^2)$, the effective Hamiltonian is **$H_{\mathrm{eff}} = H - \kappa_2 Q^2$** (note the minus sign). In linear response ($\delta H = -f(t)Q \implies \delta Q = \chi_+ * f$, here $f = +2\kappa_2 Q$ and $\tilde\chi_+(\omega) = 2 G_R(\omega)$), the exact Dyson/Lippmann–Schwinger equation for $Q_{\mathrm{eff}}$ reads
$$\tilde Q_{\mathrm{eff}}(\omega) = \frac{\tilde Q_0(\omega)}{1 - 4\kappa_2 G_R(\omega)}.$$
- If $1 - 4\kappa_2 G_R(\omega)$ has a zero in the open upper half-plane ($\operatorname{Im}\omega > 0$), $H_{\mathrm{eff}}$ is dynamically unstable ($\langle Q_{\mathrm{eff}}(t)^2 \rangle \sim e^{2\Lambda_L t}$), yielding $s_{\mathrm{CNT}} = -\infty$.
- Assuming dynamical stability and absence of real-axis localized bound states (all zeros of $1 - 4\kappa_2 G_R(\omega)$ lie strictly in the lower half-plane $\operatorname{Im}\omega < 0$), the late-time correlators converge to $G_R^{\mathrm{eff}}(\omega) = G_R(\omega)/(1 - 4\kappa_2 G_R(\omega))$ and $G_K^{\mathrm{eff}}(\omega) = G_K(\omega)/|1 - 4\kappa_2 G_R(\omega)|^2$, which **preserve exact KMS FDT identically**:
  $$\operatorname{Im} G_R^{\mathrm{eff}}(\omega) = \frac{\operatorname{Im} G_R(\omega)}{|1 - 4\kappa_2 G_R(\omega)|^2} = \frac{1}{2}\tanh\!\left(\frac{\beta\omega}{2}\right) G_K^{\mathrm{eff}}(\omega).$$

### Step 2: Conditional phase-feedback covariance and continuous-time rate formula
Conditioned on observing past outcomes $(m_1, \dots, m_{j-1})$, the phase factor $e^{i\phi_{m_k}(\epsilon Q)}$ applies a **known** coherent kick $+\epsilon\alpha_{m_k}\chi_+(t_j - t_k)$ to $Q(t_j)$ for $j > k$. To see this exactly without approximations, consider the Gaussian phase-feedback Kraus family $K_m(\epsilon Q) = (2\pi)^{-1/4} e^{-(m - \epsilon Q)^2/4} e^{i\alpha_{\mathrm{fb}} m \epsilon Q}$ (realized by applying $U_k^{(1)} = e^{-i(\epsilon/\sqrt{2}) p_k Q}$ followed by $U_k^{(2)} = e^{i\alpha_{\mathrm{fb}}(\sqrt{2} x_k)\epsilon Q}$ on ancilla $k$). Exact Heisenberg evolution gives
$$m_j^{\mathrm{out}} = m_j^{\mathrm{base}} + \alpha_{\mathrm{fb}}\epsilon^2 \sum_{k < j} m_k^{\mathrm{out}}\,\chi_+(t_j - t_k) \quad \Longleftrightarrow \quad A\,\mathbf{m}^{\mathrm{out}} = \mathbf{m}^{\mathrm{base}}, \qquad A = I - \alpha_{\mathrm{fb}}\delta t\, L,$$
where $L_{jk} = \mathbf{1}_{j > k}\chi_+(t_j - t_k)$ is strictly lower-triangular ($\det A \equiv 1$). Hence
$$\Sigma_{\mathbf{m}} = A^{-1}\Sigma_{\mathrm{base}}(A^{-1})^T, \qquad \det\Sigma_{\mathbf{m}} \equiv \det\Sigma_{\mathrm{base}}, \tag{12}$$
verified to $2.22 \times 10^{-16}$ against direct $2(M+n)\times 2(M+n)$ symplectic evolution in Section 1A of `reproduce_pc010133.py`.

For general smooth $K_m(\sqrt{\delta t}\, Q)$ with $\bar\alpha = 0$ and stable $H_{\mathrm{eff}} = H - \kappa_2 Q^2$, assuming the diffusive Gaussian limit:
1. The outcome-independent quadratic part $\bar\gamma = \sum_m p_m\gamma_m$ shifts $H \to H_1 = H - \frac{1}{2}\bar\gamma Q^2$ (preserving FDT), with response $G_{R,1}, G_{K,1}$.
2. The correlated phase kick $\alpha_{\mathrm{fb}} z_m$ generates the feedback matrix $A(\omega) = 1 - 2\alpha_{\mathrm{fb}}\mathcal{I}_F G_{R,1}(\omega) = \frac{1 - 4\kappa_2 G_R(\omega)}{1 - 2\bar\gamma G_R(\omega)}$ (so $G_{R,1}/A = G_R^{\mathrm{eff}}$ and $G_{K,1}/|A|^2 = G_K^{\mathrm{eff}}$). Using $|1/A(\omega)|^2 = |1 + 2\alpha_{\mathrm{fb}}\mathcal{I}_F G_R^{\mathrm{eff}}|^2$, the conditional spectral density entering $H(M_1,\dots,M_n)$ is $1 + \bar G_K + (1 + 4\alpha_{\mathrm{fb}}^2)|\bar G_R|^2 + 4\alpha_{\mathrm{fb}}\operatorname{Re}\bar G_R$, where $\bar G_{K,R} := \mathcal{I}_F G_{K,R}^{\mathrm{eff}}$ obeys exact KMS FDT.
3. Orthogonal phase kicks $\alpha_m^\perp$ are known from past outcomes $(m_1,\dots,m_{j-1})$ and uncorrelated with $z_{m_k}$, so they shift the conditional mean without increasing conditional variance (absent from $\ln(\cdots)$), while adding variance $+4\sigma_\perp^2\sum_{k<s}\chi_+^{\mathrm{eff}}(t_s - t_k)^2 = \eta_\perp\int\frac{d\omega}{2\pi}|\bar G_R|^2$ to the **unconditional** marginal variance $\Sigma_\infty$.
4. Because $\int\frac{d\omega}{2\pi}\operatorname{Re}\bar G_R(\omega) = \frac{1}{2}\mathcal{I}_F\chi_+^{\mathrm{eff}}(0) = 0$ (causality), the $4\alpha_{\mathrm{fb}}\operatorname{Re}\bar G_R$ term drops out of $\Sigma_\infty$, yielding, under the same assumption, the continuous-time entropy rate:
$$s_{\mathrm{CNT}}\!\left[K_m(\sqrt{\delta t}\, Q)\right] = \frac{1}{2}\int_{-\infty}^\infty \frac{d\omega}{2\pi}\left[\ln\!\Big(1 + \bar G_K + (1 + 4\alpha_{\mathrm{fb}}^2)|\bar G_R|^2 + 4\alpha_{\mathrm{fb}}\operatorname{Re}\bar G_R\Big) - \bar G_K - (1 + 4\alpha_{\mathrm{fb}}^2 + \eta_\perp)|\bar G_R|^2 + \frac{\beta\omega}{\sinh(\beta\omega)}\bar G_K\right]. \tag{13}$$

### Step 3: Consequences of Eq. (13)
- **Case (3a): Zero outcome-correlated phase feedback ($\alpha_{\mathrm{fb}} = 0$, arbitrary $\eta_\perp \ge 0$).**
  Eq. (13) reduces to $s_{\mathrm{CNT}} = s_{\mathrm{CNT}}^{\mathrm{Gauss}}(\bar G_K, \bar G_R) - \frac{\eta_\perp}{2}\int\frac{d\omega}{2\pi}|\bar G_R|^2 \le s_{\mathrm{CNT}}^{\mathrm{Gauss}}(\bar G_K, \bar G_R) \le c_{\mathrm{Gauss}}^{\mathrm{FDT}}(\delta t \to 0)\, T$, whose numerical value is $0.2787\, T$ (Section 4.1; not a proved constant). This covers all real Kraus operators (including $K_\pm(g\sqrt{\delta t}\, Q)$, where $\phi_\pm \equiv 0$, $\mathcal{I}_F = 4g^2$, with the same optimum), all outcome-independent phases $\phi_m(q) = \phi(q)$, and all orthogonal phase kicks ($\eta_\perp > 0$ strictly lowers $s_{\mathrm{CNT}}$).
- **Case (3b): Nonzero outcome-correlated phase feedback ($\alpha_{\mathrm{fb}} \neq 0$).**
  Because $\int\frac{d\omega}{2\pi}\ln|1 - 2\alpha_{\mathrm{fb}} G_{R,1}|^2 = 0$ by causality, negative feedback ($\alpha_{\mathrm{fb}} < 0$) leaves the joint entropy invariant while suppressing the marginal variance $\Sigma_\infty$ (continuous-time feedback cooling). On the smooth, bounded, causal 2-pole Drude bath $J(\omega) = \sum_{r=1}^2 \frac{A_r \omega}{(\omega^2+a_r^2)(\omega^2+b_r^2)}$ ($A_1=0.8565, a_1=0.02, b_1=1.1156$; $A_2=1597.34, a_2=0.46, b_2=30.0$) with $\alpha_{\mathrm{fb}} = -0.43121$ (all 4 zeros of $1 - 2\alpha_{\mathrm{fb}} G_R$ strictly in the LHP: $\max\operatorname{Im}\omega = -0.09816$; Jensen check $2.37\times 10^{-13}$), Section 2D of `reproduce_pc010133.py` obtains
  $$\beta s_{\mathrm{CNT}}(\alpha_{\mathrm{fb}} = -0.43121) = \mathbf{0.321148} > 0.27870 \qquad (\text{vs. } -0.097020 \text{ at } \alpha_{\mathrm{fb}} = 0),$$
  Finite-$n$ symplectic determinants at $\delta t = 0.05, n = 400$ give $0.334810$.
- **Upper bounds for all stable $(\alpha_{\mathrm{fb}}, \eta_\perp)$ (item 1 is a bound on formula (13), and so shares its assumption for non-Gaussian families):**
  1. *Continuous-time ($\delta t \to 0$):* Let $Y(\omega) := \bar G_K + (1 + 4\alpha_{\mathrm{fb}}^2)|\bar G_R|^2 + 4\alpha_{\mathrm{fb}}\operatorname{Re}\bar G_R$, so $1 + Y = |1 + 2\alpha_{\mathrm{fb}}\bar G_R|^2 + \bar G_K + |\bar G_R|^2 \ge \bar G_K$ pointwise, and $\int\frac{d\omega}{2\pi} Y = \int\frac{d\omega}{2\pi}[\bar G_K + (1+4\alpha_{\mathrm{fb}}^2)|\bar G_R|^2]$ by causality. Letting $w(\omega) = \frac{\beta\omega}{\sinh(\beta\omega)} \in (0, 1)$, we have $w\bar G_K \le w(1+Y)$, hence
     $$\ln(1+Y) - Y + w\bar G_K \le \ln(1+Y) - (1-w)(1+Y) + 1 \le \ln\!\left(\frac{1}{1-w}\right) = \ln\!\left(\frac{\sinh(\beta\omega)}{\sinh(\beta\omega) - \beta\omega}\right),$$
     since $\max_{x > 0}[\ln x - (1-w)x + 1] = -\ln(1-w)$ at $x = (1-w)^{-1}$. Integrating over $\omega$ gives
     $$\beta s_{\mathrm{CNT}}(\alpha_{\mathrm{fb}}, \eta_\perp) \le \frac{1}{2\pi}\int_0^\infty \ln\!\left(\frac{\sinh y}{\sinh y - y}\right) dy = \mathbf{0.966878}. \tag{14}$$
  2. *Arbitrary finite $\delta t > 0$ (stable Gaussian phase feedback):* Since $\det A = 1$ implies $\mathbb{E}_\theta[\ln\Sigma_{\mathbf{m}}(\theta)] = \mathbb{E}_\theta[\ln\Sigma_{\mathrm{base}}(\theta)]$, while $h(\theta) := |1 + 2\alpha_{\mathrm{fb}}\tilde G_R^{\mathrm{eff}}(\theta)|^2 + |\tilde G_R^{\mathrm{eff}}(\theta)|^2 \ge 0$ satisfies $\mathbb{E}_\theta[h] = 1 + (1+4\alpha_{\mathrm{fb}}^2)\mathbb{E}_\theta[|\tilde G_R^{\mathrm{eff}}|^2] = 1 + \Delta_{\mathrm{ba}}^{\mathrm{fb}}$ (because $\mathbb{E}_\theta[\tilde G_R^{\mathrm{eff}}] = 0$), we have $1 + \Delta_{\mathrm{ba}}^{\mathrm{fb}} + \gamma^2\int\frac{d\omega}{2\pi} w_s G_K^{\mathrm{eff}} \ge \mathbb{E}_\theta[w_s(\theta/\delta t)(h + \tilde G_K^{\mathrm{eff}})] = \mathbb{E}_\theta[w_s(\theta/\delta t)\Sigma_{\mathbf{m}}]$. Repeating the Jensen proof of Theorem 1 proves $\beta s_{\mathrm{CNT}} \le \frac{\beta}{\pi}\int_0^{\pi/\delta t} g(\frac{1}{2}\coth\frac{\beta\omega}{2})\,d\omega \le \frac{\pi}{3} \approx 1.047198$.

---

## 6. Theorem 4 and Examples for Non-Gaussian $K_m(Q)$ at Finite $\delta t$

The central question, one finite constant for every allowed measurement at fixed $\delta t$, is **not answered** here. No upper bound is given for non-Gaussian $K_m$ at fixed $\delta t$ outside the i.i.d. commuting case, and the tables below are examples only.

### 6.1 Exact quantum-information bounds for arbitrary continuous $K_m(Q)$
At any step $s$, because every POVM element $E_m(Q) = K_m(Q)^\dagger K_m(Q)$ commutes with $Q$, measuring $\{E_m(Q)\}$ on $A$ is equivalent to projective measurement of $Q$ followed by $P(m|q) = |K_m(q)|^2$, so $R \to Q_s \to M_s$ is an exact quantum-classical Markov chain giving by Data Processing:
$$I(M_s : R) \le \min\!\left(I(Q_s : R),\; H(M_s) - H(M_s | Q_s)\right). \tag{15}$$
Three exact consequences follow:
1. **Exact Optimality of Projective Gaussian Pointers on All i.i.d. QND Baths:** Whenever $[Q(r\delta t), Q(0)] = 0$ and $C_K(r\delta t) = 0$ for all $r \ge 1$, the outcomes $M_1,\dots,M_n$ are exactly i.i.d. for *every* $K_m(Q)$, so $s_{\mathrm{CNT}}[K_m] = \frac{1}{\delta t} I(M_1 : R) \le \frac{1}{\delta t} I(Q_A : R) = \lim_{\gamma\to\infty} s_{\mathrm{CNT}}^{\mathrm{Gauss}}$.
2. **Exact Discrete-Spectrum Theorem:**
   - For any finite discrete set of **commuting/QND** bosonic modes ($[Q(r\delta t), Q(0)] = 0$) and *any* continuous $K_m(Q)$, $(Q_1,\dots,Q_n)$ is determined by finitely many initial coordinates, so $\lim_{n\to\infty} \frac{1}{n} H(M_1,\dots,M_n) = H(M_1 | Q_1)$ and $s_{\mathrm{CNT}}[K_m] = \frac{1}{\delta t}[-I(M_1 : Q_1) + I(M_1 : R)] \le 0$ by Eq. (15).
   - For **any** finite discrete set of bosonic modes (including non-QND) monitored by **Gaussian pointers**, either $\chi_+(r\delta t) \not\to 0$ (giving $\Delta_{\mathrm{ba}} = \infty \implies I(M_s:R) \to 0$ and $s_{\mathrm{CNT}} \le 0$) or $\chi_+(r\delta t) \equiv 0$ (commuting/QND case above, where the singular spectral density gives $\mathbb{E}_\theta[\ln(1+X)] = 0$ and $s_{\mathrm{CNT}} \le 0$).
3. **Wolf–Giedke–Cirac Gaussian-Extremality Lower Bound:** At step 1 (and every step $s$ on any QND bath), $\rho_{R|m} = \int dq\, p(q|m)\, \rho_{R|q}$ has exact covariance $\Gamma_R - \frac{C_0 - \operatorname{Var}(Q|M=m)}{C_0^2}\mathbf{w}\mathbf{w}^T$. Since Gaussian states maximize von Neumann entropy at fixed covariance,
   $$I(M_1 : R) \ge I_{\mathrm{GLB}}(M_1 : R) := \sum_m p_m\, f_G\!\left(\frac{\operatorname{Var}(Q | M_1 = m)}{C_0}\right), \tag{16}$$
   where $f_G(v) = -\int_0^{1/2} ds \ln(1 - (1 - v)\int \frac{d\omega}{2\pi} \frac{G_K(\omega)/C_0}{1 + (1-4s^2)\sinh^2(\beta\omega/2)})$ is the exact Gaussian Holevo function.

### 6.2 Exact 2-mode Fock-space QND benchmarks
For a 2-mode QND pair $(\omega_1 = 0.50, \omega_2 = \frac{2\pi}{1.5} - 0.50 = 3.6888)$ at $\beta = 1$ ($N_{f,1} = 35, N_{f,2} = 14$; $I_{\mathrm{proj}} = 0.830029$, `reproduce_pc010133.py` Section 4A):

| Measurement scheme | Exact $I(M_1 : R)$ | Gaussian-Extremality LB $I_{\mathrm{GLB}}$ | Ratio $I / I_{\mathrm{proj}}$ |
|---|---:|---:|---:|
| $K_\pm$ ($g = 0.5$) | 0.192560 | 0.190713 | 0.2320 |
| $K_\pm$ ($g = 1.0$, near peak) | 0.258168 | 0.239126 | 0.3110 |
| $K_\pm$ ($g = 2.0$) | 0.189211 | 0.145781 | 0.2280 |
| Smooth Sign ($\Lambda = 5$) | 0.356365 | 0.341098 | 0.4293 |
| Oscillating $\sin(2Q)$ | 0.121661 | 0.030172 | 0.1466 |
| Smooth 4-bin | 0.574941 | 0.568635 | 0.6927 |

$K_\pm(Q) = (1 \pm g Q)/\sqrt{2(1+g^2 Q^2)}$ peaks near $g \approx C_0^{-1/2}$ at $31.1\%$ of $I_{\mathrm{proj}}$ and decays to $0$ as $g \to \infty$ because $E_\pm(q) = \frac{1}{2} \pm \frac{gq}{1+g^2 q^2} \to \frac{1}{2}$ for all $q \neq 0$.

### 6.3 Exact Markovian AR(1) QND baths ($\rho \in \{0, 0.5, 0.75, 0.85, 0.95\}$, $\delta t = 1.5\beta$)
Choosing the mirror-symmetric QND folded Poisson kernel $f(\omega_1) = \frac{1 - \rho^2}{1 - 2\rho\cos(\omega_1\delta t) + \rho^2}$ gives $C_K(r\delta t) = \rho^r$ and $\chi_+(r\delta t) \equiv 0$ identically for all $r \ge 1$. Using 60-node Gauss–Hermite HMM forward filtering combined with the rigorous Holevo sandwich $[I_{\mathrm{GLB}}, I_{\mathrm{UB}}]$ (`reproduce_pc010133.py` Section 4B):

| $\rho$ | Gaussian OPT | $K_\pm(g=1.0)$ $[LB, UB]$ | Sign($\Lambda=5$) $[LB, UB]$ | $\sin(2Q)$ $[LB, UB]$ | 4-bin $[LB, UB]$ |
|---:|---:|---:|---:|---:|---:|
| 0.00 | **0.4098** | $[0.1312, 0.2604]$ | $[0.1855, 0.3831]$ | $[0.0171, 0.2018]$ | $[0.2928, 0.4100]$ |
| 0.50 | **0.4544** | $[0.1366, 0.2389]$ | $[0.1930, 0.3485]$ | $[0.0184, 0.2001]$ | $[0.3147, 0.4889^*]$ |
| 0.75 | **0.4271** | $[0.1169, 0.1994]$ | $[0.1643, 0.2875]$ | $[0.0108, 0.1906]$ | $[0.2788, 0.5274^*]$ |
| 0.85 | **0.3942** | $[0.0964, 0.1682]$ | $[0.1357, 0.2411]$ | $[-0.0044, 0.1744]$ | $[0.2419, 0.4415^*]$ |
| 0.95 | **0.3168** | $[0.0531, 0.1108]$ | $[0.0765, 0.1573]$ | $[-0.0480, 0.1295]$ | $[0.1628, 0.2815]$ |

*($^*$For 4-bin at $\rho = 0.50\text{--}0.85$, the coarse upper bound uses $I_{\mathrm{UB}} = I_{\mathrm{proj}}$, overestimating true 4-bin Holevo info by $\sim 30\%$ as in Section 6.2; so these entries do not decide the comparison with Gaussian OPT.)* Across every $\rho \in [0, 0.95]$, the upper bounds for $K_\pm$, Sign, and $\sin(2Q)$ lie strictly below Gaussian OPT.

### 6.4 Exact $2^n$ binary enumeration on the 1D mixed-field Ising chain (full quantum backaction)
We simulate $H = \sum_{j=1}^L (X_j + 1.245 Z_j + 0.945 Z_j Z_{j+1})$ (periodic boundaries, arXiv:2507.20914v5 Fig. 2) with $Q = L^{-1/2}\sum_j(Z_j - \langle Z_j\rangle)$ at $\beta = 1.0$ for $L = 6$ ($n=8$, $2^8 = 256$ exact branches) and $L = 8$ ($n=6$, $2^6 = 64$ exact branches) in Section 4C of `reproduce_pc010133.py`:
- **Theorem 3 sign & negative phase-feedback check ($\delta t = 0.10$):**
  - At $g = 0.25\sqrt{\delta t}$ ($L=6$): exact 1st-order prediction $I_1/\delta t = 0.01840$ vs exact $0.01818$; positive phase feedback $\phi = +2$ softens $H_{\mathrm{eff}} = H - \kappa_2 Q^2$ (raising $I_8/\delta t$ from $0.01793$ to $0.01812$) while excess backaction drops $\Delta S_{\mathrm{CNT}}(8)/\delta t$ from $+0.01669$ to $+0.00823$ (and $+0.01631 \to +0.00959$ at $L=8$).
  - At $g = 0.50\sqrt{\delta t}$ ($L=6$): negative phase feedback $\phi = -0.2$ gives a larger last increment than $\phi = 0$ (`inc_8 = +0.04820` vs `+0.04687`), in line with case (3b) on a small chain.
- **Finite-$g$, finite-$\delta t$ non-perturbative $K_\pm$:** At $(g=0.5, \delta t=0.5)$, step-1 $I_1/\delta t = 0.09485$ ($L=8$), decaying to increment $+0.01647$ at $s=6$; at $(g=1.0, \delta t=1.0)$, strong backaction drives the increment negative ($-0.03399$ at $s=6$).

---

## 7. Weakest Steps, Open Questions, and Reproduction

- **Proved:** Theorem 1 (finite-$\delta t$ identity and $\frac{\pi}{3}$ bound for Gaussian pointers, extended to stable Gaussian phase feedback), the FDT relation (1), the backaction-free construction with its class upper bound (10), and the i.i.d. and discrete-spectrum statements of Section 6.1.
- **Limits:**
  1. The continuous-time results for general smooth non-Gaussian $K_m(\sqrt{\delta t}\, Q)$ in Section 5 assume convergence of the multi-time record to the diffusive Gaussian limit. This is not proved. They also exclude jump-process scalings with $p_m(0) = 0$.
  2. The values $0.2787$ and $0.4751$ are numerical optima. Our optimization over unconstrained finite-$\delta t$ Gaussian spectra (`M = 640`, Section 3D) is numerical (not a global proof that no non-QND Gaussian spectrum can beat $0.475063$); analytically, we proved $\frac{\pi}{3} \approx 1.04720$ for all Gaussian pointers (and Gaussian phase feedback) and $0.477209$ for all first-zone mirror-symmetric QND baths.
  3. For arbitrary continuous non-Gaussian $K_m(Q)$ at fixed finite $\delta t > 0$ on non-QND or correlated baths, no upper bound is known here. For the full class only $c\ge0.475$ is established; the interval $[0.475,\pi/3]$ applies to Gaussian pointers only.
- **Reproduction command:**
  ```bash
  OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 \
      python3 reproduce_pc010133.py
  ```
  Runs in about 70 seconds on 2 CPU threads and writes the checks and tables to `data_summary.json`.
