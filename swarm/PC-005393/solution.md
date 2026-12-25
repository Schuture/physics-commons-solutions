# Retarded, Momentum, and Conserved-Trap-Stress Corrections to Fringe Visibility in Gravitational Harmonium for Spin-2, Spin-1, and Spin-0 Mediators

**Problem:** PC-005393  
**Verdict:** `result` (complete analytical + symbolically and numerically verified calculation for the exact gravitational harmonium setup at $\mathcal{O}((\omega A/c)^2)$, explicitly resolving the trap-stress dependence and the comparison between massless spin-2, spin-1, and spin-0 mediators; with full scope, caveats, and audit of prior works).

---

## 1. Summary of Main Results

In the gravitational harmonium setup of Yant and Blencowe (arXiv:2302.05463, *Phys. Rev. D* **107**, 106018; arXiv:2503.20855, *Phys. Rev. D* **114**, 026006), two identical massive objects of rest mass $M = N m$ share one 3D harmonic trap of frequency $\omega$ and are prepared as superpositions of two $N$-particle relativistic coherent states of oscillation amplitude $A = \sqrt{\frac{2\hbar}{m\omega}}\,\alpha$ along orthogonal axes ($\hat{\mathbf{x}}$ and $\hat{\mathbf{y}}$):

- **Convention A (arXiv:2503.20855):** $\alpha_{1a} = \alpha$, $\alpha_{1b} = \alpha e^{i\pi/4}$, $\alpha_{2a} = \alpha e^{i\pi/2}$, $\alpha_{2b} = \alpha e^{i 3\pi/4}$; branch 1 crosses at $s_n = \tilde{\omega} T_n = \frac{\pi}{8} + n\pi$ ($n = 0, 1, 2, \dots$).
- **Convention B (arXiv:2302.05463):** $\alpha_{1a} = \alpha$, $\alpha_{1b} = \alpha e^{-i\pi/4}$, $\alpha_{2a} = \alpha e^{i\pi/2}$, $\alpha_{2b} = \alpha e^{i\pi/4}$; first forward crossings at $s_n = \frac{7\pi}{8} + n\pi$.

Define the small expansion parameter
$$\epsilon \equiv \left(\frac{\omega A}{c}\right)^2 = 2\omega'\alpha^2 \ll 1, \qquad \omega' \equiv \frac{\hbar\omega}{mc^2}, \qquad \Phi_0 \equiv \frac{G M^2}{\hbar \omega A},$$
in the weakly relativistic semiclassical regime $1 \ll \alpha \ll \omega'^{-1/2}$ (with $1/\alpha^2 \ll \epsilon$, radiation decoherence subleading as specified in Section 6, and $\Phi_0 |I_0| n \ll 1$).

### 1.1 Exact Leading Visibility Formula (and Audit of Prior Papers)

To leading order in $G$ and $\alpha^{-1}$, the fringe visibility of mass 1 at crossing time $T_n = s_n / \tilde{\omega}$ is
$$1 - \mathcal{V}^{(s)}(T_n) = \frac{1}{8\hbar^2}\left[\Delta\Phi^{(s)}(T_n)\right]^2 = \underbrace{\frac{\Phi_0^2}{8}\left[I_0(s_n)\right]^2}_{1 - \mathcal{V}_0(s_n)}\left[1 + C_s(s_n)\,\epsilon + \mathcal{O}(\epsilon^2, \alpha^{-2})\right],$$
where $\Delta\Phi \equiv \Phi_{aa} + \Phi_{bb} - \Phi_{ab} - \Phi_{ba}$ and $\Phi_{jk}(T) = \int_0^T dt\,L_{\mathrm{int}}[\mathbf{x}_{1j}^{(0)}(t), \mathbf{x}_{2k}^{(0)}(t)]$ is the first-order interaction action along the **unperturbed** trajectories (with the exact relativistic trap frequency $\tilde{\omega} = \omega / \sqrt{1+\epsilon} = \omega(1 - \frac{1}{2}\epsilon + \mathcal{O}(\epsilon^2))$).

We prove both analytically and by exact 2D Heller-Gaussian ODE evolution (Section 5.4) that the endpoint term $[\mathbf{p}^{(0)}\cdot\delta\mathbf{x}]_0^T$ retained inside $\delta\gamma_{\mathrm{Heller}}$ in arXiv:2302.05463 and arXiv:2503.20855 cancels identically against the $\mathcal{O}(G)$ phase from evaluating $\psi_{1j}(R)$ at $R = x_{1a}^{(0)}(T)$ and the particle-2 overlap $\langle \alpha_{2k}^{(1b)} | \alpha_{2k}^{(1a)} \rangle$. In arXiv:2503.20855, Eq. (`\label{eqn:ds1NR}`, Sec. V) contains a duplicated term in `f`; after removing the duplicate line it evaluates to $\frac{1}{2} I_0$ per half-period $\pi$ (understating $1-\mathcal{V}_0$ by $4\times$; integrated literally with the duplicate line it yields $-1.1073\,I_0$), while arXiv:2302.05463's $\delta S_{aa} = (\frac{1}{2}\alpha K' - K)t$ yields $\frac{3}{2} I_0$ (overstating $1-\mathcal{V}_0$ by $9/4$).

### 1.2 Exact Closed-Form Secular Integrals (Per Half-Period $\pi$, Identical in Conv. A and B)

Writing dimensionless coordinates $\bar{x}_1 = \cos(s - \phi_1)$, $\bar{x}_2 = \cos(s - \phi_2)$, $\bar{v}_j = -\sin(s - \phi_j)$, $\bar{r} = \sqrt{\bar{x}_1^2 + \bar{x}_2^2}$, and $\hat{\mathbf{n}} = (\bar{x}_1, -\bar{x}_2)/\bar{r}$, the four matter/retardation integrals over one half-period $[0, \pi]$ (for the alternating sum $aa + bb - ab - ba$) evaluate **in exact closed form** in terms of complete elliptic integrals $K(m), E(m)$ with
$$a = \sqrt{1 + \frac{1}{\sqrt{2}}} \approx 1.3065629649, \qquad m = k^2 = 2(\sqrt{2} - 1) \approx 0.8284271247,$$
$$K(m) \approx 2.3271851424, \qquad E(m) \approx 1.1588975248:$$

| Integral | Integrand (per branch) | Exact closed form (per $\pi$) | Value | Ratio to $I_0$ |
|---|---|---|---|---|
| $I_0$ | $1/\bar{r}$ | $2\pi - \frac{4}{a}K(m)$ | $-0.841416277273654$ | $+1$ |
| $I_K$ | $(\bar{v}_1^2 + \bar{v}_2^2)/(2\bar{r})$ | $\pi - \frac{4}{a}K(m) + 2aE(m)$ | $-0.954663758875712$ | $+1.134591503232$ |
| $I_U$ | $(\bar{x}_1^2 + \bar{x}_2^2)/(2\bar{r})$ | $\pi - 2aE(m)$ | $+0.113247481602058$ | $-0.134591503232$ |
| $I_{\mathrm{ret}}$ | $(\bar{\mathbf{v}}_1\!\cdot\!\bar{\mathbf{v}}_2 - (\bar{\mathbf{v}}_1\!\cdot\!\hat{\mathbf{n}})(\bar{\mathbf{v}}_2\!\cdot\!\hat{\mathbf{n}}))/(2\bar{r}) = +\frac{\bar{x}_1\bar{v}_1\bar{x}_2\bar{v}_2}{2\bar{r}^3}$ | $\frac{\pi}{8} + \frac{1}{2}I_0 - \frac{5}{4}I_U = -\frac{\pi}{8} - \frac{2}{a}K(m) + \frac{5}{2}aE(m)$ | $-0.169568408940675$ | $+0.201527369414$ |
| $I_{T2}$ | $-\lvert\bar{x}_1\rvert\operatorname{arsinh}\frac{\lvert\bar{x}_1\rvert}{\lvert\bar{x}_2\rvert} - \lvert\bar{x}_2\rvert\operatorname{arsinh}\frac{\lvert\bar{x}_2\rvert}{\lvert\bar{x}_1\rvert}$ | Numerical (split `quad`, $\pm 10^{-13}$; GL(512) agrees to $-2.7\times 10^{-11}$) | $-2.180159682091$ | $+2.591059551588$ |

Note $I_K + I_U = I_0$ identically (energy conservation $\bar{v}_j^2 + \bar{x}_j^2 = 1$). Every elliptic identity matches direct adaptive quadrature to $< 9 \times 10^{-16}$. The universal **retardation** term $I_{\mathrm{ret}}$ has the **exact same** coefficient $+\frac{1}{2c^2}(\mathbf{v}_1\!\cdot\!\mathbf{v}_2 - (\mathbf{v}_1\!\cdot\!\hat{\mathbf{n}})(\mathbf{v}_2\!\cdot\!\hat{\mathbf{n}}))/r$ for all three massless mediators ($s = 0, 1, 2$) when normalized to the same static force magnitude. Note also that $\mathbf{v}_1\!\cdot\!\mathbf{v}_2 = 0$ identically because the two masses oscillate along orthogonal axes, whereas $(\mathbf{v}_1\!\cdot\!\hat{\mathbf{n}})(\mathbf{v}_2\!\cdot\!\hat{\mathbf{n}}) = -\bar{x}_1\bar{v}_1\bar{x}_2\bar{v}_2/\bar{r}^2 \neq 0$! (Hence the massless scalar mediator *does* acquire a nonzero momentum/retardation term in the 2D orthogonal harmonium, unlike the 1D collinear case noted in arXiv:2609.22501.)

### 1.3 Master Result: Coefficient $C_s$ in $1 - \mathcal{V}^{(s)} = (1 - \mathcal{V}_0)[1 + C_s(\omega A/c)^2]$

With the exact same matter field $H_0 = \sqrt{m^2 c^4 + p^2 c^2 + m^2 c^2 \omega^2 \mathbf{x}^2}$ (so the frequency-shift Jacobian $dt = ds/\tilde{\omega}$ contributes $+\frac{1}{2}\epsilon$ to $\Delta\Phi_1/\Delta\Phi_0$, i.e. $+1$ to $C_s = 2\Delta\Phi_1/\Delta\Phi_0$), writing $\Delta\Phi_1/\Delta\Phi_0 = \frac{1}{2} + I_1/I_0$:

| Mediator & Trap-Stress Model | Conserved? ($\partial_\mu T^{\mu\nu}_{\mathrm{tot}}=0$) | $I_1$ formula | $I_1/I_0$ | $C_s$ (secular, $n\gg 1$) |
|---|---|---|---|---|
| **Static $T^{00}$-only** (arXiv:2503.20855 fixed) | No | $I_0$ | $+1.0000000$ | **$+3.0000000$** |
| **Spin-2 (GR): matter-only / EIH** (no $T_{\mathrm{trap}}$) | No | $I_0 + 2I_K + I_{\mathrm{ret}}$ | $+3.4707104$ | **$+7.9414208$** |
| **Spin-2 (GR): T4-scalar exact QFT trap** ($\chi_a = A_0 x_a$) | **Yes (exact QFT)** | $I_0 + 2I_K + I_{\mathrm{ret}}$ | $+3.4707104$ | **$+7.9414208$** |
| **Spin-2 (GR): T1 local virial proxy** | Global virial only | $I_0 + 2I_K - 2I_U + I_{\mathrm{ret}}$ | $+3.7398934$ | **$+8.4797868$** |
| **Spin-2 (GR): T2a elastic string/rod** ($U$ on particle) | **Yes (+ anchor)** | $I_0 + 2I_K + I_{T2} + I_{\mathrm{ret}}$ | $+6.0617699$ | **$+13.1235399$** |
| **Spin-2 (GR): T2b Hooke string** ($U$ on string) | **Yes (+ anchor)** | $3I_K + \frac{1}{2}I_{T2} + I_{\mathrm{ret}}$ | $+4.9008317$ | **$+10.8016633$** |
| **Spin-2 (GR): T3 3D elastic solid** ($\nu = 0 / \frac{1}{4} / \frac{1}{2}$) | **Yes** | $I_0 + 2I_K - \frac{1+\nu}{1-\nu}I_U + I_{\mathrm{ret}}$ | $+3.6053 / +3.6950 / +3.8745$ | **$+8.2106 / +8.3901 / +8.7490$** |
| **Spin-1 (vector): same $H_0$, Darwin** (attr. or rep.) | **Yes ($\partial_\mu J^\mu=0$)** | $I_{\mathrm{ret}}$ | $+0.2015274$ | **$+1.4030547$** |
| **Spin-1 (vector): ES trap, fixed turning pt $x(0)=A$** | **Yes** | $I_{\mathrm{ret}} + \delta I_0^{\mathrm{anh}}$ (Jac. $+\frac{3}{16}$) | $+0.5263255$ | $+1.4276509$ |
| **Spin-1 (vector): ES trap, fixed fund. harmonic** | **Yes** | $I_{\mathrm{ret}} + \delta I_0^{\mathrm{anh}}$ (Jac. $+\frac{3}{16}$) | $+0.4794505$ | $+1.3339009$ |
| **Spin-1 (vector): NR fixed-freq. trap** ($\tilde{\omega}=\omega$; drops $-\frac{p^4}{8m^3 c^2}$) | **Yes** | $I_{\mathrm{ret}}$ (Jac. $0$) | $+0.2015274$ | $+0.4030547$ |
| **Spin-0a (total trace $T^\mu{}_\mu$): T4-scalar exact QFT** | **Yes (exact QFT)** | $-I_0 + I_{\mathrm{ret}}$ | $-0.7984726$ | **$-0.5969453$** |
| **Spin-0a (total trace): T1 local virial proxy** | Global virial only | $I_0 - 2I_K + 2I_U + I_{\mathrm{ret}}$ | $-1.3368386$ | **$-1.6736773$** |
| **Spin-0a (total trace): T2a elastic string/rod** | **Yes (+ anchor)** | $I_0 - 2I_K - I_{T2} + I_{\mathrm{ret}}$ | $-3.6587152$ | **$-6.3174304$** |
| **Spin-0a (total trace): T2b Hooke string** | **Yes (+ anchor)** | $-I_K - \frac{3}{2}I_{T2} + I_{\mathrm{ret}}$ | $-4.8196535$ | **$-8.6393069$** |
| **Spin-0a (total trace): T3 3D elastic** ($\nu = 0 / \frac{1}{4} / \frac{1}{2}$) | **Yes** | $I_0 - 2I_K + \frac{1+\nu}{1-\nu}I_U + I_{\mathrm{ret}}$ | $-1.2022 / -1.2920 / -1.4714$ | **$-1.4045 / -1.5839 / -1.9429$** |
| **Spin-0b (matter trace $T^\mu{}_{\mu,\phi}$ only)** | No $T_{\mathrm{trap}}$ | $I_0 - 2I_K + I_{\mathrm{ret}}$ | $-1.0676556$ | **$-1.1353113$** |
| **Spin-0c (pure $m^2\phi^2$ coupling)** | External trap | $-I_0 + I_{\mathrm{ret}}$ | $-0.7984726$ | **$-0.5969453$** |

**Two decisive qualitative findings:**
1. **Huge, sign-reversing spin separation at $\mathcal{O}((\omega A/c)^2)$:** For every conserved-source realization tested, the relativistic correction **strongly accelerates** fringe visibility decay for the massless **spin-2 graviton** ($C_2 \in [+7.94, +13.12]$), **weakly accelerates** it for the massless **spin-1 vector** ($C_1 = +1.403$, identical for attractive opposite-charge and repulsive same-charge couplings because $1-\mathcal{V}\propto(\Delta\Phi)^2$), and **slows down** visibility decay (**negative** $C_0 \in [-8.64, -0.60]$!) for the massless **spin-0 scalar**. The spin splittings $\Delta C$ are independent of the trap frequency-shift Jacobian:
   - $C_2 - C_0 = +8.5384$ (T4-scalar), $+10.1535$ (T1), $+19.4410$ (both T2a and T2b), $+9.0767$ (0b/EIH).
   - $C_2 - C_1 = +6.5384$ (T4-scalar/EIH), $+7.0767$ (T1), $+11.7205$ (T2a), $+9.3986$ (T2b).
   - $C_1 - C_0 = +2.0000$ **exact** (T4-scalar), $+3.0767$ (T1).
2. **Non-universality of the trap stress distribution:** Conservation $\partial_\mu T^{\mu\nu}_{\mathrm{tot}} = 0$ is necessary for linearized-gravity gauge invariance (verified numerically to $10^{-19}$ in Section 5.2), **but does not uniquely fix** $T^{ij}_{\mathrm{trap}}(\mathbf{x})$: adding any divergence-free stress tensor shifts $\int d^3x\,T^i{}_{i,\mathrm{trap},1}(\mathbf{x})/|\mathbf{x}-\mathbf{x}_2|$. Physically distinct, strictly conserved traps (T2a/T2b 1D spring/rod, T3 3D Navier-Cauchy solid with Poisson ratio $\nu$, T4-scalar exact massless field trap) yield distinctly different $C_2$ and $C_0$ values! (Notably, for a symmetric two-sided rod anchored at $\pm L$ with $L \gg A$, $L$ cancels identically and gives the exact same $I_{T2}$ as the origin-anchored spring T2a.)
   (For the illustrative electrostatic-trap spin-1 case $H_{\mathrm{ES}} = \sqrt{m^2 c^4 + p^2 c^2} + \frac{1}{2}m\omega^2\mathbf{x}^2$, Lindstedt-Poincaré expansion of $\ddot{x} + \omega^2 x = \frac{3}{2}(\omega^2/c^2) x\dot{x}^2$ gives $\tilde{\omega} = \omega(1 - \frac{3}{16}\epsilon + \mathcal{O}(\epsilon^2))$, Jacobian $+\frac{3}{16}$, plus a third harmonic $x_3 = +\frac{3}{64}\epsilon A\cos(3\tilde{\omega} t)$ that preserves the crossing phases $s_n = \frac{\pi}{8} + n\pi$ and shifts $I_0$ by $\delta I_0^{\mathrm{anh}}/(I_0\epsilon) = +0.3247981$ for fixed turning-point amplitude $x(0)=A$ [$C_1^{\mathrm{ES}} = +1.4276509$, slightly *above* $C_1^{\mathrm{same}\,H_0} = +1.4030547$] or $+0.2779231$ for fixed fundamental harmonic [$C_1^{\mathrm{ES}} = +1.3339009$]. The `NR fixed-freq.` row drops $-\frac{p^4}{8m^3c^2}$ as well and is included purely to isolate $I_{\mathrm{ret}}$.)
3. **Role of the helicity-$\pm 2$ (TT) sector vs constraint sector:** In the gauge-invariant TT/ADM decomposition of linearized GR (Section 3.2), the propagating helicity-$\pm 2$ exchange $\frac{1}{|\mathbf{q}|^2 - \omega_q^2/c^2} T^{ij}_{\pm 2,1} T^{ij}_{\pm 2,2}$ enters only at $\mathcal{O}(\epsilon^2) = \mathcal{O}((\omega A/c)^4)$ (2PN), where its isolated static-propagator ($1/\mathbf{q}^2$ kernel; TT retardation enters at $\mathcal{O}(\epsilon^3)$) piece evaluates to $I_{\mathrm{TT}}/I_0 = -0.89780$ (matter-only), $-1.86802$ (T1), and $-3.45335$ (T2a). At $\mathcal{O}(\epsilon) = \mathcal{O}((\omega A/c)^2)$, the spin-2 signature arises entirely from the instantaneous scalar/longitudinal and gravitomagnetic-vector constraint terms whose coefficients are fixed by Lorentz invariance and linearized diffeomorphism invariance of the massless spin-2 theory.

---

## 2. Exact Matter Field, Action, and Normalization

With metric signature $\eta_{\mu\nu} = \mathrm{diag}(-,+,+,+)$, the massive real scalar field in the harmonic trap of arXiv:2503.20855 (complex scalar carrying conserved $U(1)$ current for spin-1) is governed by
$$S_M[\phi] = \int d^4x \left[-\frac{1}{2}\eta^{\mu\nu}\partial_\mu\phi\,\partial_\nu\phi - \frac{1}{2}\frac{m^2 c^2}{\hbar^2}\left(1 + \frac{\omega^2\mathbf{x}^2}{c^2}\right)\phi^2\right].$$
Writing $m_{\mathrm{eff}}(\mathbf{x}) = m\sqrt{1 + \omega^2\mathbf{x}^2/c^2}$, the exact single-particle classical Hamiltonian is
$$H_0 = \sqrt{m^2 c^4 + p^2 c^2 + m^2 c^2 \omega^2 \mathbf{x}^2}.$$
Because $p^2 + m^2\omega^2\mathbf{x}^2 = m^2\omega^2 A^2$ is strictly constant along the harmonic motion, every branch of amplitude $A$ has the **exact** energy $E = mc^2\sqrt{1+\epsilon}$ and **exact** oscillation frequency $\tilde{\omega} = \omega / \sqrt{1+\epsilon} = \omega(1 - \frac{1}{2}\epsilon + \mathcal{O}(\epsilon^2))$, with exact trajectory $x_a(t) = A\cos(\tilde{\omega} t - \phi_a)$, $v_a(t) = -\tilde{\omega} A\sin(\tilde{\omega} t - \phi_a)$, and $a_a(t) = -\tilde{\omega}^2 x_a(t)$. (Notice the displacement $x_d = \lambda\sqrt{2/\omega'}\alpha = A$ is exact under the translation operator $e^{i\mathbf{P}\cdot\mathbf{x}_d}$ of arXiv:2503.20855.)

For a narrow $N$-particle coherent wave packet ($M = Nm$, $x_0 = \sqrt{\hbar/(m\omega)} = A/(\sqrt{2}\alpha) \ll A$), the matter stress-energy tensor components integrated over the packet are:
$$\int d^3x\,T^{00}_\phi = M c^2\sqrt{1+\epsilon} = M c^2\left(1 + \frac{v^2 + \omega^2 x^2}{2c^2} + \mathcal{O}(\epsilon^2)\right),$$
$$\int d^3x\,T^{0i}_\phi = M c\sqrt{1+\epsilon}\,v^i, \qquad \int d^3x\,T^{ij}_\phi = M\sqrt{1+\epsilon}\,v^i v^j,$$
$$\int d^3x\,(-T^\mu{}_{\mu,\phi}) = \frac{M_{\mathrm{eff}}^2(\mathbf{x}) c^2}{\sqrt{1+\epsilon}} = M c^2\left(1 + \frac{\omega^2 x^2 - v^2}{2c^2} + \mathcal{O}(\epsilon^2)\right).$$
For the complex scalar field coupled to $A_\mu$ via $D_\mu = \partial_\mu - i\frac{q}{\hbar c}A_\mu$, the $U(1)$ current satisfies $\partial_\mu J^\mu = 0$ identically even in the external trap potential $m_{\mathrm{eff}}^2(\mathbf{x})$, with $\int d^3x\,J^0 = q$ (exact, no $\mathcal{O}(\epsilon)$ correction!) and $\int d^3x\,J^i = q v^i/c$.

All three massless mediators are normalized to the exact same static Newtonian potential magnitude $\lvert V_N(r)\rvert = G M^2 / r$ (attractive $-GM^2/r$ for spin-2, spin-0, and opposite-charge spin-1; repulsive $+GM^2/r$ for same-charge spin-1):
- **Spin-2 (linearized GR, de Donder gauge):** $S_{\mathrm{int}}^{(2)} = \frac{8\pi G}{c^4}\int d^4x\,d^4y\,G_{\mathrm{sym}}(x-y)\left[T_{(1)}^{\mu\nu}(x)T_{(2)\mu\nu}(y) - \frac{1}{2}T_{(1)}(x)T_{(2)}(y)\right]$.
- **Spin-1 (massless vector, Lorenz gauge, $q_1 q_2 = \mp 4\pi G M^2$):** $S_{\mathrm{int}}^{(1)} = -\int d^4x\,d^4y\,G_{\mathrm{sym}}(x-y)\,J_{(1)}^\mu(x)J_{(2)\mu}(y)$.
- **Spin-0 (massless scalar, $\mathcal{L}_{\mathrm{int}} = \frac{\sqrt{4\pi G}}{c^2}\varphi\,\mathcal{S}$):** $S_{\mathrm{int}}^{(0)} = \frac{4\pi G}{c^4}\int d^4x\,d^4y\,G_{\mathrm{sym}}(x-y)\,\mathcal{S}_{(1)}(x)\mathcal{S}_{(2)}(y)$, with $\mathcal{S} = T^\mu{}_{\mu,\mathrm{tot}}$ (0a), $T^\mu{}_{\mu,\phi}$ (0b), or $-m^2\phi^2$ (0c).

Here $G_{\mathrm{sym}}(t, \mathbf{R}) = \frac{1}{8\pi R}[\delta(t - R/c) + \delta(t + R/c)]$.

---

## 3. Schwinger-Keldysh Retardation Expansion and TT Decomposition

### 3.1 In-In Coherent Phase and $\mathcal{O}(c^{-2})$ Retardation Term

In the Schwinger-Keldysh (Feynman-Vernon) influence functional with the mediator field initially in its vacuum state, the coherent cross-phase between branches $(1j, 2k)$ is driven by the retarded propagator:
$$\Phi_{jk}^{(s)}(T) = \frac{c_s}{\hbar}\int_0^T dt_1 \int_0^{t_1} dt_2 \left[\mathcal{J}_{1j}(t_1) G_{\mathrm{ret}}(t_1 - t_2) \mathcal{J}_{2k}(t_2) + (1\leftrightarrow 2)\right] = \frac{c_s}{\hbar}\int_0^T dt_1 \int_0^T dt_2\,\mathcal{J}_{1j}(t_1) G_{\mathrm{sym}}(t_1 - t_2) \mathcal{J}_{2k}(t_2).$$
Expanding $G_{\mathrm{sym}}$ to $\mathcal{O}(c^{-2})$,
$$\int dt_2\,G_{\mathrm{sym}}(t_1 - t_2, R)\,f(t_2) = \frac{f(t_1)}{4\pi R} + \frac{R}{8\pi c^2}\ddot{f}(t_1) + \mathcal{O}(c^{-4}).$$
Integrating by parts once in time for conserved densities ($\dot{\rho}_a = -\mathbf{v}_a\cdot\nabla\rho_a$) yields
$$-\frac{1}{8\pi c^2}\int_0^T dt\,R\,(\mathbf{v}_1\!\cdot\!\nabla_1)(\mathbf{v}_2\!\cdot\!\nabla_2) = +\frac{1}{8\pi c^2}\int_0^T dt\,\frac{\mathbf{v}_1\!\cdot\!\mathbf{v}_2 - (\mathbf{v}_1\!\cdot\!\hat{\mathbf{n}})(\mathbf{v}_2\!\cdot\!\hat{\mathbf{n}})}{r},$$
plus a bounded, non-secular endpoint term $B_{\mathrm{ret}}(T) = \left[\frac{G M^2}{4 c^2}(\mathbf{v}_1\!\cdot\!\hat{\mathbf{n}} - \mathbf{v}_2\!\cdot\!\hat{\mathbf{n}})\right]_0^T = \left[\frac{G M^2}{4 c^2}\frac{x_1 v_1 + x_2 v_2}{r}\right]_0^T$. (This matches the exact Liénard-Wiechert double integral in Section 5.1 including the boundary term!) Note the static prefactor multiplies the retardation integral by $4\pi G$ in **all three** theories (spin-2 has $\frac{8\pi G}{c^4}\cdot\frac{1}{2} = \frac{4\pi G}{c^4}$, spin-0 has $\frac{4\pi G}{c^4}$, spin-1 has $\frac{4\pi G}{c^4}$), giving the universal $\mathcal{O}(c^{-2})$ effective interaction Lagrangians (before adding trap stress):
$$\begin{aligned}
L_{\mathrm{int}}^{(s=0,\mathrm{pp})} &= \frac{GM^2}{r}\left[1 - \frac{v_1^2 + v_2^2}{2c^2} + \frac{\mathbf{v}_1\!\cdot\!\mathbf{v}_2 - (\mathbf{v}_1\!\cdot\!\hat{\mathbf{n}})(\mathbf{v}_2\!\cdot\!\hat{\mathbf{n}})}{2c^2}\right], \\
L_{\mathrm{int}}^{(s=1,\mathrm{attr/rep})} &= \pm\frac{GM^2}{r}\left[1 - \frac{\mathbf{v}_1\!\cdot\!\mathbf{v}_2 + (\mathbf{v}_1\!\cdot\!\hat{\mathbf{n}})(\mathbf{v}_2\!\cdot\!\hat{\mathbf{n}})}{2c^2}\right], \\
L_{\mathrm{int}}^{(s=2,\mathrm{pp})} &= \frac{GM^2}{r}\left[1 + \frac{3(v_1^2 + v_2^2)}{2c^2} - \frac{7\mathbf{v}_1\!\cdot\!\mathbf{v}_2 + (\mathbf{v}_1\!\cdot\!\hat{\mathbf{n}})(\mathbf{v}_2\!\cdot\!\hat{\mathbf{n}})}{2c^2}\right].
\end{aligned}$$
All three pass the exact Lorentz-boost test $L_{\mathrm{int}}(\mathbf{v},\mathbf{v}) = \frac{GM^2}{r}(1 - \frac{v^2 + v_\parallel^2}{2c^2}) = \frac{GM^2}{r_0}\sqrt{1-v^2/c^2}$. Moreover, $L_{\mathrm{int}}^{(s=1)}$ is the exact Darwin Lagrangian, $L_{\mathrm{int}}^{(s=2,\mathrm{pp})}$ is the exact $\mathcal{O}(G)$ Einstein-Infeld-Hoffmann (EIH) Lagrangian, and $L_{\mathrm{int}}^{(s=0,\mathrm{pp})}$ matches $-3\,\hat{H}_{\mathrm{grav}}^{(0)}\rvert_{m_0\to 0}$ from Sec. II (`\label{Hamiltonian0}`) of arXiv:2609.22501 term for term! (In the 2D orthogonal harmonium, $m_{\mathrm{eff}}(\mathbf{x}_1)m_{\mathrm{eff}}(\mathbf{x}_2)$ adds $+\frac{\omega^2(x_1^2+x_2^2)}{2c^2}$ to $L_{\mathrm{int}}^{(s=2)}$ and $L_{\mathrm{int}}^{(s=0a,0b)}$.)

### 3.2 Exact TT / Helicity-$\pm 2$ Decomposition

For any two conserved sources $q_\mu T_{(a)}^{\mu\nu}(q) = 0$ with $q^\mu = (\omega_q/c, \mathbf{q})$, $q^2 = \mathbf{q}^2 - \omega_q^2/c^2$, and $w = \omega_q/(c\lvert\mathbf{q}\rvert)$, substituting $q_0 T^{0\nu} = q_i T^{i\nu}$ yields the exact identity
$$\frac{T_{(1)}^{\mu\nu} T_{(2)\mu\nu} - \frac{1}{2}T_{(1)}T_{(2)}}{q^2} = \frac{T^{00}_1 T^{00}_2}{2\mathbf{q}^2} + \frac{T^{00}_1 T^k{}_{k,2} + T^k{}_{k,1} T^{00}_2}{2\mathbf{q}^2} - \frac{3 w^2 T^{00}_1 T^{00}_2}{2\mathbf{q}^2} - \frac{2 T^{0i}_{T,1} T^{0i}_{T,2}}{\mathbf{q}^2} + \frac{\Lambda_{ij,kl}(\hat{\mathbf{q}}) T^{ij}_1 T^{kl}_2}{\mathbf{q}^2 - \omega_q^2/c^2},$$
where $P_{ij} = \delta_{ij} - \hat{q}_i\hat{q}_j$ and $\Lambda_{ij,kl} = P_{ik}P_{jl} - \frac{1}{2}P_{ij}P_{kl}$ projects onto helicity $\pm 2$. The transverse-trace $T_{\perp 1} T_{\perp 2}$ cancels identically. Because $T^{ij} = \mathcal{O}(M\omega^2 A^2) = \mathcal{O}(\epsilon\,Mc^2)$, the propagating helicity-$\pm 2$ exchange starts strictly at $\mathcal{O}(\epsilon^2)$ (2PN). At $\mathcal{O}(\epsilon^2)$ its isolated static-propagator kernel in the $z=0$ plane for $T_1^{xx} T_2^{yy}$ is (verified via SymPy and 3D Radon-plane integration to $5.6 \times 10^{-17}$):
$$4\pi r\,\mathrm{FT}\!\left[\frac{\Lambda_{xx,yy}(\hat{\mathbf{q}})}{\mathbf{q}^2}\right]_{z=0} = \frac{3 r_x^2 r_y^2}{16(r_x^2+r_y^2)^2} - \frac{1}{4},$$
giving secular ratios $I_{\mathrm{TT}}/I_0 = -0.897800$ (matter-only), $-1.868024$ (T1), and $-3.453349$ (T2a) multiplying $\epsilon^2$ (note: these are the isolated TT-sector contributions, not the full 2PN visibility).

---

## 4. Conserved Trap-Stress Models ($\partial_\mu T^{\mu\nu}_{\mathrm{tot}} = 0$)

For the matter field $\phi$ in the trap $m_{\mathrm{eff}}^2(\mathbf{x}) = m^2(1 + \omega^2\mathbf{x}^2/c^2)$, $\partial_\mu T^{\mu 0}_\phi = 0$ and $\partial_\mu T^{\mu i}_\phi = -m^2\omega^2 x^i\phi^2$. A conserved total source requires $\partial_j T^{ji}_{\mathrm{trap},a} = +m\omega^2 x_a^i \delta^3(\mathbf{x}-\mathbf{x}_a)$ (plus reaction force at the anchor or field boundary). The spin-2 and spin-0a interaction actions receive
$$L_{\mathrm{trap}}^{(s=2)} = +\frac{G M}{c^2}\int d^3x\,\frac{\delta T^{00}_{\mathrm{trap},1}(\mathbf{x}) + \delta T^i{}_{i,\mathrm{trap},1}(\mathbf{x})}{\lvert\mathbf{x}-\mathbf{x}_2\rvert} + (1\leftrightarrow 2),$$
$$L_{\mathrm{trap}}^{(s=0a)} = +\frac{G M}{c^2}\int d^3x\,\frac{\delta T^{00}_{\mathrm{trap},1}(\mathbf{x}) - \delta T^i{}_{i,\mathrm{trap},1}(\mathbf{x})}{\lvert\mathbf{x}-\mathbf{x}_2\rvert} + (1\leftrightarrow 2).$$
(By contrast, a neutral trap carries zero $U(1)$ charge so $J^\mu_{\mathrm{trap}} = 0$ identically for spin-1.)

We evaluate five concrete models (in the heavy-anchor limit $M_T \gg M$, anchor recoil cross-terms vanish identically in both static and gravitomagnetic/retardation sectors for the orthogonal harmonium because $\mathbf{x}_1\!\perp\!\mathbf{x}_2$, $\mathbf{p}_1\!\perp\!\mathbf{p}_2$, $\mathbf{p}_1\!\perp\!\mathbf{x}_2$, and $\mathbf{p}_2\!\perp\!\mathbf{x}_1$; finite-$M_T$ corrections scale as $\mathcal{O}(M/M_T)$!):

1. **T1 (Local virial proxy):** $T^{ij}_{\mathrm{trap},a} = -m\omega^2 x_a^i x_a^j \delta^3(\mathbf{x}-\mathbf{x}_a)$. Restores the global virial theorem $\langle \int T^i{}_{i,\mathrm{tot}}\rangle = 0$ and passive gravitational mass $\langle M_{\mathrm{grav}}\rangle = M + E_{\mathrm{nr}}/c^2$ for both spin-2 and spin-0a, yielding $\Delta T^i{}_{i,\mathrm{trap}} \to -2I_U$. Not locally conserved.
2. **T2a & T2b (1D elastic tension string / symmetric rod):**
   - **T2a** ($U$ kept on particle): $T^{ij}_{\mathrm{str},a}(\mathbf{x}) = -m\omega^2 x_a^i x_a^j \int_0^1 du\,\delta^3(\mathbf{x}-u\mathbf{x}_a)$ satisfies $\partial_j T^{ji}_{\mathrm{str},a} = +m\omega^2 x_a^i[\delta^3(\mathbf{x}-\mathbf{x}_a)-\delta^3(\mathbf{x})]$ exactly. Convolving with $1/\lvert\mathbf{x}-\mathbf{x}_2\rvert$ gives $-m\omega^2\lvert x_1\rvert\operatorname{arsinh}(\lvert x_1\rvert/\lvert x_2\rvert)$ ($I_{T2} = -2.1801596821$). A symmetric two-sided rod anchored at $\pm L$ ($T^{xx} = -\frac{1}{2}m\omega^2 x_1$ on $[-L, x_1]$, $+\frac{1}{2}m\omega^2 x_1$ on $[x_1, L]$) cancels $L$ identically and yields the exact same $I_{T2}$!
   - **T2b** (Hooke spring with $U = \frac{1}{2}m\omega^2 x_1^2$ distributed along $[0,\mathbf{x}_1]$): $\delta T^{00}_{\mathrm{sp}} = +\frac{1}{2}m\omega^2 x_1^2\int_0^1 du\,\delta^3(\mathbf{x}-u\mathbf{x}_1)$ and $\delta T^{xx}_{\mathrm{sp}} = -m\omega^2 x_1^2\int_0^1 du\,\delta^3(\mathbf{x}-u\mathbf{x}_1)$, so $\delta T^{00}_{\mathrm{sp}} + \delta T^i{}_{i,\mathrm{sp}} \to +\frac{1}{2}I_{T2}$ and $\delta T^{00}_{\mathrm{sp}} - \delta T^i{}_{i,\mathrm{sp}} \to -\frac{3}{2}I_{T2}$. Shifting $U$ cancels in $C_2 - C_{0a} = +19.4409703$. (Note: for subluminal sound speed, a 1D spring of linear mass density $\rho_0$ requires $\rho_0 c^2 \gg m\omega^2 A$, i.e. $\rho_0 A \gg m\epsilon$, compatible with negligible spring mass $\rho_0 A \ll m$ for $\epsilon \ll 1$; for a 3D density $\rho_{\mathrm{3D}}$, $\rho_{\mathrm{3D}} c^2 \gg \lvert T\rvert/\mathrm{Area}$.)
3. **T3 (3D isotropic Navier-Cauchy elastic solid, Poisson ratio $\nu$):** From $\partial_j\sigma_{ji} = f_i$ with $\sigma_{ij} = \lambda\delta_{ij}\partial_k u_k + \mu(\partial_i u_j + \partial_j u_i)$, taking the divergence yields $\sigma^i{}_i = \frac{1+\nu}{1-\nu}\nabla^{-2}(\nabla\!\cdot\!\mathbf{f})$. In momentum space, using $\mathrm{FT}[iq_i/q^4] = -r_i/(8\pi r)$ and $\mathbf{x}_1\!\perp\!\mathbf{x}_2$, we obtain $\int d^3x\,\sigma^i{}_i(\mathbf{x})/\lvert\mathbf{x}-\mathbf{x}_2\rvert = -\frac{1+\nu}{2(1-\nu)}m\omega^2 x_1^2/r$, giving $-\frac{1+\nu}{1-\nu}I_U$ (which equals T1 at $\nu = 1/3$, and $-\frac{1}{2}$ to $-\frac{3}{2}$ times T1 across $\nu \in [0, 1/2]$).
4. **T4-scalar (Exact Lorentz-invariant QFT harmonic trap):**
   $$\mathcal{L} = -\frac{1}{2}(\partial\phi)^2 - \frac{1}{2}m^2\phi^2 - \frac{1}{2}\sum_{a=1}^3 (\partial\chi_a)^2 - \frac{1}{2}g\sum_{a=1}^3 \chi_a^2\phi^2,$$
   with classical background $\chi_{a,0}(\mathbf{x}) = A_0 x_a$ (or standing wave $A_0\sin(k_0 x_a)\cos(k_0 ct)$ requiring $k_0 r \ll 1$ and $k_0 \gg \omega/c$, where the time-averaged $\partial_t$ cross-term is suppressed by $\mathcal{O}(k_0^2 A^2)$ and the spatial difference scales as $\mathcal{O}(k_0^3)$), taking the stiff-trap limit $A_0\to\infty$, $g\to 0$ with $g A_0^2 / m = m\omega^2/c^2$ fixed. Direct $\chi$-mediated force vanishes as $\mathcal{O}(g)\to 0$, while the linearized cross-stress $\delta T^{\mu\nu}_\chi$ stays $\mathcal{O}(1)$ and enforces $\partial_\mu(T^{\mu\nu}_\phi + \delta T^{\mu\nu}_\chi) = 0$ as an exact operator identity! Explicitly (verified in SymPy with Gauss flux $+A_0 C = +m\omega^2 x_1$ and $\partial_j \delta T_{ji}=0$ for $R>0$):
   $$\delta T^{00}_\chi = +\frac{m\omega^2 x_1}{4\pi}\frac{x-x_1}{\lvert\mathbf{x}-\mathbf{x}_1\rvert^3}, \qquad \delta T^i{}_{i,\chi} = -\frac{m\omega^2 x_1}{4\pi}\frac{x-x_1}{\lvert\mathbf{x}-\mathbf{x}_1\rvert^3}.$$
   - For **spin-2**, $\delta T^{00}_\chi + \delta T^i{}_{i,\chi} = 0$ **identically**, recovering $C_2 = +7.9414208$ (exact match to EIH!).
   - For **spin-0a**, $\delta T^{00}_\chi - \delta T^i{}_{i,\chi} = +2\delta T^{00}_\chi$ integrates to $-m\omega^2 x_1^2/r = -2I_U^{(1)}$ (independently confirmed by the exact on-shell trace identity $T^\mu{}_{\mu,\mathrm{tot}} = -m^2\phi^2 - \frac{1}{2}\Box(\phi^2 + \sum_a \chi_a^2)$, since $\chi_{1,0}(\mathbf{x}_2) = 0$ for $\mathbf{x}_1\!\perp\!\mathbf{x}_2$!), reducing spin-0a identically to spin-0c with $C_{0a} = -0.5969453$ and exact splitting $C_1 - C_{0a} = +2$!
5. **Remark on electromagnetic/optical traps:** For $\mathcal{L} = -\frac{1}{4}(1 - a_p\phi^2)F_{\mu\nu}F^{\mu\nu} - \frac{1}{2}(\partial\phi)^2 - \frac{1}{2}m^2\phi^2$, the EM stress tensor is traceless ($T^\mu{}_{\mu,\mathrm{EM}} = 0$ identically), so $\delta T^{00}_{\mathrm{EM}} + \delta T^i{}_{i,\mathrm{EM}} = 2\delta T^{00}_{\mathrm{EM}}$ while the cavity walls/electrodes carry nonzero mechanical stress trace balancing the field pressure. For an electrostatic quadrupole field $\mathbf{E}_0 = E_0(x,-y,0)$, the integral depends on the electrode geometry at finite radius $R_{\mathrm{box}}$, reinforcing the non-universality of trap-stress contributions.

---

## 5. Verification Checks and Convergence Tables

All checks are generated by `submission/PC-005393/harmonium_retarded.py` (`results.json`).

### 5.1 Exact Liénard-Wiechert Double Integral vs $\mathcal{O}(\epsilon)$ Expansion

Evaluating $\Phi_{\mathrm{sym}}(\beta) = \frac{1}{2}\int_0^T dt_1\int_0^T dt_2\,\frac{\delta(t_1-t_2-R/c)+\delta(t_1-t_2+R/c)}{R}$ numerically (solving the light-cone condition $s_1 - s_2 = \beta R(s_1, s_2)$ with `brentq` to $10^{-15}$) and comparing $[\Phi_{\mathrm{sym}}(\beta) - \Phi_{\mathrm{sym}}(0)]/\beta^2$ against $I_{\mathrm{ret}}^{\mathrm{per}} = -0.169568408940675$ (one period $[\pi/8, 9\pi/8]$) and $I_{\mathrm{ret}}(s_0) + B_{\mathrm{ret}}(s_0) = -0.0840382054 + 0.0747146227 = -0.0093235827$ (from $t=0$ to $s_0 = \pi/8$):

| $\beta = \omega A/c$ | Period coeff | Error vs $I_{\mathrm{ret}}$ | $[0, \pi/8]$ coeff | Error vs $I_{\mathrm{ret}}(s_0)+B_{\mathrm{ret}}(s_0)$ |
|---:|---:|---:|---:|---:|
| $0.040$ | $-0.1699614125$ | $-3.93 \times 10^{-4}$ | $-0.0093455492$ | $-2.20 \times 10^{-5}$ |
| $0.020$ | $-0.1696668408$ | $-9.84 \times 10^{-5}$ | $-0.0093314645$ | $-7.88 \times 10^{-6}$ |
| $0.010$ | $-0.1695930282$ | $-2.46 \times 10^{-5}$ | $-0.0093258526$ | $-2.27 \times 10^{-6}$ |
| $0.005$ | $-0.1695745644$ | $-6.16 \times 10^{-6}$ | $-0.0093241876$ | $-6.05 \times 10^{-7}$ |
| $0.002$ | $-0.1695693942$ | $-9.85 \times 10^{-7}$ | $-0.0093236700$ | $-8.73 \times 10^{-8}$ |

Errors shrink cleanly by $4\times$ whenever $\beta$ halves, confirming exact $\mathcal{O}(\beta^2)$ residuals and verifying both the sign and magnitude of $I_{\mathrm{ret}}$ and $B_{\mathrm{ret}}$.

### 5.2 Exact Relativistic Conservation and Gauge Invariance (Momentum Space, $n=2$)

Using the exact relativistic orbit of $H_0 = \sqrt{1+p^2+x^2}$ ($\tilde{\omega} = 1/\sqrt{1+\beta^2}$, $E = \sqrt{1+\beta^2}$) at $\mathbf{q} = (1.7, -0.9, 0.4)$ and arbitrary gauge shift $\xi = (1.3, -0.7, 2.1, -0.5)$:

| $\beta$ | Trap | $\lVert q_\mu T_1^{\mu\nu}\rVert$ | $\lvert M_{\mathrm{dD}} - M_{\mathrm{TT}}\rvert$ | $\lvert T_2^{\mu\nu}\delta h_{\mu\nu}\rvert$ | $\mathrm{Re}(M_{\mathrm{TT\text{-}only}})$ |
|---:|---|---|---:|---:|---:|
| $0.01$ | T2a + anchor | $9.12 \times 10^{-19}$ | $1.09 \times 10^{-21}$ | $3.95 \times 10^{-18}$ | $-2.73 \times 10^{-11}$ |
| $0.01$ | No trap | $2.46 \times 10^{-5}$ | $7.42 \times 10^{-11}$ | $8.22 \times 10^{-5}$ | $-9.16 \times 10^{-12}$ |
| $0.05$ | T2a + anchor | $4.95 \times 10^{-18}$ | $8.67 \times 10^{-19}$ | $6.10 \times 10^{-18}$ | $-1.71 \times 10^{-8}$ |
| $0.05$ | No trap | $6.15 \times 10^{-4}$ | $4.64 \times 10^{-8}$ | $2.05 \times 10^{-3}$ | $-5.73 \times 10^{-9}$ |
| $0.20$ | T2a + anchor | $1.39 \times 10^{-17}$ | $8.72 \times 10^{-19}$ | $3.97 \times 10^{-17}$ | $-4.37 \times 10^{-6}$ |
| $0.20$ | No trap | $9.66 \times 10^{-3}$ | $1.19 \times 10^{-5}$ | $3.22 \times 10^{-2}$ | $-1.47 \times 10^{-6}$ |

Note $M_{\mathrm{TT\text{-}only}}$ scales strictly as $\beta^4 = \epsilon^2$ ($-2.73\times 10^{-11} \to -1.71\times 10^{-8} \to -4.37\times 10^{-6}$, exact ratios $5^4 = 625$ and $4^4 = 256$!).

### 5.3 Quadrature Convergence ($I_{T2}$ and T4-scalar 3D Dipole)

Composite Gauss-Legendre with $x = t^2$ endpoint mapping vs split adaptive `quad` ($I_{T2}^{\mathrm{quad}} = -2.1801596820906$, analytic $I_{aa} = -2\pi = -6.2831853071796$):

| $N_{\mathrm{GL}}$ | $I_{aa}$ | $I_{aa} + 2\pi$ | $I_{ab}$ | $I_{T2}$ | $I_{T2} - I_{T2}^{\mathrm{quad}}$ |
|---:|---:|---:|---:|---:|---:|
| $16$ | $-6.2832280653$ | $-4.28 \times 10^{-5}$ | $-5.1931357020$ | $-2.1801847266$ | $-2.50 \times 10^{-5}$ |
| $32$ | $-6.2831881389$ | $-2.83 \times 10^{-6}$ | $-5.1931074685$ | $-2.1801613409$ | $-1.66 \times 10^{-6}$ |
| $64$ | $-6.2831854896$ | $-1.82 \times 10^{-7}$ | $-5.1931055951$ | $-2.1801597889$ | $-1.07 \times 10^{-7}$ |
| $128$ | $-6.2831853188$ | $-1.16 \times 10^{-8}$ | $-5.1931054743$ | $-2.1801596889$ | $-6.78 \times 10^{-9}$ |
| $256$ | $-6.2831853079$ | $-7.29 \times 10^{-10}$ | $-5.1931054666$ | $-2.1801596825$ | $-4.27 \times 10^{-10}$ |
| $512$ | $-6.2831853072$ | $-4.57 \times 10^{-11}$ | $-5.1931054662$ | $-2.1801596821$ | $-2.68 \times 10^{-11}$ |

Exact $16\times$ error drop per doubling ($N^{-4}$ for $t^2\ln t$), confirming split `quad` value $I_{T2} = -2.180159682091$ (now used directly in `model_table`!).

Elliptic vs `quad` max discrepancy on $(I_0, I_U, I_K, I_{\mathrm{ret}})$: $8.88 \times 10^{-16}$. Conv. A vs Conv. B max discrepancy (including $I_{T2}$): $2.31 \times 10^{-14}$. T4-scalar 3D dipole integral at $(a, b) = (1.3, 0.9)$ converges as $u_{\max}^{-1}$ to $-a/(2r_{12}) = -0.4110960958$: error $8.67\times 10^{-3}$ ($u_{\max}=50$), $8.67\times 10^{-4}$ ($500$), $8.67\times 10^{-5}$ ($5000$).

### 5.4 Exact 2D Heller-Gaussian ODE Validation (Audit of arXiv:2302.05463 & 2503.20855)

Solving the coupled 2D Heller equations ($\dot{\Omega} = -2\Omega^2 - \frac{1}{2}V''$, $\dot{\gamma} = L + i\operatorname{Tr}\Omega$) for $V = -g_0/r$ ($g_0 = 10^{-2}$, $n=4$) and computing $2\lvert\mu\rvert/\chi$ directly from the exact four-branch reduced density matrix at $x_1 = x_{1,\mathrm{cross}}$:

| $\alpha$ | $1 - \mathcal{V}_{\mathrm{exact}}$ | $(\Delta\Phi)^2/8$ | Ratio |
|---:|---:|---:|---:|
| $10$ | $7.414073 \times 10^{-7}$ | $7.208098 \times 10^{-7}$ | $1.028576$ |
| $15$ | $3.244069 \times 10^{-7}$ | $3.203599 \times 10^{-7}$ | $1.012633$ |
| $25$ | $1.158526 \times 10^{-7}$ | $1.153296 \times 10^{-7}$ | $1.004535$ |

Exact $O(\alpha^{-2})$ convergence to $1.0000$ (note error scales as $2.86/\alpha^2$). Meanwhile, Eq. (`\label{eqn:ds1NR}`, Sec. V) of arXiv:2503.20855 integrates to $-0.42070814 = 0.500000\,I_0$ per $\pi$ after removing the duplicated term in `f` (or $+0.93166367 = -1.107257\,I_0$ if integrated literally with the duplicate line), confirming the spurious endpoint term issue (also present with opposite sign, $1.5\,I_0$, in arXiv:2302.05463).

**Exact ODE verification of $H_{\mathrm{ES}}$ (spin-1 electrostatic trap):** Solving $\dot{x} = p/\sqrt{1+\epsilon p^2}$, $\dot{p} = -x$ with $x(0)=A, p(0)=0$ yields $(\tilde{\omega}/\omega - 1)/\epsilon = -0.1874801, -0.1874950, -0.1874988$ and $C_1^{\mathrm{ES}}(\text{fixed }A) = +1.4276940, +1.4276617, +1.4276536$ at $\beta = 0.02, 0.01, 0.005$, converging quadratically in $\beta$ to the Lindstedt-Poincaré values $-3/16 = -0.1875$ and $+1.4276509$.

### 5.5 Finite-Crossing Convergence ($s_n = \frac{\pi}{8} + n\pi$, Conv. A; secular limit as $n\to\infty$)

| $n$ | $I_0$ | $C_2$ (EIH/T4s) | $C_2$ (T1) | $C_2$ (T2a) | $C_1$ | $C_{0a}$ (T1) | $C_{0a}$ (T2a) | $C_{0a}$ (T4s) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $0$ | $-0.03036$ | $+13.1563$ | $+13.7758$ | $+22.1821$ | $+6.5369$ | $+3.2981$ | $-5.1083$ | $+4.5369$ |
| $1$ | $-0.87177$ | $+8.1230$ | $+8.6642$ | $+13.4390$ | $+1.5818$ | $-1.5006$ | $-6.2753$ | $-0.4182$ |
| $2$ | $-1.71319$ | $+8.0338$ | $+8.5736$ | $+13.2840$ | $+1.4940$ | $-1.5856$ | $-6.2960$ | $-0.5060$ |
| $5$ | $-4.23744$ | $+7.9788$ | $+8.5177$ | $+13.1884$ | $+1.4398$ | $-1.6381$ | $-6.3088$ | $-0.5602$ |
| $10$ | $-8.44452$ | $+7.9602$ | $+8.4988$ | $+13.1561$ | $+1.4215$ | $-1.6558$ | $-6.3131$ | $-0.5785$ |
| $20$ | $-16.85868$ | $+7.9508$ | $+8.4893$ | $+13.1399$ | $+1.4123$ | $-1.6647$ | $-6.3153$ | $-0.5877$ |
| $\infty$ | $-\infty$ | **$+7.9414$** | **$+8.4798$** | **$+13.1235$** | **$+1.4031$** | **$-1.6737$** | **$-6.3174$** | **$-0.5969$** |

(Conv. B, $s_n = 7\pi/8 + n\pi$, converges monotonically from below to the exact same secular limits; full data in `results.json`. At $n = 0$–$2$, sudden-turn-on boundary terms $B_{\mathrm{ret}}(s_n) - B_{\mathrm{ret}}(0) = +0.07471462$ in Conv. A [where $B_{\mathrm{ret}}(0)=-0.07471462$, $B_{\mathrm{ret}}(s_n)=0$] and $-0.07471462$ in Conv. B also enter if the interaction is switched on abruptly at $t=0$ rather than adiabatically dressed.)

---

## 6. Scope, Assumptions, and Benchmark Numbers

- **Linearized mediators, order $\mathcal{O}(G^2 \epsilon)$ in $1-\mathcal{V}$:** Nonlinear GR $\mathcal{O}(G^2)$ terms in $\Phi$ (such as $-G^2 M^3/(c^2 r^2)$ and any $G^2 M_T M^2/(c^2 r^2)$ term if the trap itself were gravitational) are omitted; we assume a non-gravitational trap with $G M_T / (Ac^2) \ll \epsilon$ and $GM/(Ac^2) \ll \epsilon$.
- **Semiclassical / wave-packet regime:** Finite packet-width corrections scale as $\mathcal{O}(\alpha^{-2}) = \mathcal{O}(\hbar/(M\omega A^2))$, and zero-point energy/Laplacian contact terms from the scalar field $\phi$ scale as $\mathcal{O}(\omega') = \mathcal{O}(\epsilon/\alpha^2)$ (exponentially suppressed for non-overlapping packets). Our formula requires $1/\alpha^2 \ll \epsilon \ll 1$ and $\Phi_0 \lvert I_0\rvert n \ll 1$.
- **On-shell radiation decoherence (Schwinger-Keldysh Hadamard kernel $D^{(1)}$):** Single-branch dipole radiation decoherence scales as $\Gamma_{\mathrm{rad}} \sim \Phi_0 \epsilon^{3/2}$ for spin-0 and spin-1, and quadrupole radiation as $\Gamma_{\mathrm{rad}} \sim \Phi_0 \epsilon^{5/2}$ for spin-2. For the entanglement $\mathcal{O}(\epsilon)$ visibility shift $\sim \Phi_0^2 \epsilon$ to dominate over radiation decoherence requires $\sqrt{\epsilon} \ll \Phi_0$ (spin-0, 1) and $\epsilon^{3/2} \ll \Phi_0$ (spin-2).
- **Self-interaction and identical-particle effects:** As in arXiv:2503.20855, internal $N$-body interactions within mass 1 or mass 2 cancel in $\Delta\Phi$ at leading order (modulo $\mathcal{O}(\omega')$ variance-breathing differences), and cross-overlaps $\langle\alpha_{2a}\vert\alpha_{2b}\rangle = \mathcal{O}(e^{-(1-1/\sqrt{2})\alpha^2})$ are exponentially negligible.
- **Physical benchmark (arXiv:2302.05463):** $M = 10^{-14}\,\mathrm{kg}$, $A = 10^{-4}\,\mathrm{m}$, $\omega = 10^5\,\mathrm{s}^{-1}$ gives $\Phi_0 = 6.329\times 10^{-6}$, $\epsilon = 1.113\times 10^{-15}$, $\sqrt{\epsilon} = 3.336\times 10^{-8}$, $\alpha = 2.177\times 10^8$, $1/\alpha^2 = 2.109\times 10^{-17}$. Thus $\sqrt{\epsilon}/\Phi_0 = 5.27\times 10^{-3} \ll 1$, $\epsilon^{3/2}/\Phi_0 = 5.86\times 10^{-18} \ll 1$, $(1/\alpha^2)/\epsilon = 1.90\times 10^{-2} \ll 1$, and after $t = 1\,\mathrm{s}$ ($n \approx 3.18\times 10^4$), $1 - \mathcal{V}_0 = 3.59\times 10^{-3}$.
- **Cross-check with arXiv:2503.20855:** At $\epsilon = 0.01$ (Fig. 3 of arXiv:2503.20855), the corrected fractional shifts $\epsilon C_s$ are $+3.00\%$ (static $T^{00}$-only), $+7.94\%$ (spin-2, T4-scalar/EIH), $+8.48\%$ (spin-2, T1), $+13.12\%$ (spin-2, T2a), $+1.40\%$ (spin-1, same $H_0$), $-0.60\%$ (spin-0a, T4-scalar), $-1.67\%$ (spin-0a, T1), and $-6.32\%$ (spin-0a, T2a).
- **Note on $C_s$ sign for static $T^{00}$-only:** When restricted to $T^{00}$-only at the actual shifted crossing time $s_n = \tilde{\omega} T_n$, the first-order phase carries $(1+3\gamma) = (1 + \frac{3}{2}\epsilon)$ in $\delta S^{(1)}$; squaring gives $1 + 6\gamma = 1 + 3\epsilon$, reproducing the $+3$ coefficient in $V_{\mathrm{wr}}$'s $(\frac{1}{2\omega\alpha^2} + 3)$ and $\Delta V_{\mathrm{rel}}$ of arXiv:2503.20855 while eliminating its spurious $I^{\mathrm{rel}}$ and $-\frac{1}{2}\dot{I}^{NR}$ terms.

---

## 7. Reproduction Command

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
    python3 submission/PC-005393/harmonium_retarded.py
```

Outputs `submission/PC-005393/results.json` and summary stdout in ~13 seconds on 1 CPU thread.

---

## 8. Opened Sources

1. J. Yant and M. Blencowe, *"Gravitational Harmonium: Gravitationally Induced Entanglement in a Harmonic Trap"*, Phys. Rev. D **107**, 106018 (2023), [arXiv:2302.05463](https://arxiv.org/abs/2302.05463) (LaTeX source read).
2. J. Yant and M. Blencowe, *"An Operational Quantum Field Theoretic Model for Gravitationally Induced Entanglement"*, Phys. Rev. D **114**, 026006 (2026), [arXiv:2503.20855](https://arxiv.org/abs/2503.20855) (LaTeX source read).
3. A. Trenggana and F. P. Zen, *"Coherent Entanglement between Massive Oscillators from the Quantized Gravitational Field"*, [arXiv:2606.12901](https://arxiv.org/abs/2606.12901) (LaTeX source read).
4. L. M. van Manen, T. Blankenstein, and A. Mazumdar, *"Gravitationally Induced Entanglement of Matter in Quadratic Curvature Gravity and Constraints on Ghost Mass"*, [arXiv:2609.22501](https://arxiv.org/abs/2609.22501) (LaTeX source read).
5. M. Toroš, M. Schut, P. Andriolo, S. Bose, and A. Mazumdar, *"Relativistic Dips in Entangling Power of Gravity"*, Phys. Rev. D **111**, 036026 (2025), [arXiv:2405.04661](https://arxiv.org/abs/2405.04661) (LaTeX source read, Secs. I–IV).
6. D. Carney, *"Newton, entanglement, and the graviton"*, Phys. Rev. D **105**, 024029 (2022), [arXiv:2108.06320](https://arxiv.org/abs/2108.06320) (abstract opened).
7. N. Mitrakos, M. Papageorgiou, T. R. Perche, and M. Christodoulou, *"When does entanglement through gravity imply gravitons?"*, Phys. Rev. D **114**, 025019 (2026), [arXiv:2601.03214](https://arxiv.org/abs/2601.03214) (abstract opened).
