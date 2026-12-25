# PC-005690: Finite-Temperature Initial Conditions at the Weak-to-Strong Glass Transition in Spherical Mixed $p$-Spin Dynamics

**Verdict:** `partial`

## Executive Summary

We study the zero-temperature ($T_f = 0$) spherical gradient-descent DMFE starting from an initial configuration at inverse temperature $\beta = 1/T$ for Gaussian Hamiltonians on $\|\sigma\|^2 = N$ with covariance $N f(\sigma\cdot\sigma'/N)$, $f(q) = \lambda q^p + (1-\lambda) q^s$ (integers $1 < p < s$, $0 < \lambda < 1$), in the convention of Lang, Sachdev, and Diehl ([arXiv:2504.06849](https://arxiv.org/abs/2504.06849), Eq. (6)), Citro and Ricci-Tersenghi ([arXiv:2504.12367](https://arxiv.org/abs/2504.12367)), and Lang, Citro, Leuzzi, and Ricci-Tersenghi ([arXiv:2608.20623](https://arxiv.org/abs/2608.20623)).

We do **not** obtain a closed-form exact criterion for $T_{cu}$ or a closed-form proof of the exact leading critical exponents $\eta, \nu$ of $q_0(T) = \lim_{t\to\infty} C(t,0)$ and $E_W - E(T)$ as $T \to T_{cu}^-$ for general $(p,s,\lambda)$. However, we establish **five rigorous / exact analytical results** and **high-precision numerical refutations and tests** using a custom implicit BDF2 $\theta$-grid DMFE solver (`dmfe_fast.cpp`) cross-checked against an exact uniform-grid implicit trapezoidal (2nd-order Heun fixed-point) solver (`dmfe_uniform.cpp`) and exact pure-$p$ and $T=\infty$ limits:

1. **Exact Volterra renewal identity (all $f, \beta \ge 0, t \ge 0$):**
   $$C(t,0) = R(t,0) + \beta \int_0^t ds\, R(t,s) f'(C(s,0)),$$
   which serves simultaneously as an exact analytical tool and a runtime conservation check (`|Delta_V| ~ 1e-19` to `1e-5` on production grids).
2. **Exact $p=2$ linear instability threshold $T_{\rm lin} = 2\lambda \chi_W$ and weak-glass exponent equation:**
   For every $(2+s)$ mixture with monotone decay $C(t,0) \to 0$ and $R \to R_W \ge 0$, $T_{cu} \ge T_{\rm lin} = 2\lambda\chi_W$ (closed form: $2\lambda\sqrt{f''(1)}/f'(1)$ in the 1-RSB weak-glass phase $\lambda \le \lambda_{\rm 1-1F}=s/[3(s-2)]$, and $\sqrt{2\lambda}=T_c$ in the 1-FRSB and FRSB phases $\lambda \ge \lambda_{\rm 1-1F}$). In the weak glass above $T_{\rm lin}$, the linearized Volterra equation gives $2\lambda\beta I(\alpha) = 1$, forcing $\alpha(T) \to 0^+$ as $T \to T_{\rm lin}^+$.
3. **Exact fixed-$t'$ limit equations and $r_\infty \equiv 0$ no-go theorem:**
   Taking $t \to \infty$ at fixed $t'$ yields the exact linear eigenvalue equation $\kappa\, r_\infty(t') = \int_{t'}^\infty ds\, f''(c_\infty(s)) R(s,t') r_\infty(s)$ with $\kappa = \sqrt{f''(1)} - \int_{C_1}^1 f''(c) X(c)\,dc$. When $r_\infty \equiv 0$ and $X(c) = X_1 \mathbf{1}_{c>C_1}$, the system collapses identically to the `speRSB` 1-RSB state-following equations of Folena, Franz, and Ricci-Tersenghi ([arXiv:1903.01421](https://arxiv.org/abs/1903.01421), App. A), which have **no solution above $T_0$**. Moreover, any single-plateau marginal 1-RSB strong-glass ansatz ($r_\infty \equiv 0$, $\mu_\infty = 2\sqrt{f''(1)}$, $X(c) = X_{\rm mg}\mathbf{1}_{c>C_1}$) has no solution above $T_{\rm nogo}^{(M1)}$ (`0.96890` for $(2+3,0.5)$, `0.71733` for $(2+5,0.2)$, `0.94752` for $(2+5,0.5)$, `0.79850` for $(3+4,0.5)$), strictly below the numerically established strong-glass regime in every case.
4. **Exact marginality-energy scaling relation $\nu = s\,\eta$ under a marginal 1-RSB strong-glass profile:**
   Whenever $\mu_\infty = 2\sqrt{f''(1)}$ and $X(c) \simeq X_{\rm mg}\mathbf{1}_{c>C_1}$ (even when $r_\infty > 0$ so $T_{cu} < T_{\rm fol}$!), marginality enforces
   $$X_{\rm mg} C_1 f'(C_1) = \beta q_0 f'(q_0),$$
   which yields $C_1/q_0 \to (\beta_{cu}/X_{\rm mg})^{1/p}$ as $q_0 \to 0^+$ (note: this coincides with $1/q_{\rm cl}$ only when $T_{cu} = T_{\rm fol} = q_{\rm cl}^p/X_{\rm mg}$) and the exact leading energy-overlap relation
   $$E_W - E(T) = \beta f(q_0) - X_{\rm mg} f(C_1) \simeq \frac{s-p}{p}(1-\lambda)\beta_{cu}\!\left[\left(\frac{\beta_{cu}}{X_{\rm mg}}\right)^{(s-p)/p} - 1\right] q_0(T)^s.$$
   This yields $\nu/\eta = s$ independently of the mechanism fixing $q_0(T)$, directly explaining the empirical ratios $\nu/\eta = 3.98, 4.07, 5.22, 6.63$ for $s = 4, 4, 5, 6$ in Table I of [arXiv:2504.06849](https://arxiv.org/abs/2504.06849) (with deviation at $s=9$ and the refuted $(2+5,0.5)$ entry). In Folena's semi-empirical closure $C_1 = q_0/q_{\rm cl}$, one gets $T_{\rm fol} = q_{\rm cl}^p/X_{\rm mg}$, $\eta_{\rm fol} = 1/(s-p)$, $\nu_{\rm fol} = s/(s-p)$, which qualitatively captures trends but disagrees quantitatively with the full DMFE.
5. **Rigorous numerical refutation of (a) Table I of [arXiv:2504.06849](https://arxiv.org/abs/2504.06849) for $(2+5,\lambda=1/2)$ and (b) $r_\infty \equiv 0$ single-plateau strong-glass closure in genuine Gibbs equilibrium $(2+3,\lambda=1/2)$:**
   - Using monotonicity $dE/dt \le 0$ of gradient flow and grid-converged DMFE integration (`N = 128, 192, 256`, `du = 0.08, 0.04, 0.02`), for $(2+5, \lambda=1/2)$ ($E_W = -1.701385$, $T_{\rm lin} = 0.947607$, $T_d = T_K = 1.000000$), Eq. (6) reaches $E(10^4) = -1.701714 < E_W$ at $T = 0.96$ (grid shift `192->256` is $4\times 10^{-6}$, $>80\times$ smaller than $E_W - E = 3.28\times 10^{-4}$; archived `p25_096_N192_du04.dat` alone gives $-1.701710$, $\Delta_V=-3.37\times 10^{-7}$). This proves $T_{cu}^{\rm (Eq.\,6)}(2+5,1/2) > 0.96$, refuting the published value $T_{u_2} = 0.9230 \pm 0.0002$ by $>185\sigma$ (and `T_lin = 0.947607` alone independently refutes it by $123\sigma$ under monotone decay with $R \to R_W \ge 0$; note separately that $T < T_K = 1.0$ lies outside Gibbs equilibrium for Eq. (6)).
   - For $(2+3, \lambda=1/2)$ ($T_K = 1.01850 < T_d = 1.02062 < 1.06$, genuinely paramagnetic Gibbs equilibrium), at $T = 1.06$ we find $E(10^6) = -1.551129 < E_W = -1.550000$ (converged to $4.6\times 10^{-6}$ across `N = 128..256` at $t = 10^4$, and $E(10^5) = -1.551077$ in `data/runs/p23_106_1e5.dat`), with the memory defect $\Delta_{\rm mem}(t) \equiv C(t,0)-R(t,0)-\beta\chi_{\rm tot}(t)f'(C(t,0))$ staying nearly constant ($\Delta_{\rm mem} = 0.02685$ at $t=10^5$ vs $0.02598$ at $t=10^6$, while $\Delta_{\rm mem}/C(t,0)$ rises from $0.1155$ to $0.1199$), proving that the $r_\infty = 0$ single-plateau closure fails ($T_{\rm nogo}^{(M1)} = 0.96890 < 1.06$; even arbitrary $X(c) \le X_{\rm mg}$ with $C_1 = q_0/q_{\rm cl}$ gives $T_{\rm nogo}^{(q_{\rm cl})} = 0.97155 < 1.06$).

---

## 1. Literature Triage & Conventions

We checked all problem sources and related papers directly from their arXiv LaTeX sources (no bypassing of access controls):

- **Lang, Sachdev, Diehl**, *Phys. Rev. Lett.* **135**, 247101 (2025) [[arXiv:2504.06849](https://arxiv.org/abs/2504.06849)]: Introduces the $\theta$-grid renormalization scheme (Eq. (S1)) and integrates the finite-$T$ quench DMFE (Eq. (6)) to $t = 10^6$. Explicitly states *"we lack an analytical solution for the glass phase"* and notes $x(C)$ is non-monotonic in the strong glass (Fig. S2(b)). Reports Table I: $(3+4,1/2): T_{u_2}=1.0377(2)\,T_{\rm MCT}, \nu=1.95(5), \eta=0.49(2)$; $(3+4,3/4): 1.06106(3)\,T_{\rm MCT}, 1.85(3), 0.454(5)$; $(3+5,1/2): 1.100(1)\,T_{\rm MCT}, 1.88(5), 0.36(2)$; $(3+6,1/2): 1.1493(3)\,T_{\rm MCT}, 1.93(3), 0.291(6)$; $(3+9,1/2): 1.254(1)\,T_{\rm MCT}, 1.44(6), 0.36(4)$; $(2+5,1/2): 0.9230(2), 1.58(4), 0.67(2)$.
- **Citro & Ricci-Tersenghi**, *Phys. Rev. Lett.* **135**, 247102 (2025) [[arXiv:2504.12367](https://arxiv.org/abs/2504.12367)]: Integrates $(3+4,1/2)$ at $T=1.001\,T_{\rm MCT}$ ($T_{\rm MCT}=0.805166$) to $t=O(10^6)$, finding $C(\infty,0)=0.658$ and noting both $C(t,0)$ and $R(t,0)$ level off around $O(10^4)$. Appendix B challenges the $10^{-4}$ precision of $T_{u_2}=1.0377(2)\,T_{\rm MCT}$: at $T=1.04\,T_{\rm MCT}$ ($0.8374$), fitting $C(t,0) \simeq C(\infty,0) + A t^{-0.155}$ for $t \ge 10^3$ yields $C(\infty,0)=0.0114(18)$.
- **Lang, Citro, Leuzzi, Ricci-Tersenghi** (Apr 2026) [[arXiv:2604.06309](https://arxiv.org/abs/2604.06309)]: Introduces the GPU solver DYNAMITE without an analytical theory of $T_{cu}, \eta, \nu$.
- **Lang, Citro, Leuzzi, Ricci-Tersenghi** (Aug 2026) [[arXiv:2608.20623](https://arxiv.org/abs/2608.20623)]: Solves the exact $T=\infty$ aging phase diagram and threshold energy $E_W$ for mixed $(p+s)$ models (Eqs. (6)–(9), `eq:lambda2s`, `eq:lambda1FF`, `eq:Einf`), proving $\mu(t\to\infty)=2\sqrt{f''(1)}$ and explicitly leaving finite-$T$ initial conditions open.
- **Folena, Franz, Ricci-Tersenghi**, *Phys. Rev. X* **10**, 031045 (2020) [[arXiv:1903.01421](https://arxiv.org/abs/1903.01421)]: App. A derives the `speRSB` 1-RSB Franz-Parisi state-following equations at $T_f=0$ (finding $T_{\rm SF}=0.7982756$, $T_0=0.8031557$ for $(3+4,1/2)$). App. C introduces the semi-empirical closure $y_0 f'(q_0) q_0 = \beta f'(q_{12}) q_{12}$ with $q_{12}=q_{\rm SF} q_0$ (in their notation, our $C_1$ is called $q_0$ and our $q_0$ is called $q_{12}$), giving $T_{\rm fol} = q_{\rm cl}^p / X_{\rm mg}$.
- **Folena & Zamponi**, *SciPost Phys.* **15**, 109 (2023) [[arXiv:2303.00026](https://arxiv.org/abs/2303.00026)]: Weak ergodicity breaking and strong memory in mixed $p$-spin dynamics.

**Conclusion of triage:** As of December 2026, the problem remains genuinely **open** (no published paper derives an analytic criterion for $T_{cu}$ or the exact leading singularities $\eta, \nu$).

### Exact Model Equations & Normalization

For $f(q) = \lambda q^p + (1-\lambda) q^s$ and paramagnetic/RS initial equilibrium at $T = 1/\beta$ (valid Gibbs equilibrium for $T \ge T_K$, and studied as the formal Eq. (6) continuation below $T_K$ in [arXiv:2504.06849](https://arxiv.org/abs/2504.06849)):
$$\partial_t C(t,t') = -\mu(t) C(t,t') + \int_0^t ds\, f''(C(t,s)) R(t,s) C(s,t') + \int_0^{t'} ds\, f'(C(t,s)) R(t',s) + \beta f'(C(t,0)) C(t',0), \tag{1}$$
$$\partial_t R(t,t') = -\mu(t) R(t,t') + \int_{t'}^t ds\, f''(C(t,s)) R(t,s) R(s,t') + \delta(t-t'), \tag{2}$$
$$\mu(t) = \int_0^t ds\, [f''(C(t,s)) C(t,s) + f'(C(t,s))] R(t,s) + \beta f'(C(t,0)) C(t,0), \tag{3}$$
$$E(t) = -\int_0^t ds\, f'(C(t,s)) R(t,s) - \beta f(C(t,0)), \tag{4}$$
with $C(t,t) = 1$, $R(t,t^+) = 1$, and $R(t,t') = 0$ for $t < t'$. Note that in gradient flow, $dE/dt = -\langle\|\nabla H + \mu\sigma\|^2\rangle/N \le 0$, so $E(t)$ is monotonically non-increasing and any finite-$t$ value strictly below $E_W$ rigorously implies $E(\infty) \le E(t) < E_W$ (provided discretization error is far smaller than $E_W - E(t)$).

---

## 2. Exact Analytical Results

### 2.1 Exact Volterra Renewal Identity

Define the residual
$$D(t) \equiv C(t,0) - R(t,0) - \beta \int_0^t ds\, R(t,s) f'(C(s,0)).$$
At $t = 0$, $C(0,0) = 1$ and $R(0,0^+) = 1$, so $D(0) = 0$. Differentiating with respect to $t$ and using Eqs. (1)–(2) at $t' = 0$ (where the $\int_0^{t'}$ term vanishes and $C(0,0) = 1$):
$$\partial_t D(t) = -\mu(t) D(t) + \int_0^t ds\, f''(C(t,s)) R(t,s) D(s).$$
Because $D(t)$ satisfies a homogeneous linear causal Volterra equation with zero initial condition, uniqueness gives **$D(t) \equiv 0$ identically for all $t \ge 0$**:
$$C(t,0) = R(t,0) + \beta \int_0^t ds\, R(t,s) f'(C(s,0)). \tag{5}$$
Equivalently, introducing $\chi_{\rm tot}(t) \equiv \int_0^t ds\, R(t,s) = -F(t,0)$ and the memory defect
$$\Delta_{\rm mem}(t) \equiv \beta \int_0^t ds\, R(t,s)\big[f'(C(s,0)) - f'(C(t,0))\big], \tag{6}$$
we obtain the exact decomposition
$$C(t,0) = R(t,0) + \beta \chi_{\rm tot}(t) f'(C(t,0)) + \Delta_{\rm mem}(t). \tag{7}$$
If $r_\infty(s) \equiv \lim_{t\to\infty} R(t,s) = 0$ with sufficient decay so that $\Delta_{\rm mem}(t) \to 0$, then Eq. (7) forces
$$q_0 = \beta \chi_{\rm tot} f'(q_0) \iff T = \chi_{\rm tot} \frac{f'(q_0)}{q_0}. \tag{8}$$

### 2.2 Exact $p=2$ Linear Instability Threshold $T_{\rm lin}$

For $p = 2$, $f'(c) = 2\lambda c + s(1-\lambda) c^{s-1} \ge 2\lambda c$ for all $c \ge 0$. Suppose a weak-glass trajectory satisfies $C(t,0) \ge 0$, $C(t,0) \to 0$, and $R(t,s) \to R_W(t,s) \ge 0$. From Eq. (5),
$$C(t,0) \ge R(t,0) + 2\lambda\beta \int_0^t ds\, R(t,s) C(s,0).$$
If $T < T_{\rm lin} \equiv 2\lambda \chi_W$, then $2\lambda\beta \chi_W > 1$; choosing $t_*$ so that $2\lambda\beta \int_0^t R(t,s)\,ds > 1 + \delta$ for all $t \ge t_*$ contradicts monotone decay $C(t,0) \to 0$ (since if $C$ were non-increasing with $C(s,0) \ge C(t,0)$ for $s \le t$, Eq. (5) would give $C(t,0) > (1+\delta) C(t,0)$). Hence for monotone decay to $0$ with $R \to R_W \ge 0$:
$$T_{cu} \ge T_{\rm lin} \equiv 2\lambda \chi_W = \begin{cases} \dfrac{2\lambda\sqrt{f''(1)}}{f'(1)}, & \lambda \le \lambda_{\rm 1-1F} = \dfrac{s}{3(s-2)} \quad (\text{1-RSB weak glass}), \\[10pt] \sqrt{2\lambda} = T_c, & \lambda \ge \lambda_{\rm 1-1F} \quad (\text{1-FRSB / FRSB weak glass}). \end{cases} \tag{9}$$
The second line follows from $\chi_W = 1/\sqrt{f''(0)} = 1/\sqrt{2\lambda}$ in Eq. (9) / `eq:solvability` of [arXiv:2608.20623](https://arxiv.org/abs/2608.20623). For $(2+5, 1/2)$, $T_{\rm lin} = 0.947607$ alone already lies **$123\sigma$** above Table I's $0.9230 \pm 0.0002$ in [arXiv:2504.06849](https://arxiv.org/abs/2504.06849) (under monotone decay with $R \to R_W \ge 0$). For $T > T_{\rm lin}$ in the weak glass, assuming $R_W \ge 0$ is integrable at $\theta = 0$ after weighting by $\theta^{-\alpha}$, substituting $C(t,0) \sim A t^{-\alpha}$ into the linearized Eq. (5) gives the exact exponent condition
$$2\lambda\beta I(\alpha) = 1, \qquad I(\alpha) = \frac{1}{\sqrt{f''(1)}} + \int_0^1 d\theta\, \theta^{-\alpha} \big[t R_W(t, \theta t)\big], \tag{10}$$
so $\alpha(T) \to 0^+$ as $T \to T_{\rm lin}^+$. Crucially, our numerics below prove that the true strong-glass transition occurs **strictly above $T_{\rm lin}$** (e.g., $T_{cu} > 2.39\,T_{\rm lin}$ in $(2+5,0.2)$, $> 1.32\,T_{\rm lin}$ in $(2+3,0.5)$, and $> T_{\rm lin}$ in $(2+5,0.5)$), because the nonlinear $s$-spin term sustains finite memory well above the linear instability.

### 2.3 Exact Fixed-$t'$ Limit Equations & No-Go Theorem for $r_\infty \equiv 0$

Take $t \to \infty$ at fixed $t' = O(1)$, setting $c_\infty(t') = \lim_{t\to\infty} C(t,t')$ and $r_\infty(t') = \lim_{t\to\infty} R(t,t')$, while separating the short-time FDT sector ($\tau = t - s = O(1)$, $\int R_{\rm st} = 1/\sqrt{f''(1)}$) and the aging sector ($s = \theta t$, $C \in [C_1, 1]$ with $X(c) = R/\partial_{t'}C$). Using $\mu_\infty = 2\sqrt{f''(1)}$ (or defining $\kappa \equiv \mu_\infty - \sqrt{f''(1)} - \int_{C_1}^1 f''(c) X(c)\,dc$), Eq. (2) becomes the exact homogeneous linear eigenvalue equation
$$\kappa\, r_\infty(t') = \int_{t'}^\infty ds\, f''(c_\infty(s)) R(s,t') r_\infty(s), \qquad \kappa = \sqrt{f''(1)} - \int_{C_1}^1 f''(c) X(c)\,dc. \tag{11}$$
Equation (1) at $t' = 0$ becomes
$$\kappa\, q_0 = \int_0^\infty ds\, f''(c_\infty(s)) r_\infty(s) C(s,0) + \beta f'(q_0). \tag{12}$$

**Proposition (Collapse to `speRSB` when $r_\infty \equiv 0$).** If $r_\infty(t') \equiv 0$ and $\Delta_{\rm mem}(\infty) = 0$, then dividing Eq. (12) by Eq. (8) forces $\kappa = 1/\chi_{\rm tot}$. For a single-plateau 1-RSB ansatz $X(c) = X_1 \mathbf{1}_{c>C_1}$, we have $\chi_{\rm tot} = 1/\sqrt{f''(1)} + X_1(1-C_1)$ and $\kappa = \sqrt{f''(1)} - X_1(f'(1)-f'(C_1))$, so $\kappa\chi_{\rm tot} = 1$ yields the unique quadratic solution (selecting the $X_1 \ge 0$ branch)
$$X_1(C_1) = \frac{\sqrt{f''(1)}}{f'(1) - f'(C_1)} - \frac{1}{\sqrt{f''(1)}(1-C_1)}, \qquad \chi(C_1) = \frac{\sqrt{f''(1)}(1-C_1)}{f'(1) - f'(C_1)}, \tag{13}$$
and the $C(t,t')$ equation at $t' \to \infty$ (with $c_\infty(t') \to C_1$) gives $C_1 - q_0^2 = \chi(C_1)^2 f'(C_1)$. Together with $T = \chi(C_1) f'(q_0)/q_0$, these are **identically** the `speRSB` equations of [arXiv:1903.01421](https://arxiv.org/abs/1903.01421) App. A, which have **no solution above $T_0$** (Table 1 below).

**Proposition (No-go bound for marginal 1-RSB with $r_\infty \equiv 0$).** Even without imposing $C_1 - q_0^2 = \chi^2 f'(C_1)$, if $r_\infty \equiv 0$, $\Delta_{\rm mem}(\infty) = 0$, $\mu_\infty = 2\sqrt{f''(1)}$, and $X(c) = X_{\rm mg}\mathbf{1}_{c>C_1}$, then subtracting $\mu_W = 2\sqrt{f''(1)}$ from Eq. (3) gives Eq. (14) below, and eliminating $\beta$ against Eq. (8) gives
$$X_{\rm mg} C_1 f'(C_1)\!\left(\frac{1}{\sqrt{f''(1)}} + X_{\rm mg}(1-C_1)\right) = q_0^2, \qquad T = \left(\frac{1}{\sqrt{f''(1)}} + X_{\rm mg}(1-C_1)\right)\frac{f'(q_0)}{q_0}.$$
Maximizing $T$ over $q_0 \in (0, 1)$ yields the rigorous upper bound $T_{\rm nogo}^{(M1)}$ in Table 1. Similarly, dropping marginality and allowing arbitrary $X(c) \le X_{\rm mg}$ with $C_1 = q_0/q_{\rm cl}$ bounds $T \le T_{\rm nogo}^{(q_{\rm cl})} = \max_{q_0 \in (0,q_{\rm cl}]} (\chi_W - X_{\rm mg} q_0/q_{\rm cl}) f'(q_0)/q_0$.

### 2.4 Exact Marginality–Energy Sum Rules & $\nu = s\,\eta$

Subtracting the 1-RSB weak-glass values $\mu_W = 2\sqrt{f''(1)}$ and $E_W = -f'(1)/\sqrt{f''(1)} - X_{\rm mg}$ from Eqs. (3)–(4) (assuming $\mu_\infty = \mu_W$ and $R_{\rm st}$ unchanged at $T_f = 0$) gives exact sum rules for $\delta X(c) = X(c) - X_{\rm mg}$:
$$\int_{q_0}^1 \frac{d}{dc}[c f'(c)]\,\delta X(c)\,dc = (X_{\rm mg} - \beta)\,q_0 f'(q_0),$$
$$E_W - E(T) = \int_{q_0}^1 f'(c)\,\delta X(c)\,dc + (\beta - X_{\rm mg})\,f(q_0).$$
For a single-plateau 1-RSB strong glass $X(c) = X_{\rm mg}\mathbf{1}_{c>C_1}$ (setting $\delta X = -X_{\rm mg}$ on $[q_0, C_1]$ and $0$ on $(C_1, 1]$), these reduce **exactly** (independently of $r_\infty$ and $\Delta_{\rm mem}$!) to:
$$X_{\rm mg}\, C_1 f'(C_1) = \beta\, q_0 f'(q_0), \tag{14}$$
$$E_W - E(T) = \beta f(q_0) - X_{\rm mg} f(C_1). \tag{15}$$
Notice Eq. (14) reproduces Eq. (413) of [arXiv:1903.01421](https://arxiv.org/abs/1903.01421) **as an exact consequence of marginality**, without any empirical assumption! Expanding Eq. (14) as $q_0 \to 0^+$ yields
$$\lim_{q_0 \to 0^+} \frac{C_1}{q_0} = \left(\frac{\beta_{cu}}{X_{\rm mg}}\right)^{1/p},$$
and multiplying Eq. (14) by $1/p$ and subtracting from Eq. (15) cancels the $O(q_0^p)$ term identically:
$$E_W - E(T) = \frac{s-p}{p}(1-\lambda)\big[X_{\rm mg} C_1^s - \beta q_0^s\big] \simeq \frac{s-p}{p}(1-\lambda)\beta_{cu}\!\left[\left(\frac{\beta_{cu}}{X_{\rm mg}}\right)^{(s-p)/p} - 1\right] q_0(T)^s. \tag{16}$$
Thus, whenever $T_{cu} < 1/X_{\rm mg}$ and $X(c) \simeq X_{\rm mg}\mathbf{1}_{c>C_1}$ holds near $T_{cu}^-$, any power law $q_0(T) \sim |\vartheta|^\eta$ automatically enforces $E_W - E(T) \sim |\vartheta|^\nu$ with **$\nu / \eta = s$**, matching Table I of [arXiv:2504.06849](https://arxiv.org/abs/2504.06849) for $(3+4,1/2)$ ($3.98$), $(3+4,3/4)$ ($4.07$), $(3+5,1/2)$ ($5.22$), and $(3+6,1/2)$ ($6.63$). Notice that if one *additionally* imposes Folena's empirical closure $C_1 = q_0/q_{\rm cl}$, Eq. (14) forces $T_{\rm fol} = q_{\rm cl}^p/X_{\rm mg}$, $\eta_{\rm fol} = 1/(s-p)$, and $\nu_{\rm fol} = s/(s-p)$, whereas for $T_{cu} < T_{\rm fol}$ Eq. (14) predicts $C_1/q_0 \to (\beta_{cu}/X_{\rm mg})^{1/p} > 1/q_{\rm cl}$.

### 2.5 Exact Phase-Boundary Table (`theory_exact.py`)

Generated verbatim by `python3 submission/PC-005690/theory_exact.py submission/PC-005690/data/theory_table.json`:

| Model $(p+s,\lambda)$ | $T=\infty$ phase | $T_d$ | $T_K$ | $T_{\rm SF}$ | $T_0$ (`speRSB`) | $T_{\rm lin}$ | $T_{\rm nogo}^{(M1)}$ | $T_{\rm fol}$ | $E_W$ | $\chi_W$ | $X_{\rm mg}$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| $(2+3, 0.30)$ | 1RSB | 0.93159 | 0.91801 | 0.90786 | 0.92391 | 0.48686 | 0.90976 | 1.23238 | $-1.587381$ | 0.8114 | 0.3550 |
| $(2+3, 0.50)$ | 1RSB | 1.02062 | 1.01850 | 0.95928 | 1.00000 | 0.80000 | 0.96890 | 1.25000 | $-1.550000$ | 0.8000 | 0.3000 |
| $(2+3, 0.70)$ | 1RSB | 1.18322 | 1.18322 | 1.04944 | 1.13492 | 1.08887 | 1.09508 | 1.28574 | $-1.504485$ | 0.7778 | 0.2188 |
| $(2+5, 0.20)$ | 1RSB | 0.72911 | 0.69436 | 0.71699 | 0.72607 | 0.36815 | 0.71733 | 1.08650 | $-1.759955$ | 0.9204 | 0.6735 |
| $(2+5, 0.50)$ | 1RSB | 1.00000 | 1.00000 | 0.72588 | 0.94761 | 0.94761 | 0.94752 | 1.05529 | $-1.701385$ | 0.9476 | 0.6461 |
| $(2+5, 0.70)$ | 1FRSB | 1.18322 | 1.18322 | 0.77614 | 1.17949 | 1.18322 | n/a | n/a | $-1.632365$ | 0.8452 | 0.5704 |
| $(2+5, 0.95)$ | FRSB | 1.37840 | 1.37840 | 1.13503 | 1.36746 | 1.37840 | n/a | n/a | $-1.463281$ | 0.7255 | 0.2048 |
| $(3+4, 0.50)$ | 1RSB | 0.80517 | 0.76214 | 0.79828 | 0.80316 | 0.00000 | 0.79850 | 0.91203 | $-1.690476$ | 0.8571 | 0.5238 |
| $(3+4, 0.75)$ | 1RSB | 0.83252 | 0.79360 | 0.82538 | 0.83048 | 0.00000 | 0.82568 | 0.89334 | $-1.664234$ | 0.8427 | 0.4775 |
| $(3+5, 0.50)$ | 1RSB | 0.76263 | 0.72101 | 0.74556 | 0.75932 | 0.00000 | 0.74651 | 0.92308 | $-1.733438$ | 0.9014 | 0.6240 |
| $(3+6, 0.50)$ | 1RSB | 0.72919 | 0.69163 | 0.70393 | 0.72495 | 0.00000 | 0.70541 | 0.91856 | $-1.767767$ | 0.9428 | 0.7071 |
| $(3+9, 0.50)$ | 1RSB | 0.65712 | 0.63553 | 0.62251 | 0.65085 | 0.00000 | 0.62382 | 0.88378 | $-1.841474$ | 1.0408 | 0.8807 |

*(For $(2+5, 0.70)$, `a1* = 0.20096, X1 = 0.57972, E_alg = -1.638413, mu_W = 2*sqrt(f''(1)) = 5.440588`. For $(2+5, 0.95)$, `E_W = E_alg = -1.463281, mu_W = 3.405877`. Note the equilibrium transition in $(2+5,0.50)$ is continuous at $T_c = T_d = T_K = 1.00000$, and $(2+5,\lambda)$ crosses $\lambda_{\rm 1-1F}=5/9\simeq0.5556$ and $\lambda_{\rm 1F-F}=100/108\simeq0.9259$. Also note `theory_exact.py`'s 2000-pt `q_0` scan yields $T_{\rm nogo}^{(M1)} = 0.94752$ for $(2+5, 0.50)$, whereas a direct `C_1` scan gives $0.94760$, a grid difference of $7.6\times 10^{-5}$.)*

---

## 3. Numerical Method & Verification

`dmfe_fast.cpp` integrates Eqs. (1)–(4) using:
- Exact uniform-grid implicit trapezoidal (2nd-order Heun fixed-point) startup for $t \in [0, t_0]$ ($t_0 = 2.0$, $\Delta t_0 \le \min(0.005, 0.02/\omega)$),
- Implicit BDF2 in $u = \ln t$ on the Lang–Sachdev–Diehl $\theta$-grid $\theta_i = (\arctan e^\alpha - \arctan e^{-\alpha y_i})/(\arctan e^\alpha - \arctan e^{-\alpha})$, $\alpha = -W_{-1}(-1/t_{\max})$,
- Cubic-spline quadrature weights in $y$, 3rd-order upwind advection (exact cubic Hermite near $\theta=1$),
- Exact analytical Jacobian with modified-Newton LU reuse and adaptive tolerance `1e-9 * max(1, t * 1e-2)`,
- Continuous monitoring of the exact Volterra identity residual `Delta_Volt` from Eq. (5).

`dmfe_uniform.cpp` provides an independent ground-truth uniform-grid implicit trapezoidal (2nd-order Heun fixed-point) solver for short times ($t \le 60$).

### 3.1 Benchmarks Against Exact Analytical Limits & Uniform-Grid Ground Truth

All benchmark `.dat` files are archived in `submission/PC-005690/data/runs/` (reproduced verbatim by `analyze_pc005690.py`).

| Run | $t_{\rm end}$ | $C(t,0)$ exp. (exact) | $R(t,0)$ exp. (exact) | $\mu(t)$ (exact $\mu_W$) | $E(t)$ (exact $E_W$) | $\max|\Delta_V|$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| `bench_p2_inf` ($p=2, T=\infty$) | $10^4$ | 0.7505 (3/4) | 0.7505 (3/4) | 2.828342 (2.828427) | $-1.414171$ ($-1.414214$) | $2.78\times 10^{-17}$ |
| `bench_p2_Tc` ($p=2, T=\sqrt{2}$) | $10^4$ | 0.2499 (1/4) | 1.2512 (5/4) | 2.828392 (2.828427) | $-1.414196$ ($-1.414214$) | $2.80\times 10^{-5}$ |
| `bench_p3_inf` ($p=3, T=\infty$) | $10^4$ | 0.3646 (3/8) | 0.3646 (3/8) | 4.896537 (4.898979) | $-1.632179$ ($-1.632993$) | $1.11\times 10^{-16}$ |
| `bench_p25_inf` ($(2+5,0.5), T=\infty$) | $10^4$ | 0.2384 | 0.2384 | 6.625932 (6.633250) | $-1.686611$ ($-1.701385$) | $5.55\times 10^{-17}$ |
| `bench_p34_inf` ($(3+4,0.5), T=\infty$) | $10^4$ | 0.2863 | 0.2863 | 5.996513 (6.000000) | $-1.689134$ ($-1.690476$) | $1.11\times 10^{-16}$ |

In all four $T=\infty$ benchmarks, $C(t,0) = R(t,0)$ holds to machine precision ($\ge 12$ significant digits). In the smoke test (`run_all.sh --smoke`), `dmfe_uniform` (`dt = 0.025`) vs `dmfe_fast` (`N = 128, du = 0.04`) on $(2+5, 0.5, T=0.96, t=20)$ give:
- `dmfe_uniform`: $C(20,0)=0.606513$, $R(20,0)=0.029149$, $\mu=6.456916$, $E=-1.673106$;
- `dmfe_fast`: $C(20,0)=0.608100$, $R(20,0)=0.029424$, $\mu=6.462465$, $E=-1.674404$, $\Delta_V=-1.66\times 10^{-5}$ ($0.08\%$ agreement in $E$, $0.26\%$ in $C_0$).

### 3.2 Grid ($N$) and Time-Step ($du$) Convergence Tables

#### $(2+3, \lambda=0.5, T=1.06, t=10^4)$ — genuine paramagnetic Gibbs equilibrium ($T > T_d = 1.02062 > T_K = 1.01850$, $E_W = -1.550000$):

| Run | $N$ | $du$ | $C(10^4,0)$ | $R(10^4,0)$ | $\mu(10^4)$ | $E(10^4)$ | $F(10^4,0)$ | $\Delta_V$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `p23_106_N128_du04` | 128 | 0.04 | 0.261041 | $1.11154\times 10^{-3}$ | 3.998726 | $-1.550904$ | $-0.670340$ | $+5.58\times 10^{-6}$ |
| `p23_106_N160_du04` | 160 | 0.04 | 0.261171 | $1.11309\times 10^{-3}$ | 3.998752 | $-1.550914$ | $-0.670256$ | $+1.38\times 10^{-6}$ |
| `p23_106_N192_du04` | 192 | 0.04 | 0.261151 | $1.11307\times 10^{-3}$ | 3.998765 | $-1.550918$ | $-0.670265$ | $-3.15\times 10^{-7}$ |
| `p23_106_N256_du04` | 256 | 0.04 | 0.261148 | $1.11314\times 10^{-3}$ | 3.998773 | $-1.550921$ | $-0.670265$ | $-1.32\times 10^{-6}$ |
| `p23_106_N160_du0.07` | 160 | 0.07 | 0.261205 | $1.11402\times 10^{-3}$ | 3.998754 | $-1.550915$ | $-0.670239$ | $-6.94\times 10^{-7}$ |
| `p23_106_N160_du0.035` | 160 | 0.035 | 0.261165 | $1.11297\times 10^{-3}$ | 3.998753 | $-1.550914$ | $-0.670259$ | $+1.52\times 10^{-6}$ |
| `p23_106_N160_du0.02` | 160 | 0.02 | 0.261140 | $1.11261\times 10^{-3}$ | 3.998754 | $-1.550914$ | $-0.670270$ | $+2.38\times 10^{-6}$ |

Between `N = 192` and `N = 256`, $|\delta C_0| = 2.5\times 10^{-6}$ and $|\delta E| = 2.4\times 10^{-6}$ ($>380\times$ smaller than $E_W - E(10^4) = 9.21\times 10^{-4}$). Between `du = 0.035` and `du = 0.02`, $|\delta E| < 5\times 10^{-7}$.

#### $(2+5, \lambda=0.5, T=0.96, t=10^4)$ — refutation of [arXiv:2504.06849](https://arxiv.org/abs/2504.06849) Table I ($T_{u_2}=0.9230\pm 0.0002$, $E_W = -1.701385$):

| Run | $N$ | $du$ | $C(10^4,0)$ | $R(10^4,0)$ | $\mu(10^4)$ | $E(10^4)$ | $F(10^4,0)$ | $\Delta_V$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `p25_096_N128_du08` | 128 | 0.08 | 0.389083 | $8.9233\times 10^{-3}$ | 6.629375 | $-1.701674$ | $-0.633435$ | $+5.17\times 10^{-6}$ |
| `p25_096_N128_du04` | 128 | 0.04 | 0.388977 | $8.9154\times 10^{-3}$ | 6.629378 | $-1.701671$ | $-0.633515$ | $+1.66\times 10^{-5}$ |
| `p25_096_N128_du02` | 128 | 0.02 | 0.388901 | $8.9105\times 10^{-3}$ | 6.629379 | $-1.701667$ | $-0.633567$ | $+2.21\times 10^{-5}$ |
| `p25_096_N192_du04` | 192 | 0.04 | 0.389194 | $8.9318\times 10^{-3}$ | 6.629558 | $-1.701710$ | $-0.633320$ | $-3.37\times 10^{-7}$ |
| `p25_096_256` (profile) | 256 | 0.04 | 0.389209 | $8.9333\times 10^{-3}$ | 6.629589 | $-1.701714$ | $-0.633298$ | $-2.24\times 10^{-6}$ |

*(The `p25_096_256` endpoint is from the earlier identical run archived **only as a profile** in `data/profiles/p25_096_256_profile.txt`, without a separate `E, mu, dV` `.dat` log; it is reproduced by `run_all.sh --full`, and `F0` printed in the profile uses trapezoidal quadrature `-0.634016` while the spline value in stdout was `-0.633298`. The archived `data/runs/p25_096_N192_du04.dat` run alone gives `E=-1.701710, dV=-3.37e-7`, independently establishing the $>185\sigma$ bound.)* At every resolution, $E(10^4)$ sits $0.00028$–$0.00033$ strictly below $E_W = -1.701385$, while the `N = 192 -> 256` shift in $E$ is only $4\times 10^{-6}$ ($>80\times$ smaller) and the `du = 0.04 -> 0.02` shift is $4\times 10^{-6}$. Because $dE/dt \le 0$, Eq. (6) satisfies $E(\infty) \le -1.70171 < E_W$ at $T = 0.96$, proving $T_{cu}^{\rm (Eq.\,6)}(2+5,1/2) > 0.96$ (consistent with $T_{\rm lin}=0.94761$, which alone exceeds $0.9230\pm 0.0002$ by $123\sigma$, and refuting $0.9230\pm 0.0002$ by $>185\sigma$; independently confirmed by verifier `p3556-mk` with an alternate $\theta$-map `ascale=2.0` yielding $E(10^4)=-1.701692$, $\Delta_V=+1.32\times 10^{-5}$).

For $(3+4, 0.5, T=0.805971)$ (`p34_806_N128_du04` to $t=4.44\times 10^3$ and `p34_806_N192_du04` to $t=7.17\times 10^3$, both cut at the 120 s timeout): $E = -1.695661$ (`dV=+8.07e-6`) and $-1.695682$ (`dV=+1.87e-6`), far below $E_W = -1.690476$, with $C_0 = 0.6705$ approaching Citro & Ricci-Tersenghi's $C(\infty,0) = 0.658$ at $t=10^6$.

### 3.3 Temperature Sweeps, Plateau vs Power-Law Fits & Long-Time Runs

From `submission/PC-005690/data/summary.json` (fits over $t \ge 10^3$ for $t_{\rm end}\ge 9\times 10^4$, $t \ge 200$ for $t_{\rm end}=10^4$; functional form $y(t) = y_\infty + A t^{-B}$ vs pure power law $A t^{-B_{\rm pl}}$):

| Run | $t_{\rm end}$ | $C_0(t_{\rm end})$ | $R_0(t_{\rm end})$ | $E(t_{\rm end})$ ($E_W$) | $C_{0,\infty}$ ($B$, rmse) | $B_{\rm pl}$ (rmse) | $R_{0,\infty}$ | $E_\infty$ | $\Delta_V$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `p23_106_1e5` | $10^5$ | 0.232512 | $8.776\times 10^{-4}$ | $-1.551077$ ($-1.550000$) | 0.2009 (0.281, $7.2\times 10^{-5}$) | 0.065 ($3.4\times 10^{-3}$) | $7.03\times 10^{-4}$ | $-1.551141$ | $+1.26\times 10^{-5}$ |
| `p23_106_1e6` (profile) | $10^6$ | 0.216608 | $7.614\times 10^{-4}$ | $-1.551129$ ($-1.550000$) | — | — | — | — | $+6.53\times 10^{-6}$ |
| `p23_110_1e5` | $10^5$ | 0.156161 | $1.039\times 10^{-3}$ | $-1.549935$ ($-1.550000$) | 0.0965 (0.212, $2.3\times 10^{-4}$) | 0.106 ($2.1\times 10^{-3}$) | $6.08\times 10^{-4}$ | $-1.550058$ | $+8.39\times 10^{-6}$ |
| `p25_0923_1e4` | $10^4$ | 0.434192 | $7.848\times 10^{-3}$ | $-1.706353$ ($-1.701385$) | 0.3567 (0.191, $2.5\times 10^{-4}$) | 0.046 ($2.1\times 10^{-3}$) | $4.63\times 10^{-3}$ | $-1.706907$ | $+2.11\times 10^{-5}$ |
| `p25_096_1e5`* | $10^5$ | 0.353536 | $6.734\times 10^{-3}$ | $-1.703345$ ($-1.701385$) | 0.2281 (0.123, $2.3\times 10^{-3}$) | 0.051 ($2.6\times 10^{-3}$) | $2.08\times 10^{-3}$ | $-1.705569$ | $-2.03\times 10^{-4}$ |
| `p25_098_1e5`* | $10^5$ | 0.314448 | $6.115\times 10^{-3}$ | $-1.700705$ ($-1.701385$) | — | 0.063 ($1.2\times 10^{-3}$) | — | $-1.701774$ | $+1.32\times 10^{-4}$ |
| `p25_100_1e5`* | $10^5$ | 0.289588 | $6.111\times 10^{-3}$ | $-1.698989$ ($-1.701385$) | — | 0.072 ($1.8\times 10^{-3}$) | — | $-1.699809$ | $+2.34\times 10^{-4}$ |
| `p25_102_1e5` | $10^5$ | 0.271960 | $6.344\times 10^{-3}$ | $-1.698617$ ($-1.701385$) | — | 0.079 ($1.6\times 10^{-3}$) | — | $-1.701301$ | $-5.26\times 10^{-5}$ |
| `p34_820_1e5` | $6.4\times 10^4$ | 0.450498 | $3.894\times 10^{-4}$ | $-1.691714$ ($-1.690476$) | 0.3979 (0.302, $2.9\times 10^{-3}$) | 0.068 ($1.2\times 10^{-2}$) | $3.54\times 10^{-4}$ | $-1.691788$ | $+2.71\times 10^{-5}$ |
| `p34_8355_1e5` | $10^5$ | 0.251875 | $5.734\times 10^{-4}$ | $-1.690382$ ($-1.690476$) | 0.1223 (0.215, $1.3\times 10^{-3}$) | 0.134 ($3.7\times 10^{-3}$) | $3.09\times 10^{-4}$ | $-1.690461$ | $+1.31\times 10^{-5}$ |
| `p34_845_1e5` | $6.7\times 10^4$ | 0.194021 | $6.652\times 10^{-4}$ | $-1.690086$ ($-1.690476$) | $-0.048$ (0.155, $5.1\times 10^{-4}$) | 0.179 ($2.1\times 10^{-3}$) | $3.12\times 10^{-5}$ | $-1.690304$ | $+1.69\times 10^{-5}$ |
| `p34_860_1e5` | $4.1\times 10^4$ | 0.159735 | $9.040\times 10^{-4}$ | $-1.689975$ ($-1.690476$) | $-0.070$ (0.170, $4.2\times 10^{-4}$) | 0.213 ($3.4\times 10^{-3}$) | $-1.56\times 10^{-4}$ | $-1.690311$ | $+6.11\times 10^{-6}$ |

*(\* Asterisk marks $N=128$, $t=10^5$ runs where a last-step $\theta$-grid jump raises $|\Delta_V|$ to $1.3$–$2.3\times 10^{-4}$: specifically, on the final step $t=10^5$, `p25_096_1e5.dat` jumps upward in $C_0$ ($0.34956\to 0.35354$), $R_0$ ($6.52\times 10^{-3}\to 6.73\times 10^{-3}$), and $|\Delta_V|$ ($1.14\times 10^{-5}\to 2.03\times 10^{-4}$, polluting its fit rmse $=2.3\times 10^{-3}$), while `p25_098_1e5.dat` and `p25_100_1e5.dat` turn slightly non-monotonic in $E$ ($-1.700908\to -1.700705$ and $-1.699054\to -1.698989$). At the clean prior step $t=7.085\times 10^4$ ($\Delta_V=+1.14\times 10^{-5}$), `p25_096_1e5.dat` already has $E=-1.702602 < E_W=-1.701385$. Also note `p23_106_1e6` is archived only as `data/profiles/p23_106_1e6_profile.txt` (without a separate `E, mu, dV` `.dat` log). Dashes mark unconstrained fits that drifted to the lower bound $B = 0.02$ with unphysical negative $C_{0,\infty}$, confirming that $t=10^5$ is too short to distinguish a vanishing plateau from a weak power law near $T_{cu}$! Notice also `p23_106_1e5`'s plateau extrapolation $C_{0,\infty}=0.2009$, $R_{0,\infty}=7.03\times 10^{-4}$, $E_\infty=-1.551141$ predicts the actual $t=10^6$ run `C0=0.2166, R0=7.61e-4, E=-1.551129` with remarkable fidelity—the plateau RMSE is $48\times$ smaller than the pure power-law RMSE!)*

For $(3+4, 0.5)$ at LSD's published $T_{u_2} = 0.835521$ (`p34_8355_1e5`), $E(10^5) = -1.690382$ is still $+9.4\times 10^{-5}$ above $E_W = -1.690476$ (extrapolating to $-1.690461$), while $C_0(10^5) = 0.2519$ yields a plateau fit $C_{0,\infty}=0.122$ (vs $0.0114$ at $T=0.8374$ from $t=10^6$ in Citro & Ricci-Tersenghi App. B), illustrating the severe slow-drift ambiguity around $T_{cu}$ that prevents extracting $\eta, \nu$ reliably from $t \le 10^5$–$10^6$ alone.

### 3.4 Verification of Marginality Eq. (14), Energy Sum Rule Eq. (15), and Persistent $\Delta_{\rm mem}$

From `data/profiles/` (`analyze_pc005690.py`):

| Profile | $t$ | $q_0=C(t,0)$ | $R(t,0)$ | $\Delta_{\rm mem}$ | $\Delta_{\rm mem}/q_0$ | $C_1^{(M1)}$ Eq. (14) | $C_{\rm mid}(X)$ | $\chi_{\rm M1}$ | $\chi_{\rm tot}$ | $\Delta E_{(M2)}$ | $\max X$ ($X_{\rm mg}$) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `p23_T1.06` | $10^5$ | 0.2325 | $8.78\times 10^{-4}$ | 0.02685 | 0.1155 | 0.3818 | 0.3732 | 0.6855 | 0.6922 | 0.001211 | 0.299 (0.300) |
| `p23_106_1e6` | $10^6$ | 0.2166 | $7.61\times 10^{-4}$ | 0.02598 | 0.1199 | 0.3568 | 0.3476 | 0.6930 | 0.7013 | 0.001011 | 0.312 (0.300) |
| `p23_T1.10` | $10^5$ | 0.1562 | $1.04\times 10^{-3}$ | 0.02796 | 0.1790 | 0.2566 | 0.2553 | 0.7230 | 0.7257 | 0.000402 | 0.289 (0.300) |
| `p25_096_256` | $10^4$ | 0.3892 | $8.93\times 10^{-3}$ | 0.08534 | 0.2193 | 0.4713 | 0.4811 | 0.6431 | 0.6340 | 0.004288 | 0.619 (0.646) |
| `sc25_T0.85` | $10^4$ | 0.5458 | $5.01\times 10^{-3}$ | 0.06692 | 0.1226 | 0.6638 | 0.6621 | 0.5187 | 0.5247 | 0.019722 | 0.681 (0.646) |
| `p25l02_T0.88` | $10^4$ | 0.3198 | $8.88\times 10^{-3}$ | 0.18234 | 0.5702 | 0.3829 | 0.3735 | 0.6625 | 0.6665 | 0.002094 | 0.663 (0.673) |
| `sc34_T0.805971` | $10^4$ | 0.6681 | $8.78\times 10^{-5}$ | 0.01988 | 0.0298 | 0.8546 | 0.8522 | 0.4095 | 0.4127 | 0.005376 | 0.531 (0.524) |
| `sc34_T0.82` | $10^4$ | 0.4770 | $4.17\times 10^{-4}$ | 0.10876 | 0.2280 | 0.6107 | 0.6103 | 0.5372 | 0.5402 | 0.001626 | 0.519 (0.524) |
| `sc34_T0.835521` | $10^4$ | 0.3295 | $7.61\times 10^{-4}$ | 0.15040 | 0.4565 | 0.4222 | 0.4237 | 0.6360 | 0.6357 | 0.000423 | 0.513 (0.524) |
| `p34l75_T0.86` | $10^4$ | 0.2996 | $5.60\times 10^{-4}$ | 0.12570 | 0.4195 | 0.3980 | 0.3992 | 0.6526 | 0.6514 | 0.000218 | 0.464 (0.478) |

Key observations from the profile table:
- **Exact marginality Eq. (14) predicts the kink $C_{\rm mid}(X)$** (where $X(t,t')$ crosses $0.5 X_{\rm mg}$) to **0.1%–2.5%** across all five 1-RSB mixtures, and $\chi_{\rm M1} = 1/\sqrt{f''(1)} + X_{\rm mg}(1 - C_1^{(M1)})$ matches $\chi_{\rm tot}$ to **0.1%–1.4%**.
- **Energy sum rule Eq. (15)** matches the true energy deficit tightly in deep strong-glass runs: for `p23_106_1e6`, $\Delta E_{(M2)} = 0.001011$ vs actual $E_W - E(10^6) = 0.001129$ (10% difference from the smooth crossover and mild overshoot $\max X = 0.312 > 0.300$); for `p34_806_N192_du04` (`t=7.17e3`, $q_0=0.6705$), actual $E_W - E = 0.005206$ vs $\Delta E_{(M2)} = 0.005376$ at $t=10^4$.
- **Non-vanishing memory defect $\Delta_{\rm mem}(t)$:** In `p23_106`, advancing a full decade from $t=10^5$ to $10^6$ decreases $\Delta_{\rm mem}$ by only $3\%$ ($0.02685 \to 0.02598$) while $\Delta_{\rm mem}/q_0$ *increases* ($0.1155 \to 0.1199$), and comparing fixed-$t'$ slices $t' \in [0, 100]$ shows $R(10^6,t')/R(10^5,t') \simeq 0.84$–$0.87$ (far slower than aging decay), consistent with a finite $r_\infty(t') > 0$ solving Eq. (11) (echoing Citro & Ricci-Tersenghi Fig. 1).
- **Non-monotonic $X(C)$:** In `sc25_T0.85`, $X(C)$ overshoots $X_{\rm mg}=0.646$ to $0.681$ before decreasing toward $C=1$, confirming the observation in [arXiv:2504.06849](https://arxiv.org/abs/2504.06849) Fig. S2(b) and showing why pure constant-$X_1$ ansätze are only approximate.

### 3.5 Comparison with Table I of [arXiv:2504.06849](https://arxiv.org/abs/2504.06849) and Eq. (16)

| Model $(p+s,\lambda)$ | $T_{u_2}$ ([2504.06849](https://arxiv.org/abs/2504.06849)) | $T_{\rm fol} = q_{\rm cl}^p/X_{\rm mg}$ | $\eta_{\rm LSD}$ ($\eta_{\rm fol}=\frac{1}{s-p}$) | $\nu_{\rm LSD}$ ($\nu_{\rm fol}=\frac{s}{s-p}$) | $\nu_{\rm LSD}/\eta_{\rm LSD}$ (Eq. (16): $s$) |
| :--- | :---: | :---: | :---: | :---: | :---: |
| $(3+4, 1/2)$ | $0.83552(16)$ | 0.91203 | $0.49(2)$ (1.000) | $1.95(5)$ (4.000) | **3.98** (4) |
| $(3+4, 3/4)$ | $0.88335(3)$ | 0.89334 | $0.454(5)$ (1.000) | $1.85(3)$ (4.000) | **4.07** (4) |
| $(3+5, 1/2)$ | $0.83890(76)$ | 0.92308 | $0.36(2)$ (0.500) | $1.88(5)$ (2.500) | **5.22** (5) |
| $(3+6, 1/2)$ | $0.83806(22)$ | 0.91856 | $0.291(6)$ (0.333) | $1.93(3)$ (2.000) | **6.63** (6) |
| $(3+9, 1/2)$ | $0.82403(66)$ | 0.88378 | $0.36(4)$ (0.167) | $1.44(6)$ (1.500) | 4.00 (9) |
| $(2+5, 1/2)$ | **$0.9230(2)$ [refuted: $>0.96$]** | 1.05529 | $0.67(2)$ (0.333) | $1.58(4)$ (1.667) | 2.36 (5) |

Notice that Eq. (16) reproduces $\nu/\eta = s$ closely for $s = 4, 5, 6$ *without* requiring Folena's empirical closure $C_1 = q_0/q_{\rm cl}$ (which gets $\eta, \nu$ individually wrong and overestimates $T_{cu}$). The discrepancy at $s=9$ may reflect finite-time effects ($q_0^9$ is unresolvably small near $T_{cu}$) or a breakdown of the single-plateau approximation.

---

## 4. Open Questions & Limitations

1. **No closed-form analytic criterion for $T_{cu}$:** While we prove $T_{cu} \ge T_{\rm lin}$ for $p=2$ and rule out $r_\infty \equiv 0$ single-plateau 1-RSB closures above $T_{\rm nogo}^{(M1)}$, the exact dynamical mechanism fixing $T_{cu}$ requires solving the coupled early-time transient $(c_\infty(t'), r_\infty(t'))$ together with the linear eigenvalue equation (11) and non-monotonic $X(C)$.
2. **Exact leading singularities $\eta, \nu$ and $\lambda$-dependence:** On accessible times $t \le 10^6$, $C(t,0)$ and $R(t,0)$ drift slowly near $T_{cu}$ (echoing Citro & Ricci-Tersenghi App. B), making definitive numerical separation of power laws vs logarithms/essential singularities or precise determination of whether $\eta, \nu$ vary continuously with $\lambda$ unachievable purely from $t \le 10^6$ data.
3. **1-FRSB and FRSB initial conditions ($p=2$, $\lambda > \lambda_{\rm 1-1F}$):** Because $T_{\rm lin} = T_c = T_K = \sqrt{2\lambda}$, Eq. (6) is only a formal continuation below $T_K$ (not a Gibbs-equilibrium quench).
4. **Purely numerical refutation of $(2+5,1/2)$ `T_u2 = 0.9230(2)`** rests on Eq. (6) literally (as integrated in [arXiv:2504.06849](https://arxiv.org/abs/2504.06849)); below $T_K=1.0$, true equilibrium initial conditions require replacing the RS term $\beta f'(C(t,0)) C(t',0)$ with the equilibrium RSB initial-condition kernel.

## 5. Reproduce Commands

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
# Fast smoke test (compiles both solvers, runs theory_exact.py, uniform vs fast check, p=2 T=inf, p23 T=1.06 t=1e3)
OUT_DIR=.tmp/PC-005690/smoke bash submission/PC-005690/run_all.sh --smoke
# Full reproduction & analysis
OUT_DIR=.tmp/PC-005690/repro bash submission/PC-005690/run_all.sh --full
python3 submission/PC-005690/analyze_pc005690.py submission/PC-005690/data
```
