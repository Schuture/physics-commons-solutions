# Flavour transport by single holes and doublons in a strongly repulsive $\mathrm{SU}(N \ge 3)$ Hubbard chain: exact short-range results and small-chain data (PC-001393)

## Summary

The problem, raised by Ye et al. [1], asks how a small density of mobile empty sites (holes) and doubly occupied sites (doublons) modifies Kardar–Parisi–Zhang (KPZ) flavour spreading in a one-dimensional $\mathrm{SU}(N \ge 3)$ Mott insulator ($U \gg t$, $J = 2t^2/U$). This note gives a partial result: for $N \ge 3$, doublons scatter flavour already at order $t$, unlike holes, and exact small-chain calculations show the effect on transport.

1. **Hopping identity.** A doublon exchanging places with a singlon acts as $t\,\mathcal{S}(I - 3P_{\Lambda^3})$. For $N=2$ this is a pure swap, as for a hole. For $N \ge 3$ it is not unitary up to a factor, and it changes the flavour sequence. Closed-form short-time current moments follow for all $N \ge 2$ (Theorem 2).
2. **Two-body scattering.** At $J=0$ the reflection and flavour-swap probabilities of a doublon and a magnon vanish as $k_m^2$ with an order-one prefactor. In the minimal $t$-$J$ model the hole–magnon reflection is smaller by $(J/t)^2$. In the full second-order model this $(J/t)^2$ term cancels (Theorem 3).
3. **Holes at $J=0$.** The mean profile of a weak flavour domain wall is given exactly by free-fermion counting statistics and becomes an error function with $D_h = \frac{2}{\pi}\frac{n_h}{1-n_h}t$ (Theorem 1). The subordination structure of the infinite-$U$ $\mathrm{SU}(N)$ chain is known from Moca et al. [2]; the addition here is the mean profile of the weak domain wall. The limit $J=0$ lies outside the regime of the original question.
4. **Small chains.** For $\mathrm{SU}(3)$ with one defect and $L \le 10$, at $J/t=0.2$ and times up to $t\tau=10$ ($J\tau \le 2$), a doublon moves more flavour than a hole at early times and lowers the exchange conductivity more ($18\%$ below the hole value at $t\tau=10$).

The time and length scales at which KPZ scaling would give way to another law, and the asymptotic law itself, are not determined here.

---

## Part I: Model, Schrieffer–Wolff Projection, and Exact Analytic Theorems

### 1. Model Hamiltonian and Initial Domain-Wall State

The 1D $\mathrm{SU}(N)$ Fermi–Hubbard chain with hopping $t$ and on-site repulsion $U \gg t$ is
$$H = -t \sum_{i} \sum_{\alpha=1}^{N} \left( c_{i,\alpha}^\dagger c_{i+1,\alpha} + c_{i+1,\alpha}^\dagger c_{i,\alpha} \right) + \frac{U}{2} \sum_{i} n_i(n_i - 1), \qquad n_i = \sum_{\alpha=1}^{N} c_{i,\alpha}^\dagger c_{i,\alpha}. \tag{1}$$
In the Mott regime $U \gg t$, the Hilbert space splits into Hubbard subbands indexed by $V_{\text{int}} = \frac{U}{2}\sum_i n_i(n_i-1)$. For a Mott insulator containing $N_h$ holes ($n_i = 0$), $N_D$ doublons ($n_i = 2$), and $L - N_h - N_D$ singlons ($n_i = 1$) (no triplons $n_i \ge 3$, which cost $3U$), creating or annihilating a doublon–hole pair changes $V_{\text{int}}$ by $\pm U$, so $(N_h, N_D)$ are separately conserved up to recombination times expected to be exponentially long in $U/t$.

We probe the Cartan flavour charge $\hat{q}_i = n_{i,1} - n_{i,N}$ (weights $q_1 = +1, q_N = -1, q_2 = \dots = q_{N-1} = 0$) from a weak infinite-temperature domain-wall state across the central cut between sites $j=0$ (Left, $j \le 0$) and $j=1$ (Right, $j \ge 1$):
$$\rho(0) = \bigotimes_{j} \rho_j(0), \qquad \rho_j(0) = n_h |0\rangle\langle 0| + n_1 \frac{I_1 + s_j \mu \hat{q}_j}{N} + n_D \frac{I_2 + s_j \mu \hat{q}_j}{\binom{N}{2}} \qquad (s_j = +1 \text{ for } j \le 0,\; -1 \text{ for } j \ge 1), \tag{2}$$
with $n_h + n_1 + n_D = 1$, $n_d = n_h + n_D$, and $\mu \ll 1$. The exact static local flavour susceptibility $\chi_q = \langle \hat{q}_j^2 \rangle_{\mu=0}$ is
$$\chi_q = n_1 \frac{2}{N} + n_D \frac{4(N-2)}{N(N-1)}, \qquad q_0 := \langle \hat{q}_{j\le 0}(0)\rangle = \chi_q \mu, \tag{3}$$
where the doublon susceptibility $\langle \hat{q}^2\rangle_2 = \binom{N}{2}^{-1}\sum_{\alpha<\beta}(q_\alpha+q_\beta)^2 = \frac{4(N-2)}{N(N-1)}$ vanishes identically for $N=2$ (spin singlet) and equals $\frac{2}{3} = \langle \hat{q}^2\rangle_1$ for $N=3$ ($\Lambda^2(\mathbf{3}) \cong \bar{\mathbf{3}}$). The total transferred polarization across the cut is
$$P(\tau) := \sum_{r \ge 1} \Big(\langle \hat{q}_r(\tau)\rangle - \langle \hat{q}_r(0)\rangle\Big) = \langle Q_R(\tau) - Q_R(0)\rangle = \frac{2\mu}{\dim}\Big(\mathrm{Tr}[Q_R^2] - \mathrm{Tr}[Q_R(\tau)Q_R(0)]\Big) + O(\mu^3), \tag{4}$$
where the last equality follows in linear response from $\rho(0) = \rho_\infty[1 + \mu(Q_L - Q_R)] = \rho_\infty[1 + \mu(Q_{\text{tot}} - 2 Q_R)]$ and $[H, Q_{\text{tot}}] = 0$.

---

### 2. Theorem 1: Exact $J = 0$ Hole-Only Spin–Charge Subordination at Arbitrary $n_h$ and $\mathrm{SU}(N)$

In the pure-hole $U \to \infty$ ($J = 0$) limit, $H^{(1)}_{\text{hole}} = -t \sum_{i,\alpha} P(c_{i,\alpha}^\dagger c_{i+1,\alpha} + \text{h.c.})P$ forbids double occupancy. On an open chain, particles cannot pass one another, so the Hilbert space factorizes exactly as $|\mathbf{x}\rangle_{\text{charge}} \otimes |\boldsymbol{\alpha}\rangle_{\text{flavour}}$ (ordered positions $x_1 < \dots < x_M$ and frozen flavour string $\boldsymbol{\alpha} = (\alpha_1, \dots, \alpha_M)$), with $H^{(1)}_{\text{hole}} = H_{\text{free}}^{(M)} \otimes I_{\text{flavour}}$.

**Proof of exact microscopic transfer and site-profile identities:** Since $\rho(0)$ is diagonal in $|\mathbf{x}_0\rangle|\boldsymbol{\alpha}\rangle$ and $Q_{>r} := \sum_{j > r} \hat{q}_j$ ($r \ge 0$) is strictly diagonal in $|\mathbf{x}\rangle|\boldsymbol{\alpha}\rangle$,
$$\langle Q_{>r}(\tau) \rangle = \sum_{\mathbf{x}_0, \mathbf{x}} p(\mathbf{x}_0)\, |\langle \mathbf{x} | e^{-i H_{\text{free}}\tau} | \mathbf{x}_0 \rangle|^2 \sum_{k = M - N_{>r}(\mathbf{x}) + 1}^{M} \mathbb{E}[q_{\alpha_k} | \mathbf{x}_0],$$
where $N_{>r}(\mathbf{x}) = \sum_{j > r} n_j(\mathbf{x})$. Given $\mathbf{x}_0$, let $M_R = N_{>0}(\mathbf{x}_0)$: particles with $k > M - M_R$ started in $R$ ($\mathbb{E}[q_{\alpha_k}] = -\frac{2\mu}{N}$) while particles with $k \le M - M_R$ started in $L$ ($\mathbb{E}[q_{\alpha_k}] = +\frac{2\mu}{N}$). Writing $m_r := N_{>r}(\mathbf{x}) - N_{>0}(\mathbf{x}_0)$:
- If $m_r \ge 0$: the last $M_R + m_r$ particles comprise all $M_R$ right particles plus $m_r$ left particles, giving sum $\frac{2\mu}{N}(-M_R + m_r) = Q_{>0}(\mathbf{x}_0) + \frac{2\mu}{N} m_r$.
- If $m_r < 0$: the last $M_R - |m_r|$ particles are strictly right particles, giving sum $\frac{2\mu}{N}(-M_R + |m_r|) = Q_{>0}(\mathbf{x}_0) + \frac{2\mu}{N} |m_r|$.

In *both* cases the increment is $+\frac{2\mu}{N}|m_r|$. Because $p(\mathbf{x}_0) = (1-n_h)^M n_h^{L-M}$ is the free-fermion product state $\rho_{\text{free}}$ commuting with $N_{>0}(0)$, the distribution of $m_r$ is given exactly by Klich's determinant $\chi_r(\lambda, \tau) = \det\big[n_h I + (1-n_h) e^{-i\lambda P_{>0}} e^{i\lambda P_{>r}(\tau)}\big]$. Thus, for **all** $\tau \ge 0$, **all** $n_h \in (0, 1)$, and **all** $N \ge 2$:
$$P_{\text{hole}}(\tau) = \frac{2\mu}{N} \mathbb{E}\!\left[\big|\Delta N(\tau)\big|\right] = \frac{2\mu}{N}\sum_{m \in \mathbb{Z}} |m| P_C(m, \tau), \tag{5}$$
$$\langle \hat{q}_r(\tau) \rangle = \frac{2\mu}{N}\left(\mathbb{E}\!\left[\big|N_{>r-1}(\tau) - N_{>0}(0)\big|\right] - \mathbb{E}\!\left[\big|N_{>r}(\tau) - N_{>0}(0)\big|\right]\right) \qquad (r \ge 1). \tag{6}$$
At $r = 0$, Halmos's two-projections theorem gives $\chi_C(\lambda, \tau) = \prod_a [1 - 4 n_h(1-n_h)\sin^2(\lambda/2)\, p_a(\tau)]$ with $X(\tau) = P_L(I - P_L(\tau))P_L$ and exact bulk variance
$$\kappa_2^C(\tau) = 2 n_h(1-n_h)\,\mathrm{Tr}\,X(\tau) = 2 n_h(1-n_h)\Big[2(t\tau)^2\big(J_0^2(2t\tau) + J_1^2(2t\tau)\big) - (t\tau) J_0(2t\tau) J_1(2t\tau)\Big] \simeq \frac{4}{\pi} n_h(1-n_h)\, t\tau \quad (t\tau \gg 1). \tag{7}$$

**Three time regimes and the Gaussian $\operatorname{erf}$ profile:**
1. *Microscopic ($t\tau \ll 1$):* $\mathrm{Tr}\,X(\tau) \simeq (t\tau)^2 \implies P_{\text{hole}}(\tau)/q_0 = \frac{2n_h}{1-n_h}(t\tau)^2 + O((t\tau)^4)$.
2. *Dilute ballistic single-hole regime ($t^{-1} \ll \tau \ll \tau_{\text{coll}} := \frac{\pi}{4 n_h(1-n_h) t}$):* For $n_h \ll 1$ (or $1-n_h \ll 1$), $4n_h(1-n_h) \ll 1$ makes $\Delta N(\tau)$ a Skellam (difference of two Poisson) variable with parameter $\Lambda(\tau) := \frac{1}{2}\kappa_2^C(\tau) \simeq \frac{2}{\pi} n_h(1-n_h) t\tau$, yielding the uniform crossover formula
   $$\frac{P_{\text{hole}}(\tau)}{q_0} \simeq \frac{2\Lambda e^{-2\Lambda}\big[I_0(2\Lambda) + I_1(2\Lambda)\big]}{1 - n_h} \xrightarrow{\Lambda \ll 1} \frac{4}{\pi}\frac{n_h}{1-n_h}\, t\tau \propto \tau^1. \tag{8}$$
   Physically, before $\tau_{\text{coll}}$ at most one hole crosses the cut, shifting the domain wall by $1$ site with probability $\propto n_h t\tau$.
3. *Asymptotic diffusive subordination ($\tau \gg \tau_{\text{coll}}$, $\Lambda \gg 1$):* $P_C(m,\tau)$ becomes Gaussian with variance $\kappa_2^C(\tau) \simeq \frac{4}{\pi}n_h(1-n_h)t\tau$, so $\mathbb{E}[|\Delta N|] \simeq \sqrt{2\kappa_2^C/\pi}$, giving
   $$\frac{P_{\text{hole}}(\tau)}{q_0} \simeq \frac{2\sqrt{2}}{\pi}\sqrt{\frac{n_h}{1-n_h}\,t\tau} = \sqrt{\frac{4 D_h \tau}{\pi}}, \qquad D_h = \frac{2}{\pi}\frac{n_h}{1-n_h}\, t \quad (N\text{-independent}). \tag{9}$$
   For the spatial profile Eq. (6), $N_{>r}(\tau) - N_{>0}(0) = \Delta N(\tau) - N_{[1,r]}(\tau)$ has mean $-(1-n_h)r$ and variance $\kappa_2^C(\tau) + O(r) \simeq \kappa_2^C(\tau)$ in the diffusive limit $r \sim \sqrt{D_h \tau} \ll t\tau$. Using $\frac{d}{dm_0}\mathbb{E}[|Z - m_0|] = \operatorname{erf}(m_0/\sqrt{2\sigma^2})$ for $Z \sim \mathcal{N}(0,\sigma^2)$ gives the asymptotic Gaussian profile:
   $$\langle \hat{q}_r(\tau)\rangle \simeq -q_0 \operatorname{erf}\!\left(\frac{r}{\sqrt{4 D_h \tau}}\right), \qquad \frac{\partial_r \langle \hat{q}_r(\tau)\rangle}{2 q_0} \simeq -\frac{1}{\sqrt{4\pi D_h \tau}}\exp\!\left(-\frac{r^2}{4 D_h \tau}\right). \tag{10}$$
   *(Moca et al. [2] derive the subordination structure of this limit and the equilibrium full counting statistics of the transferred spin, which is non-Gaussian with width $\sim t^{1/4}$. The mean linear-response profile Eq. (10), and hence the two-point correlator, is Gaussian with width $\sqrt{4D_h\tau}$.)*

---

### 3. Theorem 2: Exact $\mathrm{SU}(N \ge 3)$ vs $\mathrm{SU}(2)$ Doublon Dichotomy and Short-Time Moments

Write a doublon at site $i$ in the antisymmetric basis $|\alpha\beta\rangle_i := c_{i,\alpha}^\dagger c_{i,\beta}^\dagger |0\rangle = -|\beta\alpha\rangle_i$ ($\alpha < \beta$), spanning $\Lambda^2(\mathbb{C}^N)$ of dimension $\binom{N}{2}$. Acting with $T_{i,i+1} = -t \sum_\sigma (c_{i+1,\sigma}^\dagger c_{i,\sigma} + \text{h.c.})$ on the site-ordered state $|\alpha\beta\rangle_i |\gamma\rangle_{i+1} = c_{i,\alpha}^\dagger c_{i,\beta}^\dagger c_{i+1,\gamma}^\dagger |0\rangle$:
- For $\sigma = \alpha$ (nonzero iff $\gamma \neq \alpha$): $c_{i+1,\alpha}^\dagger c_{i,\alpha} c_{i,\alpha}^\dagger c_{i,\beta}^\dagger c_{i+1,\gamma}^\dagger |0\rangle = -c_{i,\beta}^\dagger c_{i+1,\alpha}^\dagger c_{i+1,\gamma}^\dagger |0\rangle = -|\beta\rangle_i|\alpha\gamma\rangle_{i+1}$.
- For $\sigma = \beta$ (nonzero iff $\gamma \neq \beta$): $c_{i+1,\beta}^\dagger c_{i,\beta} c_{i,\alpha}^\dagger c_{i,\beta}^\dagger c_{i+1,\gamma}^\dagger |0\rangle = +|\alpha\rangle_i|\beta\gamma\rangle_{i+1}$.

Hence:
$$T_{i,i+1}\big(|\alpha\beta\rangle_i|\gamma\rangle_{i+1}\big) = \begin{cases} +t\,|\gamma\rangle_i|\alpha\beta\rangle_{i+1}, & \gamma \in \{\alpha, \beta\}, \\ +t\,|\beta\rangle_i|\alpha\gamma\rangle_{i+1} - t\,|\alpha\rangle_i|\beta\gamma\rangle_{i+1}, & \gamma \notin \{\alpha, \beta\}. \end{cases} \tag{11}$$
Decomposing $\Lambda^2(\mathbb{C}^N) \otimes \mathbb{C}^N = \Lambda^3(\mathbb{C}^N) \oplus \mathbb{Y}_{(2,1)}(\mathbb{C}^N)$ ($\dim\Lambda^3 = \binom{N}{3}$, $\dim\mathbb{Y}_{(2,1)} = \frac{N(N^2-1)}{3}$), let $P_{\Lambda^3}$ be the orthogonal projector onto the totally antisymmetric subspace spanned by $|A(\alpha,\beta,\gamma)\rangle = \frac{1}{\sqrt{3}}(|\alpha\beta\rangle|\gamma\rangle + |\beta\gamma\rangle|\alpha\rangle + |\gamma\alpha\rangle|\beta\rangle)$ and $\mathcal{S}_{i,i+1}: |X\rangle_i|Y\rangle_{i+1} \mapsto |Y\rangle_i|X\rangle_{i+1}$ be the canonical swap. Direct evaluation gives $T_{i,i+1}|A\rangle_L = -2t|A\rangle_R$ while $T_{i,i+1} = +t\mathcal{S}$ on $\mathbb{Y}_{(2,1)}$, proving the **exact operator identity** (verified to $0.00 \times 10^0$ for $N = 2..5$):
$$H^{(1)}_{i,i+1}\Big|_{(2,1)\leftrightarrow(1,2)} = t\,\mathcal{S}_{i,i+1}\!\left(P_{\mathbb{Y}_{(2,1)}} - 2 P_{\Lambda^3}\right) = t\,\mathcal{S}_{i,i+1}\!\left(I - 3 P_{\Lambda^3}\right). \tag{12}$$

**Exact $N=2$ vs $N \ge 3$ dichotomy:**
- For **$N = 2$**: $\Lambda^3(\mathbb{C}^2) = \{0\}$, so $P_{\Lambda^3} \equiv 0$, $H^{(1)} = +t\mathcal{S}$ is pure swap, spin–charge factorization holds identically for doublons at $J = 0$, and $D_D^{(2)} = D_h = \frac{2}{\pi}\frac{n_D}{1-n_D} t$.
- For **$N \ge 3$**: $\dim \Lambda^3 = \binom{N}{3} \ge 1$. Because $(I - 3P_{\Lambda^3})^2 = I + 3P_{\Lambda^3}$ has eigenvalues $\{1, 4\}$ (so it is not unitary), a single doublon hopping past a third-colour singlon splits into two orthogonal flavour-swapped branches with total weight $2t^2$, changing the flavour sequence at rate $O(t)$. The level statistics in Part II suggest that the $J = 0$ doublon problem is not integrable.

**Exact closed-form short-time current-correlator moments for all $N \ge 2$:**
In the 1-doublon comoving frame on a periodic ring of length $L \ge 5$, $H(K) = e^{-iK} R + e^{iK} R^\dagger$ and $J_c(K) = -i e^{-iK} R + i e^{iK} R^\dagger$, where $R^\dagger R = t^2(I + 3P_R)$ acts on bond $(0,1)$ and $R R^\dagger = t^2(I + 3P_L)$ acts on bond $(L-1,0)$ (with $P_{R,L} = P_{\Lambda^3}$ on the right/left bond touching the doublon). Using $\langle P_R\rangle = \frac{\dim\Lambda^3}{N\dim\Lambda^2} = \frac{N-2}{3N}$ and $\mathrm{Tr}_1(P_R) = \frac{N-2}{3}I_{\Lambda^2}$ (by Schur's lemma on the irreducible representation $\Lambda^2$), we obtain $\langle P_R P_L\rangle = \left(\frac{N-2}{3N}\right)^2$. Since $[H(K), J_c(K)] = 2i[R, R^\dagger] = -6it^2(P_R - P_L)$ is strictly $K$-independent:
$$\mu_0^{(c)}(N) := \langle J_c(0)^2\rangle = 2\langle R^\dagger R\rangle = 2t^2\!\left(1 + 3\frac{N-2}{3N}\right) = \frac{4(N-1)}{N}\, t^2, \tag{13}$$
$$\mu_2^{(c)}(N) := -\ddot{C}_c(0) = \langle |[H, J_c]|^2\rangle = 36 t^4 \cdot 2\big(\langle P_R\rangle - \langle P_R P_L\rangle\big) = \frac{16(N-2)(N+1)}{N^2}\, t^4, \tag{14}$$
$$\Gamma_c^2(N) := \frac{\mu_2^{(c)}(N)}{\mu_0^{(c)}(N)} = \frac{4(N-2)(N+1)}{N(N-1)}\, t^2 \qquad \big(\equiv 0 \iff N = 2\big). \tag{15}$$
Similarly, for the flavour current $J_q$ (normalized by $\chi_q = 2/N$):
$$\mu_0^{(q)}(N) = \frac{4(N-1)}{N}\, t^2, \qquad \mu_2^{(q)}(N) = \frac{8(2N^3 - 4N^2 + N + 4)}{N^2(N-1)}\, t^4, \qquad \Gamma_q^2(N) = \frac{2(2N^3 - 4N^2 + N + 4)}{N(N-1)^2}\, t^2, \tag{16}$$
all verified to $0.00 \times 10^0$ across $N = 2, 3, 4, 5, 6, 7$ (`reproduce_pc001393.py`). Notice that from $N=2$ to $N \ge 3$, $\mu_0^{(q)}$ jumps up by $\frac{2(N-1)}{N}$ while the initial flavour decay rate $\Gamma_q^2(N)$ **drops** from $6t^2$ ($N=2$, rapid frozen-spin backflow) to $\frac{25}{6}t^2$ ($N=3$) and $4t^2$ ($N \to \infty$).

**Second-order $O(t^2/U)$ Schrieffer–Wolff Hamiltonian:** At $O(t^2/U) = O(J/2)$, virtual excursions out of fixed $(N_h, N_D)$ generate:
1. $(1,1) \to (2,0)/(0,2) \to (1,1)$: nearest-neighbour $\mathrm{SU}(N)$ superexchange $+J \sum_i (P_{i,i+1} - 1) P^{(1)}_i P^{(1)}_{i+1}$ with $J = 2t^2/U$.
2. $(2,0) \to (1,1) \to (2,0)/(0,2)$: doublon–hole pair swap $+J(|2,0\rangle\langle 2,0| + |0,2\rangle\langle 0,2| + |2,0\rangle\langle 0,2| + |0,2\rangle\langle 2,0|)$ (this lifts the $J=0$ $(2,0)$-blockade fragmentation).
3. $(2,1) \to (3,0) \to (2,1)$ ($N \ge 3$ only): virtual-triplon energy shift $-\frac{3}{4} J P_{\Lambda^3}$ ($\Delta E = -2U$), plus $(2,2) \to (3,1) \to (2,2)$ doublon–doublon exchange ($N \ge 3$ only) and 3-site correlated hopping terms of order $J/2$.

---

### 4. Theorem 3: Exact 2-Body Quantum Defect–Magnon Scattering Matrices

To compare how holes and doublons scatter long-wavelength magnons, we solve the exact 2-body scattering problem of 1 defect colliding with 1 magnon $|2\rangle$ on the ferromagnetic background $|1,1,\dots,1\rangle$.

**Case A — Doublon ($N \ge 3$) + Magnon at $J = 0$ (Exact Arbitrary-$(k_d, k_m)$ $S$-Matrix):** Consider an incident doublon $|13\rangle$ (Channel 1) of momentum $k_d \in (0, \pi)$ colliding with a magnon $|2\rangle$ of momentum $k_m \in (-\pi, \pi]$ (total conserved momentum $P = k_d + k_m$, retaining the exact magnon-recoil phase $e^{\pm i P}$), coupled to the flavour-exchanged Channel 2 ($|12\rangle$ + magnon $|3\rangle$) and the composite $|23\rangle$ state $|0\rangle$ at relative separation $m = x_m - x_d = 0$. In the comoving frame (even-$L$ convention $s_{\text{wrap}} = +1$), the asymptotic dispersion is $E = 2t\cos k_d$ with incident wave $z_{\text{in}} = e^{i k_m}$ (relative group velocity $v_m = +2t\sin k_d > 0$ from $m < 0$) and reflected wave $z_{\text{ref}} = e^{i(2k_d + k_m)}$. Defining $\psi_\pm = (\psi_1 \pm \psi_2)/\sqrt{2}$ under $2 \leftrightarrow 3$:
- The symmetric channel $\psi_+$ lies purely in $\mathbb{Y}_{(2,1)}$ and decouples from $|0\rangle$: $H\psi_+$ is a free tight-binding chain skipping site $m = 0$, giving exact pure phase transmission $t_+(k_d, k_m) = e^{-i k_m}$, $r_+(k_d, k_m) = 0$.
- The antisymmetric channel $\psi_-$ couples to $|0\rangle$ via $\langle m-1|H|m\rangle = e^{-iP}$, $\langle m+1|H|m\rangle = e^{iP}$, $\langle \pm 1,-|H|\mp 1,-\rangle = -e^{\pm iP}$, $\langle \pm 1,-|H|0\rangle = \sqrt{2}\,e^{\pm iP}$. Eliminating $\phi_0$ yields the **exact arbitrary-$(k_d, k_m)$ closed-form $S$-matrix** (verified unitary to $4.1\times 10^{-15}$ and matching the exact $3\times 3$ system to $2.5 \times 10^{-14}$ across the full 2D $(k_d, k_m)$ grid):
  $$t_-(k_d, k_m) = \frac{\big(e^{i(k_d+k_m)} - \cos k_d\big)\big(e^{2ik_d}-1\big)e^{ik_d}}{D}, \qquad r_-(k_d, k_m) = -\frac{\big(e^{i(2k_d+k_m)}-1\big)\big(e^{ik_m}-1\big)e^{2ik_d}}{D}, \tag{17}$$
  $$D(k_d, k_m) := e^{i(3k_d+k_m)}\cos k_d + e^{2i(k_d+k_m)} - 2e^{i(2k_d+k_m)} - e^{i(k_d+k_m)}\cos k_d + 1, \tag{18}$$
  with physical channel amplitudes $t_{11} = \frac{1}{2}(t_+ + t_-)$, $t_{21} = \frac{1}{2}(t_+ - t_-)$, $r_{11} = -r_{21} = \frac{1}{2} r_-$, $P_{\text{swap}} = |t_{21}|^2 + |r_{21}|^2$, and $P_{\text{refl}} = |r_{11}|^2 + |r_{21}|^2 = \frac{1}{2}|r_-|^2$. Three exact physical limits follow immediately:
  1. **Exact $\mathrm{SU}(3)$ Goldstone transparency at $k_m = 0$ ($P = k_d$):** Because $E_{21}|k_d; 13\rangle$ is an exact zero-momentum spin-rotated eigenstate, $t_-(k_d, 0) = t_+(k_d, 0) = 1$ and $r_-(k_d, 0) = 0$, enforcing $P_{\text{swap}}(k_d, 0) \equiv 0$ and $P_{\text{refl}}(k_d, 0) \equiv 0$.
  2. **Long-wavelength Goldstone magnon ($k_m \ll 1$):** Expanding Eqs. (17)–(18) to $O(k_m^2)$ yields
     $$|t_{21}|^2 = k_m^2 + O(k_m^3), \qquad P_{\text{refl}}^{(D)}(k_d, k_m) = \frac{k_m^2}{2\sin^2 k_d} + O(k_m^3), \qquad P_{\text{swap}}^{(D)}(k_d, k_m) = k_m^2\!\left(1 + \frac{1}{4\sin^2 k_d}\right) + O(k_m^3), \tag{19}$$
     so both probabilities vanish as $k_m^2$ with an $O(1)$ prefactor and no factor $(J/t)^2$.
  3. **Localized magnon at $x_m = 0$ ($k_m$-average) & $P = 0$ counter-propagating slice ($k_m = -k_d$):** Averaging over $k_m \in (-\pi, \pi]$ at $k_d = \pi/2$ yields exact localized-magnon collision probabilities $\langle P_{\text{swap}}\rangle_{k_m} = 1 - \frac{1}{2\sqrt{2}} = 0.646447$ and $\langle P_{\text{refl}}\rangle_{k_m} = \frac{1}{2} - \frac{1}{2\sqrt{2}} = 0.146447$. On the special $P = 0$ ($k_m = -k_d$) slice, Eqs. (17)–(18) simplify to $t_- = \frac{+i\sin k_d}{1 - i\sin k_d}$, $r_- = \frac{e^{-ik_d}}{1 - i\sin k_d}$, $P_{\text{swap}} = 1 - \frac{1}{2(1+\sin^2 k_d)} \in [\tfrac{1}{2}, \tfrac{3}{4}]$, $P_{\text{refl}} = \frac{1}{2(1+\sin^2 k_d)} \in [\tfrac{1}{4}, \tfrac{1}{2}]$.

**Case B — Hole (any $N$) + Magnon at finite $J \ll t$:** In the relative squeezed coordinate $m = x_m - x_h$ at total momentum $P = k_h + k_m$, the free hopping is $\tau_L = -t e^{-iP} + J$ with energy $E = -2t\cos k_h + 2J(\cos k_m - 1)$, and the missing exchange bond across the hole is an **exact rank-1 potential** $V_{\text{hm}} = J(|0\rangle - |1\rangle)(\langle 0| - \langle 1|)$. Because the incident wave has $\langle u | k_m\rangle = 1 - e^{i k_m} = O(k_m)$ while the reflected wave has $\langle k_{\text{ref}} | u \rangle = 1 - e^{-2ik_h - i k_m} = -2i\sin(k_h) e^{-i k_h} + O(k_m)$, the $\sin k_h$ cancels the relative velocity $v_{\text{rel}} \simeq 2t\sin k_h$, yielding
$$P_{\text{swap}}^{\text{hole}} \equiv 0, \qquad R_{\text{hole}}(k_h, k_m) = \frac{4 J^2}{t^2}\sin^2\!\left(\frac{k_m}{2}\right)\left[1 + O\!\left(\frac{J}{t}, k_m\right)\right] \simeq \left(\frac{J}{t}\right)^2 k_m^2. \tag{20}$$
Within the minimal $t$-$J$ model, Eqs. (19) and (20) show that two-body hole–magnon reflection is smaller than doublon–magnon reflection by a factor of order $(J/t)^2$. Case C shows that this $(J/t)^2$ term cancels once the three-site terms are kept, so Eq. (20) should not be used as a hole scattering rate of the full Hubbard model.

**Case C — Exact Finite-$J$ & Full 2nd-Order Schrieffer–Wolff Extension (Superexchange + Virtual-Triplon $-\frac{3}{4}J P_{\Lambda^3}$ + All 3-Site Correlated Hopping):** Direct Fock-space 2nd-order Schrieffer–Wolff projection of the full 1D $\mathrm{SU}(3)$ Fermi–Hubbard model (`reproduce_pc001393_ext.py`, $L=8$ exact check) shows that even with superexchange, the virtual-triplon shift $-\frac{3}{4}J P_{\Lambda^3}$, and all 3-site correlated hopping terms $V_{3\text{s}}^{(\pm)} = \pm\frac{J}{2}\big(e^{-2iP}|u_L\rangle\langle u_R| + \text{h.c.}\big)$ ($|u_L\rangle = |-1\rangle - |-2\rangle$, $|u_R\rangle = |+1\rangle - |+2\rangle$), the symmetric ($\psi_+$) and antisymmetric ($\psi_-$) channels **decouple identically** (`max cross = 4.5e-17`), the 1-hole + 1-magnon $H^{(2)}$ equals $H^{(2)}(+)$ identically (`4.4e-16`), and **exact $k_m = 0$ $\mathrm{SU}(3)$ Goldstone transparency** holds for ALL $(k_d, J/t)$ (`<=1.1e-15`, unitarity `<=2.9e-15`). Exact symbolic solution of the linearized $O(k_m)$ scattering equations yields closed-form small-$k_m$ Goldstone laws for ALL $k_d \in (0,\pi)$ and $J/t$:
- **Minimal $(0,1,2)$ $t$-$J$ (exact for ALL $k_d, J/t$):**
  $$\lim_{k_m\to 0}\frac{R_{\text{hole}}^{\min}}{k_m^2} = \left(\frac{J}{t}\right)^2, \qquad \lim_{k_m\to 0}\frac{|t_{21}|^2}{k_m^2} = 1, \qquad \lim_{k_m\to 0}\frac{P_{\text{refl}}^{(D,\min)}}{k_m^2} = \frac{1 + 2(J/t)\cos k_d + (J/t)^2}{2\sin^2 k_d}, \qquad \lim_{k_m\to 0}\frac{P_{\text{swap}}^{(D,\min)}}{k_m^2} = 1 + \frac{1}{2}\lim_{k_m\to 0}\frac{P_{\text{refl}}^{(D,\min)}}{k_m^2}. \tag{20a}$$
- **Full 2nd-order Schrieffer–Wolff (virtual-triplon + 3-site correlated hopping):** Because 1 hole + 1 magnon uses only 2 colours $\{1,2\}$ and lies inside the Bethe-ansatz integrable 1D $\mathrm{SU}(2)$ Fermi–Hubbard subspace, exact 3-site correlated hopping **cancels the $O((J/t)^2)$ hole–magnon reflection identically for every $k_h \in (0,\pi)$**:
  $$\lim_{k_m\to 0}\frac{R_{\text{hole}}^{\text{SW}}(k_h, k_m)}{k_m^2} = \frac{9\cos^2 k_h}{4}\left(\frac{J}{t}\right)^4 + O\!\left(\frac{J^5}{t^5}\right) \qquad \left(\text{at } k_h = \frac{\pi}{2}:\; \frac{9}{16}\left(\frac{J}{t}\right)^6 + \frac{9}{32}\left(\frac{J}{t}\right)^8 + \dots\right). \tag{20b}$$
  In sharp contrast, 1 doublon + 1 magnon in $\mathrm{SU}(N\ge 3)$ involves **3 colours** $\{1,2,3\}$ (outside the integrable 2-colour subspace), so 3-site hopping + virtual-triplon terms do **not** cancel doublon scattering. At $k_d = \pi/2$ they enhance it:
  $$\lim_{k_m\to 0}\frac{P_{\text{swap}}^{(D,\text{SW})}(\pi/2, k_m)}{k_m^2} = \frac{5}{4} + \frac{75}{64}\left(\frac{J}{t}\right)^2 + \frac{1923}{1024}\left(\frac{J}{t}\right)^4 + \dots \quad (= 1.2999 \text{ at } J/t=0.2,\; +4.0\%),$$
  $$\lim_{k_m\to 0}\frac{P_{\text{refl}}^{(D,\text{SW})}(\pi/2, k_m)}{k_m^2} = \frac{1}{2} + \frac{75}{32}\left(\frac{J}{t}\right)^2 + \frac{2019}{512}\left(\frac{J}{t}\right)^4 + \dots \quad (= 0.6002 \text{ at } J/t=0.2,\; +20.0\%), \tag{20c}$$
  with general-$k_d$ expansion $P_{\text{swap}}^{(D,\text{SW})}/k_m^2 = 1 + \frac{1}{4\sin^2 k_d} + \frac{\cos k_d(1 + 4\sin^2 k_d)}{4\sin^2 k_d}\frac{J}{t} + O((J/t)^2)$ (derived symbolically with SymPy and compared numerically in `reproduce_pc001393_ext.py`).

---

## Part II: Microscopic Numerical Benchmarks (`reproduce_pc001393.py`)

### 1. Exact Verification of Theorem 1 (Microscopic $4^L$ ED, Skellam Crossover, & Spatial Profile)

- **Microscopic $4^L$ $\mathrm{SU}(3)$ ED vs Halmos/Klich determinant Eq. (5):** At $L=4$ ($\dim = 256$, $n_h \in \{0.05, 0.25, 0.50\}$, $\tau \in [0.2, 3.0]$) and $L=6$ ($\dim = 4096$, $1093$ exact frozen-flavour blocks, $n_h = 0.25$), $\max|P_{\text{ED}} - P_{\text{Halmos}}| \le 1.38 \times 10^{-16}$ (machine precision).
- **Large-$L$ ($L=300$) exact Skellam ballistic-to-diffusive crossover:**

| $n_h$ | Exact $D_h/t$ | $\tau_{\text{coll}}\, t$ | $P/q_0$ ($t\tau=10$) | $P_{\text{Skel}}$ ($t\tau=10$) | $P/q_0$ ($t\tau=60$) | $P_{\text{Skel}}$ ($t\tau=60$) | $P_{\text{diff}}$ ($t\tau=60$) | Ratio $P/P_{\text{diff}}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $0.01$ | $0.00643$ | $79.33$ | $0.1207$ | $0.1197$ | $0.5599$ | $0.5573$ | $0.7009$ | $0.7988$ *(still in Skellam crossover)* |
| $0.05$ | $0.03351$ | $16.53$ | $0.5029$ | $0.4900$ | $1.5471$ | $1.5411$ | $1.5999$ | $0.9670$ |
| $0.25$ | $0.21221$ | $4.19$ | $1.5858$ | $1.5469$ | $4.0041$ | $3.9907$ | $4.0263$ | $0.9945$ |
| $0.50$ | $0.63662$ | $3.14$ | $2.7877$ | $2.7253$ | $6.9507$ | $6.9276$ | $6.9738$ | $0.9967$ |

- **Exact spatial profile Eq. (6) vs microscopic ED and Gaussian $-\operatorname{erf}((r-\tfrac{1}{2})/\sqrt{4D_h\tau})$:** Verified against exact $4^4$ microscopic $\mathrm{SU}(3)$ ED at asymmetric filling $n_h = 0.25, t\tau = 1.2$ (`max_err = 6.59e-17`), and evaluated via exact Klich determinants on $L=160$ at $t\tau = 35$ across $r = 1\dots 24$, yielding relative $L^2$ error **`0.00205`** ($0.21\%$) at $n_h = 0.25$ and **`0.00170`** ($0.17\%$) at $n_h = 0.50$, confirming Eq. (10).

### 2. $\mathrm{SU}(3)$ Single-Irrep Level Statistics in Small Sectors

Projecting onto exact $\mathrm{SU}(3)$ highest-weight subspaces $\ker(E_{12}) \cap \ker(E_{23})$ (single irrep $(p,q)$, Hamiltonian leakage $< 4\times 10^{-15}$) gives the mean gap ratios below, which are small-size indications ($\langle r \rangle_{\text{Poisson}} = 0.3863$, $\langle r \rangle_{\text{GOE}} = 0.5307$):

| System ($\mathrm{SU}(3)$) | $L$ | Irrep $(p,q)$ | `HW_dim` | $J/t$ | $\langle r \rangle$ | Diagnosis |
|---|---:|---|---:|---:|---:|---|
| 1 hole ($t$-$J$, ring) | 9 | $(1,2)$ | 70 | $0.0$ | degenerate | Exact free-fermion spin–charge factorization |
| 1 hole ($t$-$J$, ring) | 9 | $(1,2)$ | 70 | $+0.2$ | $0.4125$ | Between Poisson and GOE |
| 1 hole ($t$-$J$, ring) | 9 | $(1,2)$ | 70 | $+0.5$ | $0.4764$ | Between Poisson and GOE |
| 1 hole ($t$-$J$, ring) | 9 | $(1,2)$ | 70 | $+1.0 / -1.0$ | $0.3846 / 0.3648$ | **Integrable $\mathrm{SU}(3|1)$ SUSY point (Poisson)** |
| 1 hole ($t$-$J$, ring) | 9 | $(1,2)$ | 70 | $+2.0$ | $0.5322$ | Close to GOE |
| **1 doublon** (ring, $J=0$) | 8, 9, 10 | $(1,1),(2,1),(1,2)$ | $77, 190, 414$ | **$0.0$** | **$0.4763 \to 0.4859 \to 0.5074$** | Rises toward the GOE value with $L$ |
| **2 doublons** (open, $P=\pm 1$) | 6 | $(1,2)$ | 195 | **$0.0 / 0.2$** | **$0.5601 / 0.5369$** | Close to GOE |
| **1 hole + 1 doublon** (open) | 6 | $(1,1)$ | 240 | $0.0$ | $0.3172$ ($P_+ = P_-$) | **Exact $(2,0)$-blockade fragmentation** ($x_h < x_D$ vs $x_h > x_D$) |
| **1 hole + 1 doublon** (open) | 6 | $(1,1)$ | 240 | $+0.2$ | **$0.5282$** | Fragmentation lifted by $+J$ pair swap, close to GOE |

### 3. Bare $J = 0$ Doublon Diffusivity $\kappa_D(N) = D_D / (n_D t)$ and Charge Slowing

Using comoving-frame Chebyshev typicality (averaging over $K$ and Haar states with SEs across samples):

| System ($J=0, t=1$) | $L$ | $\dim$ | $C_c(0)$ | $C_c(2)$ | $C_c(t_{\max})$ | $I_q(2)$ | $I_q(4)$ | $I_q(t_{\max})$ or extrapolated $\kappa_D(N)$ | Enhancement vs Hole ($2/\pi = 0.637$) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Hole (any $N$) / Doublon $N=2$ | $\infty$ ($L=10$) | — | $2.000$ | $2.000$ | $2.000$ | $0.628 \pm 0.018$ | $0.690 \pm 0.026$ | **$0.6366$** (exact) | $1.00\times$ |
| Doublon $N = 3$ | $8$ | $6{,}561$ | $2.666$ | $1.272$ | $0.805$ ($t=6$) | $1.958 \pm 0.008$ | $2.368 \pm 0.012$ | $2.499 \pm 0.018$ | — |
| Doublon $N = 3$ | $10$ | $59{,}049$ | $2.664$ | $1.277$ | $0.747$ ($t=6$) | $1.963 \pm 0.002$ | $2.266 \pm 0.005$ | $2.415 \pm 0.008$ | — |
| Doublon $N = 3$ | $11$ | $177{,}147$ | $2.666$ | $1.278$ | $0.707$ ($t=6$) | $1.966 \pm 0.002$ | $2.256 \pm 0.003$ | $2.396 \pm 0.004$ *(extrapolated $\kappa_D \approx 2.37 \pm 0.08$)* | **$3.7\times$** |
| Doublon $N = 4$ | $7$ | $24{,}576$ | $2.999$ | $1.026$ | $0.759$ ($t=4$) | $2.338 \pm 0.004$ | $2.732 \pm 0.011$ | $\approx 2.9 \pm 0.15$ (extrapolated) | **$\approx 4.6\times$** |
| Doublon $N = 5$ | $6$ | $31{,}250$ | $3.195$ | $0.918$ | $0.657$ ($t=4$) | $2.516 \pm 0.005$ | $2.933 \pm 0.040$ | $\approx 3.1 \pm 0.20$ (extrapolated) | **$\approx 4.9\times$** |

*(For $N=2, L=10$, ring wrap-around at $t_{\text{wrap}} = L/2 = 5$ causes $I_q$ to rise after $t=4.5$ due to finite-size Drude weight $2/(L-1)$; for $N=3$, $L=10$ and $L=11$ agree to about $0.01$ up to $t=4$ and within $0.04$ at $t=6$. The running integral is still rising at $t=6$ and falls with $L$, so $\kappa_D(3) = 2.37 \pm 0.08$ is an extrapolation. Notice also that $C_c(t)$ decays monotonically and faster as $(N-2)/N$ grows, unlike the constant value for holes and $N=2$ doublons.)*

### 4. Microscopic Finite-$J$ Green–Kubo Benchmark ($J/t = 0.2$ and $1.0$) and Open-Chain Domain-Wall Quenches

**Finite-$J$ Green–Kubo running diffusivity $D_{\text{tot}}(\tau) = \sigma_{\text{tot}}(\tau)/\chi_q$ and superexchange conductivity $\sigma_{\text{ex}}(\tau) = \chi_q D_{\text{ex}}(\tau)$ (minimal $(0,1,2)$ $t$-$J$ Hamiltonian $H^{(1)} + H^{(2)}_{(1,1)}$, $t=1$; omitting the $O(J)$ virtual-triplon $-\frac{3}{4}J P_{\Lambda^3}$ and 3-site terms, which shift $L=6, J=0.2$ $P(2)/q_0$ by $<0.6\%$):**

*(Important normalization & finite-size note: at $N=3, L=9$, $\chi_q^{\text{hole}} = \frac{8}{9}\cdot\frac{2}{3} = 0.5926$ whereas $\chi_q^{\text{doublon}} = \chi_q^{\text{clean}} = \frac{2}{3} = 0.6667$. With $7$ active singlon–singlon exchange bonds out of $9$, the undamped geometric benchmark for $\sigma_{\text{ex}}$ is $\frac{7}{9}\sigma_{\text{clean}}$ for **both** holes and doublons, corresponding to $\frac{7}{8}D_{\text{clean}}$ for holes vs $\frac{7}{9}D_{\text{clean}}$ for doublons. Reporting $\sigma_{\text{ex}}$ directly removes this static $8/9$ susceptibility ratio. Furthermore, on a periodic ring of length $L=9$, ballistic hole wrap-around occurs at $t_{\text{wrap}} = L/2 = 4.5$, causing the finite-size ring Drude weight to inflate $D_{\text{hop}}^{\text{hole}}$ at $t > 4.5$—visible in `SU3_L9_1hole_J=0.0` jumping from exact bulk $D_{\text{hop}}(2)=0.0812$ to $0.2032$ ($t=6$) and $0.3256$ ($t=10$), and in `J=0.2` from $D_{\text{hop}}(4)=0.1030$ to $0.2667$ ($t=10$). Pre-wrap data at $t \le 4$ avoid this effect.)*

| Model ($t=1$) | $J/t$ | $\chi_q$ | $D_{\text{tot}}(2)$ | $D_{\text{tot}}(4)$ | $D_{\text{tot}}(10)$ | $D_{\text{ex}}(4)$ | $D_{\text{ex}}(10)$ | **$\sigma_{\text{ex}}(4)$** | **$\sigma_{\text{ex}}(10)$** |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Clean $\mathrm{SU}(3)$ ($L=9, n_d=0$) | $0.2$ | $0.6667$ | $0.1518 \pm 0.0004$ | $0.2665 \pm 0.0007$ | $0.4067 \pm 0.0012$ | $0.2665$ | $0.4067$ | $0.1777$ ($\frac{7}{9}$: $0.1382$) | $0.2711$ ($\frac{7}{9}$: $0.2109$) |
| Clean $\mathrm{SU}(3)$ ($L=10, n_d=0$) | $0.2$ | $0.6667$ | $0.1518 \pm 0.0003$ | $0.2665 \pm 0.0006$ | $0.4066 \pm 0.0011$ | $0.2665$ | $0.4066$ | $0.1777$ | $0.2710$ |
| $\mathrm{SU}(3)$ + 1 hole ($L=9, n_h=1/9$) | $0.2$ | $0.5926$ | $0.2212 \pm 0.0013$ | $0.3620 \pm 0.0023$ | $0.6771 \pm 0.0041^*$ | $0.2109 \pm 0.0008$ | $0.3258 \pm 0.0018$ | **$0.1250 \pm 0.0005$** | **$0.1931 \pm 0.0011$** *($-8.4\%$ vs $\frac{7}{9}\sigma_{\text{cl}}$)* |
| **$\mathrm{SU}(3)$ + 1 doublon** ($L=9, n_D=1/9$) | $0.2$ | $0.6667$ | **$0.3255 \pm 0.0010$** | **$0.4299 \pm 0.0017$** | $0.5775 \pm 0.0051$ | $0.1642 \pm 0.0005$ | $0.2385 \pm 0.0012$ | **$0.1095 \pm 0.0003$** *(**$-12.4\%$** vs hole)* | **$0.1590 \pm 0.0008$** *(**$-17.6\%$** vs hole, **$-24.6\%$** vs $\frac{7}{9}\sigma_{\text{cl}}$)* |
| $\mathrm{SU}(2)$ + 1 hole ($L=10, n_h=0.1$) | $0.2$ | $0.9000$ | $0.2118 \pm 0.0048$ | $0.3389 \pm 0.0088$ | $0.6496 \pm 0.0189^*$ | $0.2200 \pm 0.0033$ | $0.3495 \pm 0.0061$ | $0.1980 \pm 0.0029$ | $0.3145 \pm 0.0055$ |
| $\mathrm{SU}(2)$ + 1 doublon ($L=10, n_D=0.1$) | $0.2$ | $0.9000$ | $0.2152 \pm 0.0036$ | $0.3434 \pm 0.0059$ | $0.6386 \pm 0.0157^*$ | $0.2189 \pm 0.0031$ | $0.3421 \pm 0.0063$ | $0.1970 \pm 0.0028$ | $0.3079 \pm 0.0057$ *(agrees within $1\sigma$)* |
| Clean $\mathrm{SU}(3)$ ($L=9, n_d=0$) | $1.0$ | $0.6667$ | $2.0332 \pm 0.0060$ | $2.6413 \pm 0.0093$ | $5.2587 \pm 0.0238$ | $2.6413$ | $5.2587$ | $1.7609$ ($\frac{7}{9}$: $1.3696$) | $3.5058$ ($\frac{7}{9}$: $2.7268$) |
| Clean $\mathrm{SU}(3)$ ($L=10, n_d=0$) | $1.0$ | $0.6667$ | $2.0328 \pm 0.0056$ | $2.6293 \pm 0.0086$ | $4.7935 \pm 0.0178$ | $2.6293$ | $4.7935$ | $1.7529$ | $3.1957$ |
| $\mathrm{SU}(3)$ + 1 hole ($L=9$, **SUSY**) | $1.0$ | $0.5926$ | $2.0612 \pm 0.0083$ | $2.6127 \pm 0.0162$ | $4.9284 \pm 0.0449$ | $1.9571 \pm 0.0123$ | $3.6502 \pm 0.0333$ | $1.1598 \pm 0.0073$ | $2.1631 \pm 0.0197$ |
| **$\mathrm{SU}(3)$ + 1 doublon** ($L=9$) | $1.0$ | $0.6667$ | $1.6971 \pm 0.0068$ | $2.0706 \pm 0.0130$ | **$3.5732 \pm 0.0203$** | $1.6013 \pm 0.0097$ | $2.7057 \pm 0.0146$ | $1.0676 \pm 0.0065$ | **$1.8038 \pm 0.0097$** *(**$-16.6\%$** $\sigma_{\text{ex}}$ vs SUSY hole)* |

*($^*$At $t=10 > t_{\text{wrap}} = L/2$, periodic-ring wrap-around inflates $D_{\text{hop}}$ for ballistic holes and $\mathrm{SU}(2)$ doublons.)* Separating static $\chi_q$ from dynamical conductivity $\sigma_{\text{ex}}$ shows two effects at $J/t = 0.2$: pre-wrap ($t \le 4$), an $\mathrm{SU}(3)$ doublon boosts total diffusivity well above a hole ($0.3255$ vs $0.2212$ at $t=2$) via its $3.7\times$ larger direct $O(t)$ channel, while *simultaneously* suppressing the superexchange conductivity $\sigma_{\text{ex}}$ by **$-12.4\%$** at $t = 4$ and **$-17.6\%$** at $t = 10$ relative to an $\mathrm{SU}(3)$ hole ($-24.6\%$ vs $\frac{7}{9}\sigma_{\text{clean}}$, compared to $-8.4\%$ for a hole). Meanwhile, $\mathrm{SU}(2)$ gives the same hole and doublon values within about $1\sigma$, and at $J/t = 1$ the doublon, compared with the hole, lowers $\sigma_{\text{ex}}(10)$ by $16.6\%$ and $D_{\text{tot}}(10)$ by $27.5\%$.

**Open-chain microscopic domain-wall quench ($L=6,7$ in `reproduce_pc001393.py`; extended to $L=10$ in `reproduce_pc001393_ext.py`):**
- For $\mathrm{SU}(2)$ ($L=8$, exact ED), 1 hole and 1 doublon yield identical $P(\tau)/q_0$ and spatial profiles $q(r,\tau)/q_0$ to machine precision at both $J=0$ ($P(2)/q_0 = 0.3556$) and $J/t=0.2$ ($P(2)/q_0 = 0.5463$).
- For $\mathrm{SU}(3)$ ($L=6$, $J=0$), 1 hole is **strictly confined to distance $1$ from the cut** by no-passing ($q(r,2)/q_0 = [1.000, 1.000, 0.505, -0.505, -1.000, -1.000]$, $P(2)/q_0 = 0.4954$), whereas 1 doublon **breaks no-passing and penetrates all sites** ($q(r,2)/q_0 = [0.964, 0.917, 0.512, -0.516, -0.910, -0.966]$, $P(2)/q_0 = 0.6142$, $+24\%$ transfer); the same long-range penetration and transfer enhancement persist at $J/t = 0.2$ ($P(2)/q_0 = 0.7304$ vs $0.6467$ at $L=6$; $0.6671$ vs $0.5933$ at $L=7$).

### 5. Open-Chain $L = 10$ $\mathrm{SU}(3)$ Dynamics ( `reproduce_pc001393_ext.py`)

Using exact matrix-free Chebyshev propagation on an **open chain of length $L = 10$** ($\dim = 590{,}490$ for 1 doublon, $196{,}830$ for 1 hole, $59{,}049$ for clean; exact continuity $\|i[H, X] - (J_{\text{ex}} + J_{\text{hop}})\| \le 1.01\times 10^{-15}$ checked at $L=5$), we avoid the $L=9$ periodic-ring wrap-around ($t > 4.5$) and test the virtual-triplon term $-\frac{3}{4}J P_{\Lambda^3}$ at $L = 10$:

1. **Open-chain $L = 10$ Domain-Wall Quench ($t = 1, 2, 4, 6$):**
   - At $J = 0$: 1 hole remains strictly confined to the 2 central sites ($q(t=4) = [1.002, 0.999, 0.999, 0.999, 0.431, -0.435, -1.001, -1.000, -0.998, -1.004]$, $P(4)/q_0 = 0.5662 \pm 0.0039$), whereas 1 doublon penetrates all 10 sites ($q(t=4) = [0.988, 0.980, 0.948, 0.874, 0.480, -0.483, -0.874, -0.950, -0.983, -0.988]$, $P(4)/q_0 = 0.7255 \pm 0.0038$, **$+28.1\%$**).
   - At $J/t = 0.2$: profiles at $t=4$ (boundary sites $\approx \pm 1.00$) show 1 doublon ($P(4)/q_0 = 1.1457 \pm 0.0034$, $P(6)/q_0 = 1.5495 \pm 0.0036$) broadening far beyond 1 hole ($1.0250 \pm 0.0035$, $1.4138 \pm 0.0032$; $+11.8\%$ at $t=4$) and clean ($0.8545 \pm 0.0050$, $1.3074 \pm 0.0049$). Adding the virtual-triplon term $-\frac{3}{4}J P_{\Lambda^3}$ gives $P(4)/q_0 = 1.1447 \pm 0.0034$ and $P(6)/q_0 = 1.5466 \pm 0.0035$ (**$< 0.2\%$ shift**, within $0.6\sigma$).
2. **Open-chain $L = 10$ Central-Bond Bulk Conductivity at $J/t = 0.2$ ($B = \{3, 4, 5\}$):**
   On an open chain of length $L=10$, every bond $b \in \{3,4,5\}$ is an active singlon–singlon bond with exact probability $\frac{L-2}{L} = \frac{8}{10}$ for BOTH 1 hole and 1 doublon, giving exact undamped benchmark $\frac{8}{10}\sigma_{\text{clean}}^{\text{mid}}$ (`0.0812, 0.1425, 0.1809, 0.2028, 0.2144` at $t = 2, 4, 6, 8, 10$):

| Open-Chain $L=10$ Model ($J/t=0.2$) | $D_{\text{tot}}^{\text{mid}}(2)$ | $D_{\text{tot}}^{\text{mid}}(4)$ | $D_{\text{tot}}^{\text{mid}}(10)$ | $\sigma_{\text{hop}}^{\text{mid}}(4)$ | $\sigma_{\text{hop}}^{\text{mid}}(10)$ | **$\sigma_{\text{ex}}^{\text{mid}}(4)$** | **$\sigma_{\text{ex}}^{\text{mid}}(10)$** | **Damping vs $\frac{8}{10}\sigma_{\text{cl}}$ ($t=10$)** |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Clean $\mathrm{SU}(3)$ | $0.1523 \pm 0.0003$ | $0.2672 \pm 0.0005$ | $0.4020 \pm 0.0008$ | $0.0000$ | $0.0000$ | $0.1781 \pm 0.0003$ | $0.2680 \pm 0.0006$ | — ($\frac{8}{10}$: $0.2144$) |
| $\mathrm{SU}(3)$ + 1 hole | $0.2128 \pm 0.0004$ | $0.3293 \pm 0.0006$ | $0.3814 \pm 0.0012$ | $0.0386$ | $-0.0181$  | $0.1304 \pm 0.0002$ | $0.2026 \pm 0.0003$ | **$-5.5\%$** |
| **$\mathrm{SU}(3)$ + 1 doublon** (min $t$-$J$) | **$0.3080 \pm 0.0003$** | **$0.3900 \pm 0.0005$** | **$0.3564 \pm 0.0008$** | $0.1331$ | $0.0512$ | **$0.1157 \pm 0.0002$** *(**$-11.2\%$** vs hole)* | **$0.1656 \pm 0.0003$** *(**$-18.3\%$** vs hole)* | **$-22.8\%$** *($4.1\times$ hole)* |
| **$\mathrm{SU}(3)$ + 1 doublon** ($-\frac{3}{4}J P_{\Lambda^3}$) | **$0.3114 \pm 0.0003$** | **$0.3904 \pm 0.0005$** | **$0.3515 \pm 0.0008$** | $0.1334$ | $0.0502$ | **$0.1157 \pm 0.0002$** *(**$-11.2\%$** vs hole)* | **$0.1657 \pm 0.0003$** *(**$-18.2\%$** vs hole)* | **$-22.7\%$** *($4.1\times$ hole)* |

In the $L=10$ open chain, the exchange conductivity with one doublon falls below that with one hole by an amount that grows with time: $-5.1\%$ ($t=2$), $-11.2\%$ ($t=4$), $-15.1\%$ ($t=6$), $-17.2\%$ ($t=8$), $-18.3\%$ ($t=10$). The differences are much larger than the sampling errors, and adding $-\frac{3}{4}J P_{\Lambda^3}$ changes them by about $0.1\%$. $D_{\text{tot}}^{\text{mid}}$ with one doublon is the largest of the three at $t \le 4$ (`0.3900`, against `0.3293` for a hole and `0.2672` clean) and the smallest at $t = 10$ (`0.3564`, against `0.3814` and `0.4020`). These are values for one size at early times ($Jt \le 2$).

---

## Part III: Limits, open questions and reproduction

### Limits
- The finite-$J$ data are for one defect in chains of $L \le 10$ and reach $J\tau = 2$ at $J/t = 0.2$. They describe the early-time effect and do not reach a hydrodynamic regime.
- The finite-$J$ transport data use the minimal $t$-$J$ Hamiltonian, in one case with the virtual-triplon shift added. The three-site hopping terms, which are of the same order $J$, are left out of the $L = 10$ runs.
- The values of $\kappa_D(N)$ are extrapolated from running integrals that are still rising at the last time and that decrease with $L$ for $N=3$.
- Quoted standard errors describe the random-state sampling only. They do not include finite-size effects.
- The level statistics come from small symmetry sectors and are indications of non-integrability only.

### Open questions
- Whether and at which time a dilute mixture of holes and doublons turns KPZ flavour spreading into diffusion. This needs larger systems and much longer times. Related perturbations of integrable chains are treated in [3, 4], with numerical work in [5] and [6].
- The value of $\kappa_D(N)$ in the thermodynamic limit, its large-$N$ limit, and the long-time decay of the doublon current correlator at $J=0$.
- The effective scattering rate of holes at finite density in the full second-order model, where the leading $(J/t)^2$ two-body reflection cancels.

### Files and commands
- `reproduce_pc001393.py` writes `data_pc001393.json` (about 10 min on 2 CPU threads).
- `reproduce_pc001393_ext.py` covers Theorem 3 Case C and the $L=10$ open chain and writes `data_pc001393_ext.json` (about 5.4 min on 2 CPU threads).

```bash
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 python3 reproduce_pc001393.py
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 python3 reproduce_pc001393_ext.py
```

## References
1. B. Ye, F. Machado, J. Kemp, R. B. Hutson, N. Y. Yao, Universal Kardar-Parisi-Zhang dynamics in integrable quantum systems, Phys. Rev. Lett. 129, 230602 (2022), arXiv:2205.02853.
2. C. P. Moca, O. I. Pâţu, G. Zaránd, B. Dóra, Spin-Charge Subordination in the Infinite-U SU(N) Hubbard Chain, arXiv:2609.04814.
3. J. De Nardis, S. Gopalakrishnan, R. Vasseur, B. Ware, Stability of superdiffusion in nearly integrable spin chains, Phys. Rev. Lett. 127, 057201 (2021), arXiv:2102.02219.
4. C. McCarthy, S. Gopalakrishnan, R. Vasseur, Slow crossover from superdiffusion to diffusion in isotropic spin chains, Phys. Rev. B 110, L180301 (2024), arXiv:2402.18661.
5. C. P. Moca, M. A. Werner, A. Valli, T. Prosen, G. Zaránd, Kardar-Parisi-Zhang scaling in the Hubbard model, Phys. Rev. B 108, 235139 (2023), arXiv:2306.11540.
6. K. Wang, J. E. Moore, Breakdown of superdiffusion in perturbed quantum integrable spin chains and ladders, arXiv:2501.08866.
