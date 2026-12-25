# Higher-Order Matrix-Element Correlations and Generalized ETH in Haar-Random Floquet Quantum Circuits (PC-001609)

## 1. Setup and Summary of Main Results

Consider the Liao–Galitski family of Floquet random quantum circuits [1, 2] on a fixed finite $D$-dimensional cubic lattice $\mathcal{L} = (V, E)$ with $L = \prod_{\alpha=1}^D L_\alpha$ qudits total, each of local Hilbert-space dimension $q$, so that the total Hilbert-space dimension is $N = q^L$ (we use $L$ for the total number of qudits to match the problem statement; in [1, 2] $L$ denotes side length so $N = q^{L^D}$). Within each period, every nearest-neighbor bond $e \in E$ is acted upon once by an independent Haar-random two-qudit unitary $w_e \sim \mathrm{Haar}(U(q^2))$:
$$
U = W_{e_{|E|}} \cdots W_{e_2} W_{e_1}, \qquad W_e = w_e \otimes \mathbb{1}_{\setminus e},
$$
and the same $U$ is iterated stroboscopically: $U|\mu\rangle = e^{-i E_\mu}|\mu\rangle$ with quasienergies $E_\mu \in [-\pi, \pi)$ modulo $2\pi$. Let $O$ be a uniformly bounded, local, traceless Hermitian operator normalized by $\varphi(O^2) = 1$, where $\varphi(X) := N^{-1}\operatorname{Tr}(X)$, and write $m_r := \varphi(O^r) \in \mathbb{R}$ for its fixed spectral moments ($m_1 = 0, m_2 = 1$). Its free cumulants $\kappa_r(O)$ with respect to $\varphi$ are
$$
\kappa_1 = 0, \qquad \kappa_2 = 1, \qquad \kappa_3 = m_3, \qquad \kappa_4 = m_4 - 2, \qquad \kappa_5 = m_5 - 5m_3, \dots
$$
Heisenberg evolution is $O(t) = U^{-t} O U^t$, so $O(t)_{\mu\nu} = e^{i t \omega_{\mu\nu}} O_{\mu\nu}$ with $\omega_{\mu\nu} = E_\mu - E_\nu \pmod{2\pi}$. We denote the circuit ensemble average by $\mathbb{E}[\cdot]$ and the global Haar eigenbasis average ($U = V \operatorname{diag}(e^{-iE_\mu}) V^\dagger$, $V \sim \mathrm{Haar}(U(N))$ independent of $\{E_\mu\}$) by $\mathbb{E}_V[\cdot]$.

Our main findings answer the open questions of PC-001609 as follows (with exact proofs in Secs. 2–5 and converged numerical verification in Sec. 6):

1. **Exact global Haar benchmark (Sec. 2):** For any Hermitian traceless $O$ with fixed moments $\{m_r\}$ and pairwise distinct $\mu_1,\dots,\mu_k$, Weingarten calculus gives $\mathbb{E}_V[O_{\mu_1\mu_2}\cdots O_{\mu_k\mu_1}] = \sum_{\pi \in S_k}\operatorname{Wg}_N(\pi^{-1}\gamma_k)\operatorname{Tr}_\pi(O) = N^{1-k}\kappa_k(O)(1 + O(N^{-2}))$, strictly real and independent of all quasienergy differences $\omega_r = E_{\mu_r}-E_{\mu_{r+1}}$ in any bin average. We derive and verify exact closed-form rational formulas in $(N, m_3, m_4)$ for all 19 distinct $k = 2, 3, 4$ joint correlations and two connected covariances. Notably:
   - Hermiticity enforces $m_r \in \mathbb{R}$, $O_{\mu\nu} = O_{\nu\mu}^*$, real cyclic averages, $m_4 \ge 1 \implies \kappa_4(O) \ge -1$ (with equality iff $O^2 = \mathbb{1}$, e.g. Pauli operators), and exact vanishing of all odd cycles whenever $O$ has symmetric spectrum ($O \sim -O$ unitarily).
   - When $\kappa_4(O) = 0$ ($m_4 = 2$), the leading global Haar 4-cycle does *not* vanish: it drops to $+5 N^{-5}(1 + O(N^{-2}))$.

2. **Breakdown of the fixed-index fourth-moment CUE replacement and exact $t = 1$ theorems for $k = 4$ (Sec. 3):** Liao and Galitski [1, 2] proved $\mathbb{E}[U_{\mathbf{i}\mathbf{j}}U^\dagger_{\mathbf{j}'\mathbf{i}'}] = N^{-1}\delta_{\mathbf{i}\mathbf{i}'}\delta_{\mathbf{j}\mathbf{j}'}$ for all $q$ and asserted the leading CUE fourth moment for *fixed external indices* as $q \to \infty$ (Eq. (4.7b) / (A.8) of [1]). However, when contracted with a local operator $O = o_x \otimes \mathbb{1}_{\setminus x}$ (which sums over $q^{L-1}$ spectator indices), domain-wall and Weingarten-twist terms produce **$L$-independent, $q$-dependent** contributions that exceed global Haar by powers of $q$. Using an exact 2-replica Weingarten transfer matrix, we prove closed-form identities valid for **all $q \ge 2$** and **all** traceless Hermitian single-site $o_x$ with $\varphi(o_x^2) = 1$ (independent of $m_3, m_4, \dots$):
   - $C_1(1) := \mathbb{E}[\varphi(O(1)O)] = 0$, $M_4(1,1,0) := \mathbb{E}[\varphi(O(1)^2 O^2)] = 1$, and $M_4(1,0,0) = M_4(0,1,0) = M_4(1,1,1) = 0$ identically for all circuits and all $q \ge 2$.
   - Whenever the $z = \deg(x)$ gates incident to $x$ reduce to the $z$-star graph (proved rigorously for **every** site of standard $2D$-layer brickwork on any $D$-dimensional cubic lattice with PBC and even side lengths $L_\alpha \ge 4$, hence $z = 2D$; also every bulk site of 1D OBC brickwork $L \ge 3$, every non-seam site of 1D PBC staircase $L \ge 4$, 2D $2\times 2$ OBC, 2D $3\times 3$ OBC center and corners, and 3D $2\times 2\times 2$ OBC):
     $$
     C_2(1) := \mathbb{E}[\varphi(O(1)OO(1)O)] = 1 - \frac{q^2}{q^2 - 1}\left(\frac{q^2}{q^2 + 1}\right)^z = \frac{z - 1}{q^2} - \frac{z^2 - z + 2}{2 q^4} + O(q^{-6}),
     $$
     $$
     \mathbb{E}[C_1(1)^2] = \frac{1}{(q^2 - 1)(q^2 + 1)^z} = q^{-2(z+1)} + O(q^{-2z-4}),
     $$
     $$
     \mathbb{E}[k_4(1)] = C_2(1) - 2\,\mathbb{E}[C_1(1)^2] = \begin{cases} -\dfrac{3}{q^4 - 1}, & z = 1, \\[8pt] \dfrac{z - 1}{q^2} + O(q^{-4}), & z \ge 2. \end{cases}
     $$
     By contrast, globally Haar CUE($N$) gives $C_2^{\mathrm{CUE}}(1) = -(N^2-1)^{-1}$, $\mathbb{E}_{\mathrm{CUE}}[C_1(1)^2] = (N^2-1)^{-1}$, and $\mathbb{E}_{\mathrm{CUE}}[k_4(1)] = -3(N^2-1)^{-1}$. Thus for $z \ge 2$ and $L \ge 3$, $C_2(1)/C_2^{\mathrm{CUE}}(1) \sim -(z-1) q^{2L-2} \to -\infty$ as $q \to \infty$ (and even for $z=1$ and $L \ge 3$, $C_2(1)/C_2^{\mathrm{CUE}}(1) \sim q^{2L-4} \to \infty$).
   - **Exact gate-ordering dependence and non-commuting limits:** For the seam site $x=0$ of the 1D PBC staircase circuit ($U = W_{01}W_{12}\cdots W_{L-1,0}$, any $L \ge 3$, all $q \ge 2$), we prove
     $$
     C_2^{\mathrm{seam}}(1) = \frac{q^4\bigl[1 - (q^2/(q^2+1))^{L-2}\bigr] - q^2 - 1}{(q^2 - 1)(q^2 + 1)^2} = \begin{cases} -2q^{-6} + O(q^{-8}), & L = 3, \\ (L - 3) q^{-4} + O(q^{-6}), & L \ge 4, \end{cases}
     $$
     $$
     \mathbb{E}\bigl[C_1^{\mathrm{seam}}(1)^2\bigr] = \frac{1 + q^2 (q^2 + 1)^{-(L-2)}}{(q^2 - 1)(q^2 + 1)^2}.
     $$
     Notice $\lim_{q\to\infty}\lim_{L\to\infty} q^2 C_2^{\mathrm{seam}}(1) = 1$, whereas $\lim_{L\to\infty}\lim_{q\to\infty} q^2 C_2^{\mathrm{seam}}(1) = 0$.

3. **Exact $k = 3$ non-Haar theorem for 1D OBC edge sites (Sec. 4):** For any 1D OBC chain of length $L \ge 3$, any gate ordering $\sigma$, any $q \ge 2$, and any traceless Hermitian $O = o_0 \otimes \mathbb{1}_{\setminus 0}$ on a degree-1 boundary site ($\varphi(o_0^2) = 1, \varphi(o_0^3) = m_3$), we prove
   $$
   M_3(1, 0) = M_3(1, 1) = 0, \qquad C_1(2) = \frac{1}{q^4 - 1}, \qquad M_3(2, 0) = M_3(2, 1) = M_3(2, 2) = \frac{m_3}{q^4 - 1},
   $$
   where $M_3(t_1, t_2) := \mathbb{E}[\varphi(O(t_1) O(t_2) O)]$. Thus even at $k = 3$, whenever $m_3 \neq 0$, the circuit exhibits an $O(q^{-4})$ dynamical correlation that is $q^{2L-4}\times$ larger than the global Haar scale $O(m_3 N^{-2})$. On bulk $z=2$ sites, our numerics show no $O(q^{-4})$ term in $M_3(2,0)$ or $M_3(2,1)$ (consistent with $O(q^{-6})$ or smaller).

4. **Eigenbasis cyclic averages, quasienergy dependence, and full-ETH scaling (Sec. 5):** Writing $\mathcal{F}_k(\boldsymbol{\omega}) = N^{-1}\mathbb{E}[\sum_{\mathrm{dist}} O_{\mu_1\mu_2}\cdots O_{\mu_k\mu_1}\prod_{r=1}^{k-1}\delta_{2\pi}(\omega_r - \omega_{\mu_r\mu_{r+1}})]$ and $k_k^{\mathrm{ETH}}(\mathbf{t}, 0) = N^{-1}\mathbb{E}[\sum_{\mathrm{dist}} O_{\mu_1\mu_2}\cdots O_{\mu_k\mu_1} e^{i\mathbf{t}\cdot\boldsymbol{\omega}}]$, the ensemble symmetry $U^* \stackrel{d}{=} U$ (plus local unitary absorption turning any single-site Hermitian $o_x$ real diagonal) guarantees $M_k(\mathbf{t}) \in \mathbb{R}$, $k_k^{\mathrm{ETH}}(\mathbf{t}, 0) \in \mathbb{R}$, and $\mathcal{F}_k(\boldsymbol{\omega})^* = \mathcal{F}_k(-\boldsymbol{\omega})$ for every gate ordering $\sigma$, and $\mathcal{F}_k(\boldsymbol{\omega}) \in \mathbb{R}$ whenever $U^\dagger \stackrel{d}{=} U$ up to a lattice symmetry fixing $O$ (including brickwork and 1D PBC staircase for single-site $o_x$). For pairwise distinct labels:
   - **Leading $N^{1-k}$ term:** For single-site $O = o_x$ at fixed $L$ as $q \to \infty$, the *unbinned* cycle average equals $N^{1-k}\kappa_k(O)(1 + o(1))$ (verified for $k=3,4$), matching global Haar when $\kappa_k(O) \neq 0$. All *static* $k=2,3,4$ correlations converge to the exact global Haar formulas as $q \to \infty$ (with $O(q^{-4})$ finite-$q$ shifts clearly resolved at $q=2,3$, e.g. $O_{\mu\mu}^2$ boosted by $+8.0\%$ at $L=6, q=2$ due to the non-vanishing short-time autocorrelation $C_1(t)$ enhancing $F(0)$).
   - **Frequency dependence in quasienergy bins ($\Delta\omega = O(1)$):** For single-site $O = o_x$ on a $z$-star-equivalent site ($z = 2D$ for brickwork, $L_\alpha \ge 4$ even), the 4-cycle acquires a coherent harmonic in $\Omega = \omega_1 + \omega_3 = E_{\mu_1} - E_{\mu_2} + E_{\mu_3} - E_{\mu_4} \pmod{2\pi}$:
     $$
     N^{3}\,\overline{O_{\mu_1\mu_2} O_{\mu_2\mu_3} O_{\mu_3\mu_4} O_{\mu_4\mu_1}}(\Omega) = \kappa_4(O) + \frac{2(z - 1)}{q^2}\cos\Omega + O(q^{-4})
     $$
     (more precisely, the $\cos\Omega$ amplitude of $\frac{N(N-1)(N-2)(N-3)}{N}\overline{\cdots}(\Omega)$ is $2 C_2(1) + O(q^{-2(z+1)}, q^{-4}/N)$, because the collision terms satisfy `1d(1) ≈ 4 C_2(1)/N` and `ac(1) ≈ E[C_1(1)^2] + C_2(1)/N`, matching the exact $1 + 6/N$ factor between $N^4$ and $N(N-1)(N-2)(N-3)$!).
   - **When $\kappa_4(O) = 0$ ($m_4 = 2$):** The constant $N^{-3}$ term vanishes, so the **$O(q^{-2} N^{-3})\cos\Omega$ harmonic IS the leading nonzero binned 4-cycle** — parametrically $q^{2L-2}\times$ larger than global Haar's $+5 N^{-5}$ (at $L=3, q=4, N=64$, the binned amplitude $2 C_2(1) = 0.1103$ is $90.0\times$ exact Haar's $N^3\mathbb{E}_V[O_{01}O_{12}O_{23}O_{30}] = 1.225\times 10^{-3}$, and $k_4^{\mathrm{ETH}}(1) = +0.0494 \pm 0.0016$ is $40.3\times$; at $L=4, q=4, N=256$, $2 C_2(1) = 0.1103$ is $1445\times$ exact Haar's $7.631\times 10^{-5}$, and measured $k_4^{\mathrm{ETH}}(1) = +0.0554 \pm 0.0081$ is $726\times$; binned $\Omega$ fit gives $+0.0544 \pm 0.0010$ vs CUE $-0.0030 \pm 0.0009$ at $L=3, q=4$!).
   - **For $k = 3$ on a 1D OBC edge site ($L \ge 3, m_3 \neq 0$):** The 3-cycle exhibits a non-Haar $O(q^{-4} N^{-2})$ harmonic $2 m_3 q^{-4}[\cos(2\omega_1) + \cos(2\omega_2) + \cos(2\omega_1+2\omega_2) + \cos(2\omega_1+\omega_2) + \cos(\omega_1+2\omega_2) + \cos(\omega_1-\omega_2)] + O(q^{-6})$ (measured in exact bins of $\Omega_3 = 2\omega_1+\omega_2$ at $> 6\sigma$ for $L=3, q=3, 4$, while bulk $z=2$ and CUE controls are zero).
   - **Answer on full-ETH $N^{1-k}$ scaling:** Yes, the $N^{1-k}$ scaling of cyclic matrix-element averages *does* govern the higher-time free cumulants $k_k(t)$ through the Fourier transform $k_k^{\mathrm{ETH}}(\mathbf{t}, 0)$ (for example, $k_4^{\mathrm{ETH}}(1,0,1,0) \to C_2(1) \sim (z-1)/q^2$ as $q\to\infty$, and $k_3^{\mathrm{ETH}}(2,1,0) \to m_3/q^4$ for a 1D OBC edge site) — **even though** the free cumulant $k_4(1) \sim (z-1)/q^2$ itself does *not* scale as $N^{-2}$ and is *missed* by both the quadratic SUSY sigma model of [2] and the fixed-index large-$q$ fourth-moment replacement of [1].
   - **Non-cyclic correlations beyond $1/N$:** The exact same mechanism enhances the 3-eigenstate 1-diagonal correlation $O_{\mu\mu}O_{\mu\nu}O_{\nu\rho}O_{\rho\mu}$ by $C_2(1) N^{-3}\cos\omega_{\nu\rho}$ (giving `1d(1) ≈ 4 C_2(1)/N`), and enhances the disconnected 2-pair correlation $|O_{\mu\nu}|^2|O_{\rho\sigma}|^2$ (and $|O_{\mu\nu}|^2|O_{\mu\rho}|^2$) by the Fourier mode $4\mathbb{E}[C_1(1)^2] N^{-2}\cos\omega_{\mu\nu}\cos\omega_{\rho\sigma} \sim 4 q^{-2(z+1)} N^{-2}\cos\omega_{\mu\nu}\cos\omega_{\rho\sigma}$ (vs global Haar's $4 N^{-4}$), dominating `ac(1)` for $L > z + 1$ (confirmed at $L=6, q=2$: measured `ac(1) = +0.0137`, prediction $\mathbb{E}[C_1(1)^2] + C_2(1)/N = 0.0133 + 0.0023 = 0.0156$).
   - **Beyond single-site operators:** For a bilocal sum $O = (o_x + o_y)/\sqrt{2}$ with $|x - y| > v_B$ (e.g. $L=6$ PBC brickwork, $x=0, y=3$), $C_2(1) = \frac{1}{2} + \frac{1}{2}C_2^{\mathrm{1\text{-}site}}(1) = O(1)$ (measured $+0.5684 \pm 0.0083$ vs exact $0.5733$ at $q=2$), yielding an **$O(1)$** (non-vanishing as $q \to \infty$) frequency peak in $N^3 F^{(4)}(\boldsymbol{\omega})$, recovering the butterfly-front mechanism of Chan–De Luca–Chalker [3]. For a connected two-site operator $O = o_0 \otimes o_1$ on $L=4$ PBC brickwork, $C_2(1)$ drops to $O(q^{-4})$ (measured $+0.0008 \pm 0.0033$ at $q=3$).

---

## 2. Exact Globally Haar Eigenbasis Benchmark ($k = 2, 3, 4$)

Let $U = V \operatorname{diag}(e^{-iE_\mu}) V^\dagger$ with $V \sim \mathrm{Haar}(U(N))$ independent of $\{E_\mu\}$, and let $O = O^\dagger$ be traceless with $\varphi(O^2) = 1$, $m_r = \varphi(O^r) \in \mathbb{R}$. By Weingarten calculus [4] (see also [5, 6] for free-cumulant formulations of global rotational invariance):
$$
\mathbb{E}_V\left[\prod_{r=1}^k O_{\mu_r \nu_r}\right]
= \sum_{\pi, \sigma \in S_k} \operatorname{Wg}_N(\pi^{-1}\sigma)\,\operatorname{Tr}_\pi(O) \prod_{r=1}^k \delta_{\nu_r, \mu_{\sigma(r)}},
$$
where $\operatorname{Tr}_\pi(O) = \prod_{c \in \mathrm{Cyc}(\pi)} \operatorname{Tr}(O^{|c|})$.

**Proposition 1 (General $k$-cycle).** For pairwise distinct $\mu_1,\dots,\mu_k$ and $\nu_r = \mu_{r+1}$ ($\mu_{k+1} = \mu_1$), only $\sigma = \gamma_k = (1\;2\;\cdots\;k)$ survives:
$$
\mathbb{E}_V\bigl[O_{\mu_1\mu_2}\cdots O_{\mu_k\mu_1}\bigr]
= \sum_{\pi \in S_k} \operatorname{Wg}_N(\pi^{-1}\gamma_k)\,\operatorname{Tr}_\pi(O)
= \frac{\kappa_k(O)}{N^{k-1}}\bigl(1 + O(N^{-2})\bigr).
$$
*Proof.* Since $\operatorname{Wg}_N(\tau) = \mathrm{Moeb}(\tau)\, N^{-k - |\tau|}(1 + O(N^{-2}))$ with Cayley length $|\tau| = k - \#(\tau)$ and $\operatorname{Tr}_\pi(O) = N^{\#(\pi)}\varphi_\pi(O)$, the exponent of $N$ is $\#(\pi) + \#(\pi^{-1}\gamma_k) - 2k = -|\pi| - |\pi^{-1}\gamma_k|$. By the triangle inequality $|\pi| + |\pi^{-1}\gamma_k| \ge |\gamma_k| = k - 1$, with equality iff $\pi$ lies on the geodesic $NC(k)$ of non-crossing partitions and $\tau = \pi^{-1}\gamma_k$ is its Kreweras complement $K(\pi)$. Since $\mathrm{Moeb}(K(\pi))$ is the Möbius function on $NC(k)$ and subleading corrections to $\operatorname{Wg}_N$ enter at relative order $N^{-2}$, summing over $\pi \in NC(k)$ yields $\kappa_k(O) N^{1-k}(1 + O(N^{-2}))$. $\square$

**Exact $S_2, S_3, S_4$ closed forms (verified symbolically in `compute_all.py` via exact Weingarten inverse checks):**

| Correlation (distinct labels $0,1,2,3$) | Exact global Haar expression | Leading large-$N$ expansion |
|---|---|---|
| $\mathbb{E}_V[\|O_{01}\|^2]$ | $\dfrac{N}{N^2-1}$ | $N^{-1} + N^{-3}$ |
| $\mathbb{E}_V[O_{00}^2]$ | $\dfrac{1}{N+1}$ | $N^{-1} - N^{-2}$ |
| $\mathbb{E}_V[O_{00}O_{11}]$ | $-\dfrac{1}{N^2-1}$ | $-N^{-2} - N^{-4}$ |
| $\mathbb{E}_V[O_{01}O_{12}O_{20}]$ | $\dfrac{N^2 m_3}{(N^2-1)(N^2-4)}$ | $m_3 N^{-2} + 5m_3 N^{-4}$ |
| $\mathbb{E}_V[O_{00}\|O_{01}\|^2]$ | $\dfrac{N m_3}{(N^2-1)(N+2)}$ | $m_3 N^{-2} - 2m_3 N^{-3}$ |
| $\mathbb{E}_V[O_{00}^3]$ | $\dfrac{2 m_3}{(N+1)(N+2)}$ | $2m_3 N^{-2} - 6m_3 N^{-3}$ |
| $\mathbb{E}_V[O_{00}\|O_{12}\|^2]$ | $-\dfrac{2N m_3}{(N^2-1)(N^2-4)}$ | $-2m_3 N^{-3} - 10m_3 N^{-5}$ |
| $\mathbb{E}_V[O_{01}O_{12}O_{23}O_{30}]$ | $\dfrac{N[(N^2+1)m_4 - 2N^2 + 3]}{(N^2-1)(N^2-4)(N^2-9)}$ | $(m_4-2)N^{-3} + (15m_4-25)N^{-5}$ |
| $\mathbb{E}_V[\|O_{01}\|^4]$ | $\dfrac{2[N^2 + (m_4+3)N + m_4 + 3]}{(N^2-1)(N+2)(N+3)}$ | $2N^{-2} + 2(m_4-2)N^{-3}$ |
| $\mathbb{E}_V[O_{00}^4]$ | $\dfrac{3(N + 2m_4)}{(N+1)(N+2)(N+3)}$ | $3N^{-2} + (6m_4-18)N^{-3}$ |
| $\mathbb{E}_V[\|O_{01}\|^2\|O_{02}\|^2]$ | $\dfrac{N^2 + (m_4+3)N + m_4 + 3}{(N^2-1)(N+2)(N+3)}$ | $N^{-2} + (m_4-2)N^{-3}$ |
| $\mathbb{E}_V[\|O_{01}\|^2\|O_{23}\|^2]$ | $\dfrac{N^4 - (4m_4+6)N^2 + 6m_4 + 18}{(N^2-1)(N^2-4)(N^2-9)}$ | $N^{-2} + (8-4m_4)N^{-4}$ |
| $\operatorname{Cov}_V(\|O_{01}\|^2, \|O_{23}\|^2)$ | $-\dfrac{2[(2m_4-3)N^4 - (5m_4-6)N^2 + 3m_4 + 9]}{(N^2-1)^2(N^2-4)(N^2-9)}$ | $(6-4m_4)N^{-4}$ |
| $\mathbb{E}_V[O_{00}O_{11}\|O_{01}\|^2]$ | $\dfrac{(m_4-3)N - m_4 - 3}{(N^2-1)(N+2)(N+3)}$ | $(m_4-3)N^{-3} + (12-6m_4)N^{-4}$ |
| $\mathbb{E}_V[O_{00}^2\|O_{01}\|^2]$ | $\dfrac{N(N+2m_4)}{(N^2-1)(N+2)(N+3)}$ | $N^{-2} + (2m_4-5)N^{-3}$ |
| $\mathbb{E}_V[O_{00}^2 O_{11}^2]$ | $\dfrac{N^2 + 3N - 4m_4 + 6}{(N^2-1)(N+2)(N+3)}$ | $N^{-2} - 2N^{-3} + (11-4m_4)N^{-4}$ |
| $\operatorname{Cov}_V(O_{00}^2, O_{11}^2)$ | $-\dfrac{4[(m_4-2)N + m_4 - 3]}{(N-1)(N+1)^2(N+2)(N+3)}$ | $(8-4m_4)N^{-4}$ |
| $\mathbb{E}_V[O_{00}^2\|O_{12}\|^2]$ | $\dfrac{N^3 + 2N^2 - 4m_4 N - 2m_4 - 6}{(N^2-1)(N^2-4)(N+3)}$ | $N^{-2} - N^{-3} + (8-4m_4)N^{-4}$ |
| $\mathbb{E}_V[O_{00}O_{01}O_{12}O_{20}]$ | $\dfrac{(N^2+1)m_4 - 2N^2 + 3}{(N^2-1)(N^2-4)(N+3)}$ | $(m_4-2)N^{-3} + (6-3m_4)N^{-4}$ |
| $\mathbb{E}_V[O_{00}O_{11}O_{22}O_{33}]$ | $\dfrac{3(N^2 - 10m_4 + 6)}{(N^2-1)(N^2-4)(N^2-9)}$ | $3N^{-4}$ |
| $\mathbb{E}_V[O_{00}O_{11}\|O_{23}\|^2]$ | $-\dfrac{N(N^2 - 10m_4 + 6)}{(N^2-1)(N^2-4)(N^2-9)}$ | $-N^{-3}$ |

*(Every rational expression above matches the exact symbolic output in `data.json["haar_exact_formulas"]`; notice the typo-free special case $m_4 = 2 \implies \mathbb{E}_V[O_{01}O_{12}O_{23}O_{30}] = \frac{5N}{(N^2-1)(N^2-4)(N^2-9)} \sim +5N^{-5}$.)*

Because $V$ and $\{E_\mu\}$ are independent for global Haar, every conditional bin average equals the constant $\mathbb{E}_V[\cdots]$ with zero frequency dependence. In the time domain for CUE($N$), $C_1^{\mathrm{CUE}}(t) = 0$, $C_2^{\mathrm{CUE}}(t) = -(N^2-1)^{-1}$, and $\mathbb{E}_{\mathrm{CUE}}[C_1(t)^2] = (N^2-1)^{-1}$ for $t = 1$.

---

## 3. Exact 2-Replica Weingarten Theorems for $t = 1$ ($k = 4$)

### 3.1. Exact 2-replica transfer matrix

For a single period $U = W_{e_{|E|}} \cdots W_{e_1}$ and any single-site traceless Hermitian operator $O = o_x \otimes \mathbb{1}_{\setminus x}$ with $q^{-1}\operatorname{tr}(o_x^2) = 1$, both $C_2(1) = N^{-1}\mathbb{E}\operatorname{Tr}[O(1)OO(1)O]$ and $\mathbb{E}[C_1(1)^2] = N^{-2}\mathbb{E}[(\operatorname{Tr}(O(1)O))^2]$ involve only two copies of each gate $w_e$ and two of $w_e^*$. On each site $i \in V$, let $|e\rangle_i = \sum_{a,b=1}^q |a,b;a,b\rangle$ and $|s\rangle_i = \sum_{a,b=1}^q |a,b;b,a\rangle$ be the identity and swap permutation states in the 2-replica space, with Gram matrix
$$
G_1 = \begin{pmatrix} \langle e|e\rangle & \langle e|s\rangle \\ \langle s|e\rangle & \langle s|s\rangle \end{pmatrix} = \begin{pmatrix} q^2 & q \\ q & q^2 \end{pmatrix}.
$$
Each Haar two-qudit gate acts as the exact operator
$$
\mathcal{W}_e := \mathbb{E}\bigl[W_e^{\otimes 2} \otimes (W_e^*)^{\otimes 2}\bigr] = \sum_{\pi,\sigma \in \{e,s\}} \operatorname{Wg}_{q^2}(\pi^{-1}\sigma)\, |\pi,\pi\rangle_e\langle\sigma,\sigma|_e,
\qquad
\operatorname{Wg}_{q^2} = \frac{1}{q^4 - 1}\begin{pmatrix} 1 & -q^{-2} \\ -q^{-2} & 1 \end{pmatrix}.
$$
It satisfies the exact unitarity/unitality identities
$$
\mathcal{W}_e |e,e\rangle_e = |e,e\rangle_e, \qquad \langle e,e|_e \mathcal{W}_e = \langle e,e|_e, \qquad \mathcal{W}_e |s,s\rangle_e = |s,s\rangle_e, \qquad \langle s,s|_e \mathcal{W}_e = \langle s,s|_e.
\tag{1}
$$
In terms of the index contractions
$$
C_2(1) = N^{-1}\sum U^*_{i'_1 j'_1} O_{i'_1 i_2} U_{i_2 j_2} O_{j_2 j'_2} U^*_{i'_2 j'_2} O_{i'_2 i_1} U_{i_1 j_1} O_{j_1 j'_1},
$$
$$
\mathbb{E}[C_1(1)^2] = N^{-2}\sum U^*_{i'_1 j'_1} O_{i'_1 i_1} U_{i_1 j_1} O_{j_1 j'_1} U^*_{i'_2 j'_2} O_{i'_2 i_2} U_{i_2 j_2} O_{j_2 j'_2},
$$
the operator insertions at site $x$ satisfy $\langle \pi | O_R \rangle_x = q\,\delta_{\pi, s}$ (both observables), $\langle O_L^{(C_2)} | \pi \rangle_x = q\,\delta_{\pi, e}$, and $\langle O_L^{(C_1^2)} | \pi \rangle_x = q\,\delta_{\pi, s}$, using $\operatorname{tr}(o_x) = 0$ and $\operatorname{tr}(o_x^2) = q$ (no higher moments $m_3, m_4, \dots$ enter!). On every spectator site $i \neq x$, the right vector is $|e\rangle_i$, and the left bra is $\langle s|_i$ for $C_2(1)$ and $\langle e|_i$ for $\mathbb{E}[C_1(1)^2]$.

Thus:
$$
C_2(1) = q^{-L} \langle O_L^{(C_2)}, \mathbf{s}_{\setminus x} | \mathcal{W}_{e_{|E|}} \cdots \mathcal{W}_{e_1} | O_R, \mathbf{e}_{\setminus x} \rangle,
\qquad
\mathbb{E}[C_1(1)^2] = q^{-2L} \langle O_L^{(C_1^2)}, \mathbf{e}_{\setminus x} | \mathcal{W}_{e_{|E|}} \cdots \mathcal{W}_{e_1} | O_R, \mathbf{e}_{\setminus x} \rangle.
\tag{2}
$$
Moreover, since $\mathbb{E}[U_{\mathbf{i}\mathbf{j}}U^\dagger_{\mathbf{j}'\mathbf{i}'}] = N^{-1}\delta_{\mathbf{i}\mathbf{i}'}\delta_{\mathbf{j}\mathbf{j}'}$ holds identically for all $q \ge 2$ [1, 2], for any operator $A$ with $\varphi(A) = 0$ we have $\mathbb{E}[\varphi(U^\dagger A U B)] = 0$. Writing $O^2 = \mathbb{1} + (O^2 - \mathbb{1})$ immediately yields the exact identities (for all circuits and all $q \ge 2$):
$$
C_1(1) = 0, \qquad M_4(1,1,0) = \mathbb{E}[\varphi(O(1)^2 O^2)] = 1, \qquad M_4(1,0,0) = M_4(0,1,0) = M_4(1,1,1) = 0.
\tag{3}
$$

### 3.2. Theorem 1 ($z$-star closed forms for all $D \ge 1$ and $q \ge 2$)

**Theorem 1.** Let $x \in V$ have degree $z = \deg(x) \ge 1$, with incident gates $e_1 = (x, y_1), \dots, e_z = (x, y_z)$ ordered from earliest to latest in $U$. Suppose that every gate $g \in E$ not incident to $x$ eliminates from Eq. (2) via Eq. (1) — in particular, this holds whenever:
- (a) $x$ is the center of a $z$-star tree (including $L=2$, and any degree-1 endpoint of a 1D OBC chain), OR
- (b) the circuit is standard $2D$-layer brickwork on a $D$-dimensional cubic lattice with PBC and even side lengths $L_\alpha \ge 4$ (where $z = 2D$, for *every* site $x$), OR
- (c) the circuit is 1D OBC brickwork ($L \ge 3$, bulk $z = 2$), 1D PBC staircase ($L \ge 4$, any non-seam site $x \neq 0$, $z = 2$), 2D $2\times 2$ OBC ($z = 2$), 2D $3\times 3$ OBC center ($z = 4$) or corner ($z = 2$), or 3D $2\times 2\times 2$ OBC ($z = 3$).

Then, for **all** $q \ge 2$ and **all** traceless Hermitian $o_x$ with $q^{-1}\operatorname{tr}(o_x^2) = 1$,
$$
C_2(1) = 1 - \frac{q^2}{q^2 - 1}\left(\frac{q^2}{q^2 + 1}\right)^z
= 1 - \left(\frac{q^2}{q^2+1}\right)^{z-1} - \frac{q^{2z-2}}{(q^2-1)(q^2+1)^z}
= \frac{z - 1}{q^2} - \frac{z^2 - z + 2}{2q^4} + O(q^{-6}),
\tag{4}
$$
$$
\mathbb{E}[C_1(1)^2] = \frac{1}{(q^2 - 1)(q^2 + 1)^z} = q^{-2(z+1)} + O(q^{-2z-4}),
\tag{5}
$$
$$
\mathbb{E}[k_4(1)] = C_2(1) - 2\,\mathbb{E}[C_1(1)^2] = 1 - \frac{q^2 + 2 q^{-2z}}{q^2 - 1}\left(\frac{q^2}{q^2 + 1}\right)^z.
\tag{6}
$$

*Proof.* **Part I (Reduction of $2D$-layer brickwork to the $2D$-star).** Write $U = U^{(D)}\cdots U^{(1)}$ with $U^{(\alpha)} = U^{(\alpha)}_{\mathrm{odd}} U^{(\alpha)}_{\mathrm{even}}$ pairing $(n, n+e_\alpha)$ for even/odd $n_\alpha$ respectively. Relabeling axes/parity so $x = (0,\dots,0)$ (even in every coordinate), the $2D$ gates incident to $x$ are $(x, x+e_\alpha) \in U^{(\alpha)}_{\mathrm{even}}$ and $(x, x-e_\alpha) \in U^{(\alpha)}_{\mathrm{odd}}$. We check by induction on $\alpha = 1,\dots,D$ that after $U^{(\alpha-1)}\cdots U^{(1)}$ acts on $|O_R, \mathbf{e}_{\setminus x}\rangle$, only vertices with $n_\beta = 0$ for all $\beta \ge \alpha$ can deviate from $|e\rangle$, and symmetrically, applying $\langle O_L, \mathbf{s}_{\setminus x}| U^{(D)}\cdots U^{(\alpha+1)}$ only allows vertices with $n_\beta = 0$ for all $\beta \le \alpha$ to deviate from $\langle s|$ (or $\langle e|$ for $C_1^2$). Within layer $\alpha$, every gate outside the line $\{n_\beta = 0 \;\forall \beta \neq \alpha\}$ sees $|e,e\rangle$ on the right and drops out by $\mathcal{W}_g|e,e\rangle = |e,e\rangle$. On that line, the gate $(x-e_\alpha, x-2e_\alpha) \in U^{(\alpha)}_{\mathrm{even}}$ sees $|e,e\rangle$ on the right and drops out; and once $L_\alpha \ge 4$ (so $x+2e_\alpha \neq x-e_\alpha$), the gate $(x+e_\alpha, x+2e_\alpha) \in U^{(\alpha)}_{\mathrm{odd}}$ pairs $x+e_\alpha$ with $x+2e_\alpha$, whose $\alpha$-coordinate is $2 \notin \{0, -1, +1\}$ (for $L_\alpha \ge 4$ even), so $x+2e_\alpha$ is never coupled to $x$ in layers $\beta > \alpha$ and keeps $\langle s|$ (or $\langle e|$) on the left; hence $(x+e_\alpha, x+2e_\alpha)$ drops out by $\langle s,s|\mathcal{W}_g = \langle s,s|$ (and similarly for $\langle e,e|$). All remaining gates along the line at distance $\ge 2$ from $x$ never touch $x$ in any layer and cancel from left to right. (For OBC with $L_\alpha \ge 3$ and $x$ in the bulk, the same cancellation works even at $L_\alpha = 3$ since the boundary stops wrap-around.) Only the $z = 2D$ gates incident to $x$ remain, and each neighbor $y_j$ carries $|e\rangle$ on the right and $\langle s|$ (resp. $\langle e|$) on the left, giving the exact $z$-star. (The same check verifies 1D PBC staircase non-seam $x \neq 0$, 2D $2\times 2$ OBC, 2D $3\times 3$ OBC center/corners, and 3D $2\times 2\times 2$ OBC.)

**Part II (Exact evaluation of the $z$-star).** Define the 2-component vector $f_j(t) = \langle t | v_j \rangle_x$ ($t \in \{e, s\}$) on site $x$ after applying $e_j, \dots, e_1$, with $f_0 = (0, q)^T$ (since $\langle t | O_R\rangle = q\,\delta_{t,s}$). Applying $\mathcal{W}_{(x, y_j)}$ and contracting the leaf $y_j$ with $\langle s|_{y_j}$ (for $C_2(1)$) maps $f_{j-1} \mapsto f_j = T f_{j-1}$, where
$$
T_{t, \sigma} = \sum_{\pi \in \{e,s\}} (G_1)_{t,\pi}\,(G_1)_{s,\pi}\,\operatorname{Wg}_{q^2}(\pi^{-1}\sigma)\,(G_1)_{\sigma, e},
\qquad
T = \begin{pmatrix} \dfrac{q^3}{q^2+1} & \dfrac{q^2}{q^2+1} \\[8pt] 0 & q \end{pmatrix}.
$$
Let $p := \frac{q^2}{q^2+1}$, so $1 - p = \frac{1}{q^2+1}$. By induction on $z \ge 1$, the $(0,1)$ entry of $T^z$ is
$$
\sum_{j=0}^{z-1} \left(\frac{q^3}{q^2+1}\right)^j \frac{q^2}{q^2+1}\, q^{z-1-j}
= \frac{q^{z+1}}{q^2+1}\sum_{j=0}^{z-1} p^j
= q^{z+1}(1 - p^z),
$$
so the upper-triangular matrix power is
$$
T^z = q^z \begin{pmatrix} p^z & q(1 - p^z) \\ 0 & 1 \end{pmatrix}
\quad\Longrightarrow\quad
T^z f_0 = q^{z+1} \begin{pmatrix} q(1 - p^z) \\ 1 \end{pmatrix}.
$$
(For $z = 1$, $T\binom{0}{q} = \binom{q^3/(q^2+1)}{q^2} = q^2\binom{q(1-p)}{1}$.)
Now contract with $\langle O_L^{(C_2)} | = (q, 0) G_1^{-T} = \frac{1}{q^2 - 1}(q, -1)$ (since $G_1^{-1} = \frac{1}{q^2(q^2-1)}\binom{q^2\;\;-q}{-q\;\;q^2}$) and divide by $q^{z+1}$:
$$
C_2(1) = \frac{1}{q^{z+1}} \cdot \frac{1}{q^2-1}(q, -1)\cdot q^{z+1}\begin{pmatrix} q(1-p^z) \\ 1 \end{pmatrix}
= \frac{q^2(1 - p^z) - 1}{q^2 - 1} = 1 - \frac{q^2}{q^2 - 1}\left(\frac{q^2}{q^2 + 1}\right)^z.
$$
Expanding $1 - (1-x)^{-1}(1+x)^{-z}$ in $x = q^{-2}$ gives $(z-1)x - \frac{1}{2}(z^2 - z + 2)x^2 + O(x^3)$, yielding Eq. (4).

For $\mathbb{E}[C_1(1)^2]$, replacing $\langle s|_{y_j}$ by $\langle e|_{y_j}$ yields the lower-triangular matrix
$$
(T_1)_{t,\sigma} = \sum_{\pi \in \{e,s\}} (G_1)_{t,\pi}\,(G_1)_{e,\pi}\,\operatorname{Wg}_{q^2}(\pi^{-1}\sigma)\,(G_1)_{\sigma, e},
\qquad
T_1 = \begin{pmatrix} q^2 & 0 \\ \dfrac{q^3}{q^2+1} & \dfrac{q^2}{q^2+1} \end{pmatrix}.
$$
Hence $T_1^z f_0 = \binom{0}{q^{2z+1}(q^2+1)^{-z}}$. Contracting with $\langle O_L^{(C_1^2)} | = (0, q) G_1^{-T} = \frac{1}{q^2-1}(-1, q)$ and dividing by $q^{2(z+1)}$ gives
$$
\mathbb{E}[C_1(1)^2] = \frac{1}{q^{2z+2}}\cdot \frac{q}{q^2-1}\cdot \frac{q^{2z+1}}{(q^2+1)^z} = \frac{1}{(q^2-1)(q^2+1)^z}. \qquad \square
$$

**Physical interpretation:** Writing $X$ for the operator obtained by evolving $O$ under all gates except the final gate $W_{e_1}$ touching $x$ (in $U^\dagger(\cdot)U$ order), each earlier gate $e_j$ ($j = 2, \dots, z$) transfers a fraction $(q^2+1)^{-1}$ of the remaining weight off site $x$ onto its partner $y_j$, where it commutes with $W_{e_1}$ and $O$ and contributes positively $+1$ to $C_2(1)$ (unlike global Haar, where destructive interference yields $-(N^2-1)^{-1}$). The remaining fraction $p^{z-1} = (q^2/(q^2+1))^{z-1}$ still touches $x$ when $W_{e_1}$ acts, producing the negative Weingarten remainder $-q^{2z-2}/[(q^2-1)(q^2+1)^z]$.

### 3.3. Theorem 2 (Exact gate-ordering dependence: 1D PBC staircase seam)

For the 1D PBC staircase circuit $U = W_{01} W_{12} \cdots W_{L-2,L-1} W_{L-1,0}$ ($L \ge 3$) and $O = o_0 \otimes \mathbb{1}_{\setminus 0}$ at the seam site $x = 0$, the escaping branch from the first-acting gate $W_{01}$ must traverse the chain $W_{12}, \dots, W_{L-2,L-1}$ before meeting the last-acting gate $W_{L-1,0}$. Letting $m := L - 2 \ge 1$ and representing the coefficient vector on site $k$ in the $\{|e\rangle, |s\rangle\}$ basis, each intermediate gate $W_{k,k+1}$ ($k = 1, \dots, L-2$) followed by contracting $\langle s|_k$ acts as the coefficient transfer matrix
$$
M_{\mathrm{step}} = \begin{pmatrix} q & \dfrac{q^2}{q^2+1} \\[6pt] 0 & \dfrac{q^3}{q^2+1} \end{pmatrix},
\qquad
M_{\mathrm{step}}^m = q^m \begin{pmatrix} 1 & q(1 - p^m) \\ 0 & p^m \end{pmatrix},
$$
and for $\mathbb{E}[C_1(1)^2]$ (contracting $\langle e|_k$),
$$
M_{1,\mathrm{step}} = \begin{pmatrix} q^2 & \dfrac{q^3}{q^2+1} \\[6pt] 0 & \dfrac{q^2}{q^2+1} \end{pmatrix}.
$$
After gate $W_{01}$ acts on $|O_R\rangle_0 |e\rangle_1$, the state is $\sum_{\pi_1} w_1(\pi_1)|\pi_1\rangle_0 |\pi_1\rangle_1$ with $w_1(\pi_1) = \operatorname{Wg}_{q^2}(\pi_1^{-1} s)\, q^2$. Propagating site $1 \to L-1$ by $M_{\mathrm{step}}^m$ and closing with gate $W_{L-1,0}$ and $\langle O_L, s_{L-1}|$ yields the exact closed forms (verified symbolically and against the full $2^L$ transfer matrix to $< 10^{-16}$ for $L = 3, \dots, 7$ in `data.json`):
$$
C_2^{\mathrm{seam}}(1) = \frac{q^4\bigl[1 - \bigl(\tfrac{q^2}{q^2+1}\bigr)^{L-2}\bigr] - q^2 - 1}{(q^2 - 1)(q^2 + 1)^2}
= \begin{cases} -\dfrac{2q^2 + 1}{(q^2-1)(q^2+1)^3} \sim -2q^{-6}, & L = 3, \\[8pt] \dfrac{L - 3}{q^4} - \dfrac{(L-2)(L+1)}{2 q^6} + O(q^{-8}), & L \ge 4, \end{cases}
\tag{7}
$$
$$
\mathbb{E}\bigl[C_1^{\mathrm{seam}}(1)^2\bigr] = \frac{1 + q^2 (q^2 + 1)^{-(L-2)}}{(q^2 - 1)(q^2 + 1)^2}.
\tag{8}
$$
Two striking consequences follow: (i) at fixed $L \ge 4$, $C_2(1)$ changes scaling from $(L-3)q^{-4}$ at the seam ($x=0$) to $q^{-2}$ at all non-seam sites ($x \neq 0$), showing genuine dependence on gate ordering $\sigma$ (which leaves $R_2(\omega)$ and $C_{nn'm'm}(\omega)$ completely invariant [1, 2]); (ii) the limits $L \to \infty$ and $q \to \infty$ do not commute: $\lim_{q\to\infty}\lim_{L\to\infty} q^2 C_2^{\mathrm{seam}}(1) = 1$, whereas $\lim_{L\to\infty}\lim_{q\to\infty} q^2 C_2^{\mathrm{seam}}(1) = 0$.

*(We also note a finite-size 3-cycle case: for 2D $3\times 3$ PBC with $L_\alpha = 3$, the 3-cycle blocks two of the three branches at $x=0$, giving $C_2(1) \sim q^{-2}$ and $\mathbb{E}[C_1(1)^2] \sim 4 q^{-10}$ as checked numerically in `data.json`.)*

---

## 4. Exact $k = 3$ Theorem for 1D OBC Edge Sites ($L \ge 3$)

**Theorem 3.** Let $\mathcal{L}$ be a 1D chain of length $L \ge 3$ with OBC and *any* nearest-neighbor gate ordering $\sigma$, and let $O = o_0 \otimes \mathbb{1}_{\setminus 0}$ act on the degree-1 boundary site $x = 0$ with $\varphi(o_0)=0, \varphi(o_0^2)=1, \varphi(o_0^3)=m_3$. For **all** $q \ge 2$:
$$
M_3(1, 0) = M_3(1, 1) = 0, \qquad
C_1(2) = \frac{1}{q^4 - 1}, \qquad
M_3(2, 0) = M_3(2, 1) = M_3(2, 2) = \frac{m_3}{q^4 - 1}.
\tag{9}
$$
*Proof.* Site $0$ is touched only by $W_{01}$. Write $U = U_R W_{01} U_L$, where $U_L$ and $U_R$ are products of independent gates strictly on $\{1, \dots, L-1\}$ and hence commute with $O = o_0 \otimes \mathbb{1}_{\setminus 0}$. Conjugating all traces by $U_L$ (leaving the trace invariant) replaces $O \mapsto O$, $O(1) \mapsto \widetilde{O}(1) := W_{01}^\dagger (o_0 \otimes \mathbb{1}_1) W_{01}$ (supported strictly on $\{0,1\}$), and $O(2) \mapsto \widetilde{O}(2) := W_{01}^\dagger V^\dagger \widetilde{O}(1) V W_{01}$, where $V := U_L U_R$ acts on $\{1, \dots, L-1\}$ and contains $W_{12}$ exactly once. Since $W_{12}$ is the only gate in $V$ touching site $1$, write $V = V_A W_{12} V_B$ with $V_A, V_B$ supported strictly on $\{2, \dots, L-1\}$ and independent of $W_{01}, W_{12}$. Then $V_A$ commutes with $\widetilde{O}(1)$ and cancels in $V^\dagger \widetilde{O}(1) V = V_B^\dagger W_{12}^\dagger \widetilde{O}(1) W_{12} V_B$.

First, $M_3(1,0) = \mathbb{E}[\varphi(\widetilde{O}(1)O^2)] = 0$ and $M_3(1,1) = \mathbb{E}[\varphi(\widetilde{O}(1)^2 O)] = 0$ because $\mathbb{E}_{w_{01}}[w_{01}^\dagger X w_{01}] = q^{-2}\operatorname{Tr}(X)\mathbb{1}$ and $\operatorname{tr}(o_0) = 0$ (and $\mathbb{E}_{w_{01}}[w_{01}^\dagger(o_0^2 \otimes \mathbb{1}_1)w_{01}] = \mathbb{1}$).

Second, in $C_1(2) = \mathbb{E}[\varphi(\widetilde{O}(2)O)]$, $M_3(2,0) = \mathbb{E}[\varphi(\widetilde{O}(2)O^2)]$, and $M_3(2,1) = \mathbb{E}[\varphi(\widetilde{O}(2)\widetilde{O}(1)O)]$, the gate $W_{12}$ appears only inside $\widetilde{O}(2)$. Averaging over $W_{12} \sim \mathrm{Haar}(U(q^2))$ yields $\mathbb{E}_{W_{12}}[W_{12}^\dagger \widetilde{O}(1) W_{12}] = B_0 \otimes \mathbb{1}_{\ge 1}$, where $B_0 := q^{-1}\operatorname{Tr}_1[w_{01}^\dagger(o_0 \otimes \mathbb{1}_1)w_{01}]$ acts solely on site $0$. Then $V_B^\dagger (B_0 \otimes \mathbb{1}_{\ge 1}) V_B = B_0 \otimes \mathbb{1}_{\ge 1}$ deterministically, eliminating all sites $\ge 2$ and reducing all $L \ge 3$ and all $\sigma$ identically to
$$
\mathbb{E}_{W_{\ge 2}}[\widetilde{O}(2)] = w_{01}^\dagger (B_0 \otimes \mathbb{1}_1) w_{01} \otimes \mathbb{1}_{\ge 2}.
$$
In $M_3(2,1)$, the adjacent $w_{01} w_{01}^\dagger = \mathbb{1}$ between $\widetilde{O}(2)$ and $\widetilde{O}(1) = w_{01}^\dagger(o_0 \otimes \mathbb{1}_1)w_{01}$ cancels directly, giving $\varphi(w_{01}^\dagger (B_0 o_0 \otimes \mathbb{1}_1) w_{01} (o_0 \otimes \mathbb{1}_1))$. Thus all three quantities take the unified form
$$
\mathcal{I}(X, Y) := q^{-3}\,\mathbb{E}_{w \sim \mathrm{Haar}(U(q^2))}\!\left[
\sum w^*_{A_{00} A_{10}; a_{00} a_{10}} (o_0)_{A_{00} B_{00}} w_{B_{00} A_{10}; b_{00} a_{10}}\;
w^*_{A_{01} A_{11}; a_{01} a_{11}} \delta_{A_{01}, a_{00}} X_{b_{00} B_{01}} w_{B_{01} A_{11}; b_{01} a_{11}}\; Y_{b_{01} a_{01}}
\right],
$$
with $(X, Y) = (\mathbb{1}, o_0)$ for $C_1(2)$, $(\mathbb{1}, o_0^2)$ for $M_3(2,0)$, and $(o_0, o_0)$ for $M_3(2,1)$ (where $q^{-3} = q^{-2}\cdot q^{-1}$ combines the trace normalization on $\{0,1\}$ with $q^{-1}$ in $B_0$, and $\sum_{b_{00}}(B_0)_{a_{00} b_{00}} X_{b_{00} B_{01}} = (B_0 X)_{a_{00} B_{01}}$). Each $\mathcal{I}(X, Y)$ contains exactly **two** copies of $w$ and two of $w^*$. Applying $S_2$ Weingarten calculus on $d = q^2$ (matching outputs $A_{\alpha i} = B_{\alpha,\pi(i)}$ and inputs $a_{\alpha i} = b_{\alpha,\sigma(i)}$ for $\alpha \in \{0,1\}$): any pairing with $\pi = e$ sets $B_{00} = A_{00}$ and factors out $\operatorname{tr}(o_0) = 0$; the pairing $(\pi, \sigma) = ((12), e)$ sets $A_{00} = B_{01}$, $a_{00} = A_{01} = B_{00} = b_{00}$, and $a_{01} = b_{01}$, yielding $\operatorname{tr}(o_0 X)\operatorname{tr}(Y) = 0$ (for $C_1(2)$: $\operatorname{tr}(o_0)^2 = 0$; for $M_3(2,0)$: $\operatorname{tr}(o_0)\operatorname{tr}(o_0^2) = 0$; for $M_3(2,1)$: $\operatorname{tr}(o_0^2)\operatorname{tr}(o_0) = 0$). Only $(\pi, \sigma) = ((12), (12))$ survives:
- on site $1$, $A_{10} = A_{11}$ and $a_{10} = a_{11}$ give two free loops, contributing $q^2$;
- on site $0$, the pairing $A_{00} = B_{01}$, $a_{00} = A_{01} = B_{00} = b_{01}$, and $a_{01} = b_{00}$ yields $\operatorname{tr}(o_0 Y X) = \operatorname{tr}(o_0 X Y)$ (since $X, Y \in \{\mathbb{1}, o_0, o_0^2\}$ commute), giving $\operatorname{tr}(o_0^2) = q$ for $C_1(2)$ and $\operatorname{tr}(o_0^3) = q m_3$ for $M_3(2,0)$ and $M_3(2,1)$.

Multiplying by $\operatorname{Wg}_{q^2}(e) = (q^4 - 1)^{-1}$ and dividing by $q^3$ yields $C_1(2) = (q^4-1)^{-1}$ and $M_3(2,0) = M_3(2,1) = m_3/(q^4-1)$. Finally, by cyclicity $M_3(2,2) = \mathbb{E}[\varphi(O(2)^2 O)] = \mathbb{E}[\varphi(O(-2) O^2)^*] = \mathbb{E}_{U'=U^\dagger}[\varphi(O'(2) O^2)^*]$; since $U^\dagger$ is also a 1D OBC circuit with reversed gate ordering $\sigma^{\mathrm{rev}}$ and independent Haar gates $w_e^\dagger \stackrel{d}{=} w_e$, the result for $M_3(2,0)$ applies directly to $U'$, giving $M_3(2,2) = m_3/(q^4-1)$. $\square$

*(All three $S_2$ contractions were verified symbolically in SymPy; note $M_3(2,0) = M_3(2,1) = M_3(2,2) = m_3/(q^4-1)$ for all $q \ge 2$, compared to global Haar's $M_3^{\mathrm{CUE}}(2,0) \sim m_3 N^{-2}$ and $M_3^{\mathrm{CUE}}(2,1) \sim 2 m_3 N^{-2}$, a factor $q^{2L-4}$ enhancement for every $L \ge 3$!)*

---

## 5. Eigenbasis Cyclic Averages, Quasienergy Dependence, and Full-ETH Scaling

### 5.1. Exact spectral Fourier identity and Hermiticity/reality symmetries

For pairwise distinct labels $\mu_1,\dots,\mu_k$, define the $k-1$ independent quasienergy differences $\omega_r := E_{\mu_r} - E_{\mu_{r+1}} \pmod{2\pi}$ ($r = 1, \dots, k-1$; $\omega_k = -\sum_{r=1}^{k-1}\omega_r$), the cyclic spectral density $R_k(\boldsymbol{\omega}) = \mathbb{E}[\sum_{\mathrm{dist}}\prod_{r=1}^{k-1}\delta_{2\pi}(\omega_r - \omega_{\mu_r\mu_{r+1}})]$, the unnormalized cyclic function
$$
\mathcal{F}_k(\boldsymbol{\omega}) := \frac{1}{N}\mathbb{E}\left[\sum_{\mu_1,\dots,\mu_k\;\mathrm{dist}} O_{\mu_1\mu_2}\cdots O_{\mu_k\mu_1}\prod_{r=1}^{k-1}\delta_{2\pi}(\omega_r - \omega_{\mu_r\mu_{r+1}})\right],
$$
and the conditional average $\overline{O_{\mu_1\mu_2}\cdots O_{\mu_k\mu_1}}(\boldsymbol{\omega}) := N \mathcal{F}_k(\boldsymbol{\omega}) / R_k(\boldsymbol{\omega})$. Expanding $\delta_{2\pi}$ in Fourier series gives the exact identity
$$
\mathcal{F}_k(\boldsymbol{\omega}) = \frac{1}{(2\pi)^{k-1}}\sum_{\mathbf{t} \in \mathbb{Z}^{k-1}} e^{-i\mathbf{t}\cdot\boldsymbol{\omega}}\, k_k^{\mathrm{ETH}}(\mathbf{t}, 0),
\qquad
k_k^{\mathrm{ETH}}(t_1,\dots,t_{k-1},0) := \frac{1}{N}\mathbb{E}\left[\sum_{\mathrm{dist}} O_{\mu_1\mu_2}\cdots O_{\mu_k\mu_1} e^{i\sum_{r=1}^{k-1} t_r \omega_{\mu_r\mu_{r+1}}}\right].
\tag{10}
$$
**Reality and time-reversal symmetries from $U^* \stackrel{d}{=} U$ and local unitary invariance:** Any single-site Hermitian $o_x$ can be diagonalized by a single-site unitary $u_x$, which is absorbed into the Haar two-qudit gates incident to $x$; hence $O$ may be taken real symmetric ($O^* = O$) without altering the ensemble law. Since $w_e^* \stackrel{d}{=} w_e$, we have $U^* \stackrel{d}{=} U$ (with eigenvalues $e^{+iE_\mu}$ and eigenvectors $|\mu^*\rangle$, so $\tilde{E}_\mu = -E_\mu$ and $\tilde{O}_{\mu\nu} = O_{\mu\nu}^*$). Therefore $O(t)^* \stackrel{d}{=} O(t)$, which forces $M_k(\mathbf{t}) \in \mathbb{R}$, $k_k^{\mathrm{ETH}}(\mathbf{t}, 0) \in \mathbb{R}$, and $\mathcal{F}_k(\boldsymbol{\omega})^* = \mathcal{F}_k(-\boldsymbol{\omega})$ identically for *every* gate ordering $\sigma$. Combining with Hermiticity $\mathcal{F}_k(\omega_1, \dots, \omega_{k-1})^* = \mathcal{F}_k(-\omega_{k-1}, \dots, -\omega_1)$ gives the reversal symmetry $\mathcal{F}_k(\omega_1, \dots, \omega_{k-1}) = \mathcal{F}_k(\omega_{k-1}, \dots, \omega_1)$ (and $M_k(t_1,\dots,t_{k-1}) = M_k(t_{k-1},\dots,t_1)$). Furthermore, whenever $U^\dagger \stackrel{d}{=} U$ up to a lattice symmetry fixing $O$ (which holds for 1D PBC brickwork via reflection $R: j \mapsto -j \bmod L$ fixing $x=0$, for the 1D PBC staircase seam $x=0$ via $R: j \mapsto -j \bmod L$ [note that at $x=1$, $R$ instead maps $x=1 \leftrightarrow L-1$, yielding the time-reversal relation $\mathcal{F}_k^{(x=1)}(-\boldsymbol{\omega}) = \mathcal{F}_k^{(x=L-1)}(\boldsymbol{\omega})$ rather than directly proving $\mathcal{F}_k^{(x=1)} \in \mathbb{R}$], and for $D$-dimensional cubic PBC brickwork with equal even side lengths $L_1 = \cdots = L_D$ via $R$ combined with axis reversal), we also have $O(-t) \stackrel{d}{=} O(t)$, hence $k_k^{\mathrm{ETH}}(-\mathbf{t}, 0) = k_k^{\mathrm{ETH}}(\mathbf{t}, 0)$, $\mathcal{F}_k(-\boldsymbol{\omega}) = \mathcal{F}_k(\boldsymbol{\omega})$, and $\mathcal{F}_k(\boldsymbol{\omega}) \in \mathbb{R}$. (For genuinely non-palindromic orderings breaking $U^\dagger \stackrel{d}{=} U$, $M_k(\mathbf{t}) \in \mathbb{R}$ and $k_k^{\mathrm{ETH}}(\mathbf{t},0) \in \mathbb{R}$ still hold, while $\mathrm{Im}\,\mathcal{F}_k(\boldsymbol{\omega}) = -(2\pi)^{-(k-1)}\sum_{\mathbf{t}}\sin(\mathbf{t}\cdot\boldsymbol{\omega})k_k^{\mathrm{ETH}}(\mathbf{t},0)$ is not forced to vanish.)

### 5.2. Bridging $k_4^{\mathrm{ETH}}(1,0,1,0)$ and $C_2(1)$: collision decomposition

For $k = 4$ and $\mathbf{t} = (1, 0, 1)$, separating the full trace $C_2(1) = N^{-1}\sum_{a,b,c,d} O_{ab}O_{bc}O_{cd}O_{da} e^{i(\omega_{ab}+\omega_{cd})}$ into pairwise distinct labels plus all collision partitions yields the exact decomposition
$$
C_2(1) = k_4^{\mathrm{ETH}}(1,0,1,0) + 2\,\mathrm{ac}(1) + \mathrm{both}(1) + \mathrm{dpair} + \mathrm{1d}(1) + \mathrm{3eq}(1) + \mathrm{4eq},
\tag{11}
$$
where $\mathrm{ac}(1) = N^{-1}\sum_{a,b,d\;\mathrm{dist}} |O_{ab}|^2|O_{ad}|^2 e^{i(2E_a - E_b - E_d)}$, $\mathrm{both}(1) = N^{-1}\sum_{a\neq b}|O_{ab}|^4 e^{2i(E_a-E_b)}$, $\mathrm{dpair} = 2N^{-1}\sum_{a\neq b} O_{aa}O_{bb}|O_{ab}|^2$, $\mathrm{1d}(1)$ sums the 4 single-diagonal terms (e.g. $O_{aa}O_{ac}O_{cd}O_{da} e^{i(E_c-E_d)}$), $\mathrm{3eq}(1) = 4N^{-1}\sum_{a\neq b} O_{aa}^2|O_{ab}|^2 \cos\omega_{ab}$, and $\mathrm{4eq} = N^{-1}\sum_a O_{aa}^4$.

Our numerical data across $L = 3, 4, 5, 6$, $D = 1, 2, 3$, and $q = 2, \dots, 6$ (Sec. 6.4) numerically verify the large-$q$/large-$N$ scaling of every collision term:
- $\mathrm{1d}(1) \simeq 4 C_2(1) / N$ (from each of the 4 single-diagonal contractions inheriting the $O(q^{-2})$ coherent amplitude at weight $N^{-1}$),
- $\mathrm{ac}(1) \simeq \mathbb{E}[C_1(1)^2] + C_2(1)/N$ (from $\mathbb{E}[N^{-1}\sum_\mu (O(1)O)_{\mu\mu}^2] = \mathbb{E}[C_1(1)^2] + N^{-1}\operatorname{Var}((O(1)O)_{\mu\mu})$!),
- $\mathrm{both}(1) \simeq -2 N^{-2}$, $\mathrm{dpair} \simeq 2(m_4 - 3)N^{-2}$, $\mathrm{3eq}(1) \simeq -4 N^{-2}$, $\mathrm{4eq} \simeq 3 N^{-2}$ (purely global-Haar scale $O(N^{-2})$!).

Therefore:
$$
k_4^{\mathrm{ETH}}(1,0,1,0) = \left(1 - \frac{6}{N}\right) C_2(1) - 2\,\mathbb{E}[C_1(1)^2] + O(N^{-2}, q^{-4}N^{-1}).
\tag{12}
$$
Crucially, because the exact conditional bin average divides by $\sum_{\mathrm{dist}} \propto N(N-1)(N-2)(N-3) = N^4(1 - 6N^{-1} + O(N^{-2}))$, the $1 - 6/N$ factor **cancels** against the $N^4/[N(N-1)(N-2)(N-3)]$ normalization! Thus, for $\Omega = (\omega_1 + \omega_3) \bmod 2\pi$ (and $z$-star brickwork sites with $z = 2D$, $L_\alpha \ge 4$ even):
$$
\frac{N(N-1)(N-2)(N-3)}{N}\,\overline{O_{\mu_1\mu_2}O_{\mu_2\mu_3}O_{\mu_3\mu_4}O_{\mu_4\mu_1}}(\Omega)
= \kappa_4(O) + 2\,C_2(1)\cos\Omega + \cdots
= \kappa_4(O) + \frac{2(z-1)}{q^2}\cos\Omega + O(q^{-4}).
\tag{13}
$$
(For $k_4^{\mathrm{ETH}}(1,0,1,0) / C_2(1)$, Eq. (12) predicts $1 - 6/N - 2\mathbb{E}[C_1(1)^2]/C_2(1)$ at large $N$, e.g. $0.971$ at $L=3, q=6$ vs measured $0.979$; $0.898$ at $L=4, q=3$ vs measured $0.903$; $0.947$ at $L=5, q=3$ vs measured $0.948$; and $0.960$ at 3D $2\times 2\times 2$, $q=2$ vs measured $0.963$. At small $N=8$, the neglected $O(N^{-2})$ terms `both + dpair + 3eq + 4eq` account for the difference between $0.068$ and $0.477$.)

**Answer regarding higher-order $k$ and full-ETH scaling:** For a single-site operator $O = o_x$ in fixed finite $L$ as $q \to \infty$, the full-ETH scaling $N^{1-k}$ *does* hold for the cyclic functions and governs the higher-time free cumulants via Eq. (10): the $t=0$ mode matches global Haar's $\kappa_k(O)$, while the $t \neq 0$ modes produce parametrically enhanced $q$-dependent frequency modulations ($O(q^{-2}\cos(\omega_1+\omega_3))$ for $k=4$ on $z \ge 2$ brickwork; $O(q^{-4}\cos(2\omega_1+\omega_2))$ etc. for $k=3$ on 1D OBC edge sites). When $\kappa_4(O) = 0$ ($m_4 = 2$), the $O(q^{-2} N^{-3})\cos(\omega_1+\omega_3)$ harmonic becomes the *leading nonzero* binned 4-cycle (exceeding global Haar's $+5N^{-5}$ by $O(q^{2L-2})$). For a bilocal sum $O = (o_x + o_y)/\sqrt{2}$ with $|x - y| > v_B$, $C_2(1) = \frac{1}{2} + \frac{1}{2}C_2^{\mathrm{1\text{-}site}}(1) = O(1)$, so the frequency modulation survives at $O(1)$ even as $q \to \infty$ (the butterfly-front peak of [3]).

---

## 6. Numerical Verification, Convergence Tables, and Error Estimates

All results below are produced deterministically by `submission/PC-001609/compute_all.py` (seed `20261225`, single-core, 161 s total) and stored in `submission/PC-001609/data.json`.

**Uniformly bounded local operators:** To strictly satisfy boundedness as $q \to \infty$, we use single-site diagonal $o_x$ normalized by $q^{-1}\operatorname{tr}(o_x^2)=1$:
- `asym` family: $q=2$: $(1,-1)$ ($m_3=0, \kappa_4=-1, \|O\|=1$); $q=3$: $(2,-1,-1)/\sqrt{2}$ ($m_3=1/\sqrt{2}, \kappa_4=-1/2, \|O\|=\sqrt{2}$); $q=4$: $(3,-1,-1,-1)/\sqrt{3}$ ($m_3=2/\sqrt{3}, \kappa_4=1/3, \|O\|=\sqrt{3}$); $q=5$: $(3,3,-2,-2,-2)/\sqrt{6}$ ($m_3=1/\sqrt{6}, \kappa_4=-5/6, \|O\|=\sqrt{3/2}$); $q=6$: $(2,2,-1,-1,-1,-1)/\sqrt{2}$ ($m_3=1/\sqrt{2}, \kappa_4=-1/2, \|O\|=\sqrt{2}$). All have $\|O\|_{\mathrm{op}} \le \sqrt{3}$; note that $(m_3, m_4)$ vary across $q=2..5$ while $q=3$ and $q=6$ share identical $(m_3, m_4) = (1/\sqrt{2}, 3/2)$.
- `k4zero` family ($q=4$): $(\sqrt{2}, 0, 0, -\sqrt{2})$ ($m_3 = 0, m_4 = 2, \kappa_4 = 0, \|O\|_{\mathrm{op}} = \sqrt{2}$).

### 6.1. Exact 2-replica transfer-matrix verification (63 points)

`compute_all.py` checks Eq. (2) numerically at $q = 2, 3, 10$ against the closed forms (4)–(5) and (7)–(8) across 21 circuit configurations (`1D L=2,3,4,6,8` brickwork, `1D L=3..8` staircase seam & non-seam, `2D 2x2` OBC, `2D 3x3` OBC center & corner, `2D 4x4` PBC brickwork [$L=16$, $N=q^{16}$], `3D 2x2x2` OBC): **all 63 points agree to $< 10^{-13}$** (exact rational matches to machine precision).

### 6.2. Direct exact quasienergy-binned $k = 4$ and $k = 3$ cyclic averages

Using $O(B N^3)$ matrix-trace binning with $B = 8$ equal bins of $\omega_1, \omega_3 \in [-\pi, \pi)$ (zero spillover for the joint bin-pair sum $s = (j_1+j_2)\bmod 8$, attenuation factor $\operatorname{sinc}^2(\pi/8) = 0.94964$ for $k=4$ and $\operatorname{sinc}(\pi/4)\operatorname{sinc}(\pi/8) = 0.87735$ for $k=3$ with $\Omega_3 = 2\omega_1+\omega_2$, using unnormalized $\operatorname{sinc}(x) := \sin(x)/x$ throughout), we compare directly with global Haar CUE controls:

**Table 1: Binned $k = 4$ cyclic average $N^3\overline{O_{\mu_1\mu_2}O_{\mu_2\mu_3}O_{\mu_3\mu_4}O_{\mu_4\mu_1}}(\Omega) - \kappa_4(O)$ vs $2 C_2(1)\operatorname{sinc}^2(\pi/8)\cos\Omega$.**

| Ensemble ($N, \kappa_4, n_s$) | $\Omega = 0$ | $\Omega = \pi/4$ | $\Omega = \pi/2$ | $\Omega = \pi$ | Fitted $C_2(1)$ | Exact $C_2(1)$ |
|---|---:|---:|---:|---:|---:|---:|
| `1D_L3_OBC_s1_q3` ($27, -\tfrac{1}{2}, 1500$) | $+0.1834 \pm 0.0062$ | $+0.1206 \pm 0.0041$ | $-0.0122 \pm 0.0033$ | $-0.1620 \pm 0.0059$ | $+0.0916 \pm 0.0014$ | $+0.08875$ |
| `1D_L3_OBC_s1_q4` ($64, +\tfrac{1}{3}, 400$) | $+0.1092 \pm 0.0051$ | $+0.0755 \pm 0.0034$ | $-0.0039 \pm 0.0026$ | $-0.0978 \pm 0.0046$ | $+0.0532 \pm 0.0011$ | $+0.05513$ |
| `1D_L3_OBC_s1_q4_k4z` ($64, 0, 400$) | $+0.1137 \pm 0.0045$ | $+0.0709 \pm 0.0032$ | $-0.0026 \pm 0.0025$ | $-0.1017 \pm 0.0045$ | $+0.0544 \pm 0.0010$ | $+0.05513$ |
| `1D_L4_PBC_brick_q3` ($81, -\tfrac{1}{2}, 250$) | $+0.1724 \pm 0.0103$ | $+0.1169 \pm 0.0070$ | $-0.0069 \pm 0.0024$ | $-0.1578 \pm 0.0104$ | $+0.0872 \pm 0.0023$ | $+0.08875$ |
| `CUE_N27_asym` ($27, -\tfrac{1}{2}, 1500$) | $-0.0054 \pm 0.0052$ | $-0.0055 \pm 0.0033$ | $-0.0025 \pm 0.0033$ | $-0.0006 \pm 0.0051$ | $-0.0006 \pm 0.0011$ | $-0.00137$ |
| `CUE_N64_asym` ($64, +\tfrac{1}{3}, 400$) | $+0.0048 \pm 0.0039$ | $+0.0050 \pm 0.0026$ | $-0.0023 \pm 0.0026$ | $+0.0004 \pm 0.0041$ | $+0.0010 \pm 0.0009$ | $-0.00024$ |
| `CUE_N64_k4z` ($64, 0, 400$) | $-0.0066 \pm 0.0040$ | $-0.0021 \pm 0.0024$ | $+0.0034 \pm 0.0024$ | $+0.0096 \pm 0.0040$ | $-0.0030 \pm 0.0009$ | $-0.00024$ |

*(Note: `bin4_mean`/`bin3_mean` report ratio-of-sums over realizations while `bin4_se`/`bin3_se` report realization-averaged ratio SEs, which agree closely because the bin counts tightly self-average. `Fitted C_2(1)` uses the unweighted DFT cosine projection $\frac{1}{8\,\operatorname{sinc}^2(\pi/8)}\sum_{j=0}^{7}(N^3 \bar{b}_j - \kappa_4)\cos\Omega_j$, and `Fitted M_3(2,1)` uses the analogous projection with $\operatorname{sinc}(\pi/4)\operatorname{sinc}(\pi/8)$. For `1D_L3_OBC_s1_q4_k4z`, exact prediction at $\Omega=0,\pi/4,\pi/2,\pi$ is $+0.1047, +0.0740, 0, -0.1047$; global Haar gives flat $+0.001225$.)*

**Table 2: Binned $k = 3$ harmonic $\cos\Omega_3$ ($\Omega_3 = 2\omega_1 + \omega_2$) and exact time-domain $M_3(2,0), M_3(2,1), C_1(2)$ checks.**

| Ensemble ($N, m_3, n_s$) | Fitted $M_3(2,1)$ from bins | $M_3(2,1)$ (Re $\pm$ SE) | $M_3(2,0)$ | $m_3/(q^4-1)$ | $C_1(2)$ (exact $(q^4-1)^{-1}$) |
|---|---:|---:|---:|---:|---:|
| `1D_L3_OBC_s0_q3` ($27, 0.707, 1500$) | $+4.59\times 10^{-3} \pm 7.6\times 10^{-4}$ | $+6.91\times 10^{-3} \pm 9.0\times 10^{-4}$ | $+8.03\times 10^{-3} \pm 9.2\times 10^{-4}$ | $+8.84\times 10^{-3}$ | $+1.14\times 10^{-2}$ ($1.25\times 10^{-2}$) |
| `1D_L3_OBC_s0_q4` ($64, 1.155, 400$) | $+5.01\times 10^{-3} \pm 7.0\times 10^{-4}$ | $+5.43\times 10^{-3} \pm 8.0\times 10^{-4}$ | $+3.44\times 10^{-3} \pm 1.3\times 10^{-3}$ | $+4.53\times 10^{-3}$ | $+2.98\times 10^{-3}$ ($3.92\times 10^{-3}$) |
| `1D_L4_OBC_s0_q3` ($81, 0.707, 250$) | — | $+1.03\times 10^{-2} \pm 2.1\times 10^{-3}$ | $+6.50\times 10^{-3} \pm 2.4\times 10^{-3}$ | $+8.84\times 10^{-3}$ | $+9.20\times 10^{-3}$ ($1.25\times 10^{-2}$) |
| `1D_L3_OBC_s1_q3` ($27, 0.707, 1500$) | $-5.7\times 10^{-4} \pm 7.0\times 10^{-4}$ | $+8.41\times 10^{-4} \pm 7.7\times 10^{-4}$ | $+8.63\times 10^{-4} \pm 6.8\times 10^{-4}$ | (bulk) | $+1.22\times 10^{-3} \pm 9.5\times 10^{-4}$ |
| `1D_L4_PBC_brick_q3` ($81, 0.707, 250$) | — | $+5.78\times 10^{-4} \pm 6.3\times 10^{-4}$ | $+1.16\times 10^{-3} \pm 6.3\times 10^{-4}$ | (bulk) | $+1.63\times 10^{-3} \pm 9.0\times 10^{-4}$ |
| `CUE_N27_asym` ($27, 0.707, 1500$) | $-3.0\times 10^{-4} \pm 6.8\times 10^{-4}$ | $+1.91\times 10^{-4} \pm 6.7\times 10^{-4}$ | $+1.20\times 10^{-3} \pm 6.9\times 10^{-4}$ | (CUE) | $+1.69\times 10^{-3} \pm 9.8\times 10^{-4}$ |
| `CUE_N64_asym` ($64, 1.155, 400$) | $+7.7\times 10^{-4} \pm 6.3\times 10^{-4}$ | $+8.66\times 10^{-4} \pm 5.6\times 10^{-4}$ | $+3.89\times 10^{-4} \pm 9.1\times 10^{-4}$ | (CUE) | $+3.37\times 10^{-4} \pm 7.9\times 10^{-4}$ |

*(All `M3(2,1)` imaginary parts are consistent with $0$ within $1.5\sigma$, including staircase seam `1D_L4_PBC_stair_s0_q3`: $\mathrm{Im}\,M_3(2,1) = +7.0\times 10^{-4} \pm 5.8\times 10^{-4}$. At `1D_L3_OBC_s0_q3`, $k_3^{\mathrm{ETH}}(2,1,0) = +6.27\times 10^{-3} \pm 8.2\times 10^{-4}$ [vs $M_3(2,1) = +6.91\times 10^{-3} \pm 9.0\times 10^{-4}$, $m_3 S_3(2,1,0) = 1.79\times 10^{-3}$ with $S_3(2,1,0) = 2.53\times 10^{-3} \approx 2/N^2$, and exact $m_3/(q^4-1) = +8.84\times 10^{-3}$], so the remaining gap to `fitted` ($+4.59\times 10^{-3} \pm 7.6\times 10^{-4}$) is $\sim 1.5\sigma$ plus finite-$N$ $N^2/[(N-1)(N-2)]$ and collision effects at $N=27$; by $q=4, N=64$, $k_3^{\mathrm{ETH}}(2,1,0) = +5.15\times 10^{-3} \pm 7.6\times 10^{-4}$ and `fitted` converges to $+5.01\times 10^{-3} \pm 7.0\times 10^{-4}$ vs $+4.53\times 10^{-3}$.)*

### 6.3. Convergence of static $k = 2, 3, 4$ correlations vs exact global Haar

**Table 3: Ratio $\text{RQC}/\text{Haar}_{\mathrm{exact}}$ (and $z$-score in parentheses) across $q$, $L$, and $D$.**

| Ensemble ($N, n_s$) | $\|O_{01}\|^2$ | $O_{00}^2$ | `cyc3` | `cyc4` | $\|O_{01}\|^4$ | $\|O_{01}\|^2\|O_{02}\|^2$ | $O_{00}O_{01}O_{12}O_{20}$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| `1D_L3_OBC_s1_q3` ($27, 1500$) | $0.9997$ ($-1.2$) | $1.0080$ ($+1.2$) | $0.9997$ ($-0.4$) | $0.9962$ ($+3.5$) | $1.0006$ ($+0.4$) | $0.9993$ ($-1.8$) | $1.0332$ ($-3.5$) |
| `1D_L3_OBC_s1_q4` ($64, 400$) | $1.0002$ ($+1.6$) | $0.9855$ ($-1.6$) | $1.0007$ ($+1.6$) | $1.0029$ ($+1.7$) | $1.0004$ ($+0.4$) | $1.0002$ ($+1.2$) | $0.9822$ ($-1.3$) |
| `1D_L3_OBC_s1_q5` ($125, 80$) | $0.9998$ ($-1.6$) | $1.0235$ ($+1.6$) | $0.9995$ ($-1.3$) | $0.9993$ ($+1.7$) | $0.9979$ ($-1.7$) | $0.9997$ ($-1.5$) | $1.0271$ ($-1.8$) |
| `1D_L4_PBC_brick_q2` ($16, 1500$) | $0.9972$ ($-3.8$) | $1.0453$ ($+3.8$) | (0) | $0.9876$ ($+4.7$) | $1.0198$ ($+6.2$) | $0.9921$ ($-5.5$) | $1.0288$ ($-3.2$) |
| `1D_L4_PBC_brick_q3` ($81, 250$) | $0.9999$ ($-1.1$) | $1.0119$ ($+1.1$) | $0.9996$ ($-1.1$) | $0.9993$ ($+1.7$) | $1.0028$ ($+2.4$) | $0.9997$ ($-1.5$) | $1.0184$ ($-1.5$) |
| `1D_L4_PBC_brick_q4` ($256, 24$) | $1.0001$ ($+0.8$) | $0.9841$ ($-0.8$) | $1.0002$ ($+0.9$) | $1.0010$ ($+1.2$) | $1.0005$ ($+0.4$) | $1.0000$ ($+0.4$) | $0.9686$ ($-1.6$) |
| `1D_L5_OBC_brick_s2_q3` ($243, 24$) | $0.9999$ ($-0.5$) | $1.0130$ ($+0.5$) | $0.9998$ ($-0.6$) | $0.9999$ ($+0.5$) | $1.0039$ ($+3.1$) | $0.9999$ ($-0.7$) | $1.0082$ ($-0.3$) |
| `1D_L6_PBC_brick_q2` ($64, 250$) | $0.9988$ ($-3.3$) | $1.0798$ ($+3.3$) | (0) | $0.9939$ ($+4.2$) | $1.0389$ ($+7.9$) | $0.9963$ ($-4.9$) | $1.0730$ ($-3.3$) |
| `3D_2x2x2_OBC_s0_q2` ($256, 24$) | $1.0000$ ($-0.4$) | $1.0116$ ($+0.4$) | (0) | $0.9998$ ($+0.5$) | $1.0043$ ($+1.8$) | $0.9999$ ($-0.6$) | $1.0131$ ($-0.5$) |
| `CUE_N27_asym` ($27, 1500$) | $1.0001$ ($+0.4$) | $0.9974$ ($-0.4$) | $0.9998$ ($-0.3$) | $1.0015$ ($-1.5$) | $1.0014$ ($+1.0$) | $1.0002$ ($+0.5$) | $0.9891$ ($+1.3$) |
| `CUE_N64_asym` ($64, 400$) | $0.9998$ ($-1.2$) | $1.0108$ ($+1.2$) | $0.9995$ ($-1.2$) | $0.9988$ ($-0.7$) | $1.0006$ ($+0.6$) | $0.9998$ ($-1.6$) | $0.9979$ ($-0.2$) |

*(The clean monotonic convergence along `1D_L4_PBC_brick` $q = 2 \to 3 \to 4$ and `1D_L3_OBC_s1` $q = 3 \to 4 \to 5$ confirms that the $z = 3\text{--}8$ deviations at $q = 2$ (and $q=3$ for `1D_L3_OBC_s0`: `absO01_4` ratio $1.0212 \to 1.0086$ from $q=3$ to $4$) are genuine finite-$q$ effects from non-zero short-time autocorrelation $C_1(t)$ enhancing $F(\omega=0)$, hence raising $O_{00}^2$, $O_{00}^4$, and $|O_{01}|^4$ while suppressing $|O_{01}|^2$ by sum rule. All 4 CUE controls match exact Weingarten with $|z| \le 1.75$ across all Table 3 columns, and $|z| \le 2.18$ across all 21 correlators [max at `CUE_N27_asym` `O00_3`].)*

### 6.4. Convergence of $k_4^{\mathrm{ETH}}(1,0,1,0)$, collision terms, and higher-$D$/bilocal/staircase checks

**Table 4: Convergence of $C_2(1)$, $k_4^{\mathrm{ETH}}(1,0,1,0)$, and collision identities across $L$, $q$, and $D$.**

| Ensemble ($N, z$) | Exact $C_2(1)$ | ED $C_2(1) \pm \text{SE}$ | $k_4^{\mathrm{ETH}}(1)$ | $k_4/C_2^{\mathrm{ED}}$ | `1d(1)` ($4C_2/N$) | `ac(1)` ($\mathbb{E}[C_1^2]+C_2/N$) | $\mathbb{E}[C_1(1)^2]$ (exact) |
|---|---:|---:|---:|---:|---:|---:|---:|
| `1D_L3_OBC_s1_q2` ($8, 2$) | $0.1467$ | $0.1442 \pm 0.0070$ | $0.0687$ | $0.477$ | $0.0701$ ($0.0733$) | $0.0363$ ($0.0317$) | $1.38\times 10^{-2}$ ($1.33\times 10^{-2}$) |
| `1D_L3_OBC_s1_q3` ($27, 2$) | $0.0888$ | $0.0873 \pm 0.0022$ | $0.0716$ | $0.819$ | $0.0118$ ($0.0131$) | $0.00511$ ($0.00454$) | $1.23\times 10^{-3}$ ($1.25\times 10^{-3}$) |
| `1D_L3_OBC_s1_q4` ($64, 2$) | $0.0551$ | $0.0525 \pm 0.0019$ | $0.0482$ | $0.918$ | $0.00289$ ($0.00345$) | $0.00112$ ($0.00109$) | $2.33\times 10^{-4}$ ($2.31\times 10^{-4}$) |
| `1D_L3_OBC_s1_q5` ($125, 2$) | $0.0369$ | $0.0337 \pm 0.0022$ | $0.0323$ | $0.957$ | $0.00132$ ($0.00118$) | $0.00025$ ($0.00036$) | $6.74\times 10^{-5}$ ($6.16\times 10^{-5}$) |
| `1D_L3_OBC_s1_q6` ($216, 2$) | $0.0263$ | $0.0269 \pm 0.0028$ | $0.0263$ | $0.979$ | $0.00042$ ($0.00049$) | $0.00017$ ($0.00014$) | $1.83\times 10^{-5}$ ($2.09\times 10^{-5}$) |
| `1D_L4_PBC_brick_q2` ($16, 2$) | $0.1467$ | $0.1503 \pm 0.0081$ | $0.0919$ | $0.611$ | $0.0318$ ($0.0367$) | $0.0191$ ($0.0225$) | $1.44\times 10^{-2}$ ($1.33\times 10^{-2}$) |
| `1D_L4_PBC_brick_q3` ($81, 2$) | $0.0888$ | $0.0891 \pm 0.0051$ | $0.0805$ | $0.903$ | $0.00386$ ($0.00438$) | $0.00266$ ($0.00235$) | $1.44\times 10^{-3}$ ($1.25\times 10^{-3}$) |
| `1D_L4_PBC_brick_q4` ($256, 2$) | $0.0551$ | $0.0434 \pm 0.0073$ | $0.0417$ | $0.962$ | $0.00062$ ($0.00086$) | $0.00053$ ($0.00045$) | $3.87\times 10^{-4}$ ($2.31\times 10^{-4}$) |
| `1D_L5_OBC_brick_s2_q2` ($32, 2$) | $0.1467$ | $0.1436 \pm 0.0147$ | $0.1034$ | $0.720$ | $0.0114$ ($0.0183$) | $0.0142$ ($0.0179$) | $1.52\times 10^{-2}$ ($1.33\times 10^{-2}$) |
| `1D_L5_OBC_brick_s2_q3` ($243, 2$) | $0.0888$ | $0.0995 \pm 0.0140$ | $0.0943$ | $0.948$ | $0.00195$ ($0.00146$) | $0.00163$ ($0.00162$) | $1.19\times 10^{-3}$ ($1.25\times 10^{-3}$) |
| `1D_L6_PBC_brick_q2` ($64, 2$) | $0.1467$ | $0.1074 \pm 0.0216$ | $0.0738$ | $0.687$ | $0.00525$ ($0.00917$) | $0.0137$ ($0.0156$) | $1.39\times 10^{-2}$ ($1.33\times 10^{-2}$) |
| `2D_2x2_OBC_s0_q3` ($81, 2$) | $0.0888$ | $0.0889 \pm 0.0053$ | $0.0808$ | $0.909$ | $0.00417$ ($0.00438$) | $0.00214$ ($0.00235$) | $1.15\times 10^{-3}$ ($1.25\times 10^{-3}$) |
| `3D_2x2x2_OBC_s0_q2` ($256, 3$) | $0.3173$ | $0.3174 \pm 0.0536$ | $0.3055$ | $0.963$ | $0.00469$ ($0.00496$) | $0.00354$ ($0.00391$) | $2.38\times 10^{-3}$ ($2.67\times 10^{-3}$) |

Additional checks in `data.json`:
- `1D_L4_PBC_stair_s0_q3` (seam): $C_2(1) = +0.0061 \pm 0.0021$ (exact $+0.00674$), vs `1D_L4_PBC_stair_s1_q3` (bulk): $+0.0846 \pm 0.0053$ (exact $+0.08875$).
- `1D_L4_PBC_brick_q4_k4z` ($\kappa_4=0, N=256$): $k_4^{\mathrm{ETH}}(1) = +0.0554 \pm 0.0081$, $C_2(1) = +0.0574 \pm 0.0082$ (exact $+0.05513$), vs global Haar $N^3 \mathbb{E}_V[O_{01}O_{12}O_{23}O_{30}] = 7.6\times 10^{-5}$.
- `1D_L6_PBC_brick_q2_bilocal` ($O = (o_0 + o_3)/\sqrt{2}$, $\kappa_4 = 0$): $C_2(1) = +0.5684 \pm 0.0083$ (exact $\frac{1}{2} + \frac{1}{2}\cdot\frac{11}{75} = 0.5733$), $k_4^{\mathrm{ETH}}(1) = +0.5027 \pm 0.0078$, $C_2(2) = +0.1194 \pm 0.0057$.
- `1D_L4_PBC_brick_q3_twosite` ($O = o_0 \otimes o_1$): $C_2(1) = +0.0008 \pm 0.0033$, $k_4^{\mathrm{ETH}}(1) = +0.0010 \pm 0.0031$ (no $O(q^{-2})$ term).
- Note on `1D_L6_PBC_brick_q2` $C_2(1) = 0.1074 \pm 0.0216$ vs exact $0.1467$: $1.8\sigma$ statistical fluctuation at $n_s = 250$ (independent probe at $n_s = 250$ gave $0.1556 \pm 0.021$); `C1(1)^2` and `ac(1)` match to $<1.2\sigma$.
- `M4_110`: between $0.9989$ and $1.0028$ across all 13 rows in Table 4 (exact $= 1$).

---

## 7. Scope, Limitations, and What Remains Open

**What is rigorously proved:**
- Exact global Haar formulas for all $k$ (leading order) and all 19 $k=2,3,4$ correlations (exact rational in $N, m_3, m_4$).
- Exact $C_1(1)=0$, $M_4(1,1,0)=1$, $M_4(1,0,0)=M_4(0,1,0)=M_4(1,1,1)=0$ for all circuits and all $q \ge 2$.
- Exact $z$-star closed forms (4)–(6) for $C_2(1)$, $\mathbb{E}[C_1(1)^2]$, $\mathbb{E}[k_4(1)]$ for all $q \ge 2$, all $D \ge 1$, and all $2D$-layer brickwork lattices with PBC and even $L_\alpha \ge 4$ (plus listed star-equivalent orderings).
- Exact staircase seam closed forms (7)–(8) for all $L \ge 3$ and all $q \ge 2$.
- Exact $k = 3$ identities (9) for all $L \ge 3$ 1D OBC edge sites, all gate orderings, and all $q \ge 2$.
- Reality $M_k(\mathbf{t}) \in \mathbb{R}$, $k_k^{\mathrm{ETH}}(\mathbf{t}, 0) \in \mathbb{R}$, and $\mathcal{F}_k(\boldsymbol{\omega})^* = \mathcal{F}_k(-\boldsymbol{\omega})$ for all gate orderings and single-site Hermitian $O$, and $\mathcal{F}_k(\boldsymbol{\omega}) \in \mathbb{R}$ whenever $U^\dagger \stackrel{d}{=} U$ up to a lattice symmetry fixing $O$.

**What is numerical / heuristic (not yet rigorously proved):**
- The collision identities `1d(1) ≈ 4 C_2(1)/N` and `ac(1) ≈ E[C_1(1)^2] + C_2(1)/N` (Eq. (12)) are supported strongly by ED across $L=3..6, q=2..6, D=1..3$, but not derived from a rigorous $S_4$ circuit Weingarten bound or SUSY sigma-model calculation.
- The convergence of unbinned `k=3, 4` distinct cycles and all static $k=2,3,4$ correlations to global Haar as $q \to \infty$ at fixed $L$ is verified numerically (with the $O(q^{-4})$ finite-$q$ shifts documented in Table 3), not proved rigorously for the circuit ensemble.
- Closed-form expressions for $t \ge 2$ (e.g. $C_2(2)$, where `1D_L4_PBC_stair_s1_q3` shows $C_2(2) = +0.0229 \pm 0.0014 \approx 2/q^4$ and `1D_L6_PBC_brick_q2` shows $C_2(2) = +0.0628 \pm 0.0083 \approx 1/q^4$), general higher-order cyclic functions $k \ge 5$ (and $M_3(t_1,t_2)$ for bulk $z \ge 2$ sites), and a mathematically rigorous proof of the large-$N$ saddle-point approximation in the SUSY sigma model of [2] remain open.

---

## 8. Reproduction Command

```bash
TMPDIR=.tmp/PC-001609 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 nice -n 10 python3 submission/PC-001609/compute_all.py
```

Outputs `submission/PC-001609/data.json` (194,588 bytes, runtime ~161 s on 1 core).

## References

[1] Y. Liao and V. Galitski, *Effective Field Theory of Random Quantum Circuits*, Entropy **24**(6), 823 (2022), [arXiv:2204.03088](https://arxiv.org/abs/2204.03088) (opened).  
[2] Y. Liao and V. Galitski, *Field theory approach to eigenstate thermalization in random quantum circuits*, Nonequilibrium Physics **1**(1), 2 (2026), [arXiv:2210.06480](https://arxiv.org/abs/2210.06480) (opened; main text + Supplemental Material).  
[3] A. Chan, A. De Luca, and J. T. Chalker, *Eigenstate Correlations, Thermalization and the Butterfly Effect*, Phys. Rev. Lett. **122**, 220601 (2019), [arXiv:1810.11014](https://arxiv.org/abs/1810.11014) (opened).  
[4] S. Pappalardi, F. Fritzsch, and T. Prosen, *Full Eigenstate Thermalization via Free Cumulants in Quantum Lattice Systems*, Phys. Rev. Lett. **134**, 140404 (2025), [arXiv:2303.00713](https://arxiv.org/abs/2303.00713) (opened).  
[5] D. Hahn, D. J. Luitz, and J. T. Chalker, *Eigenstate correlations, the eigenstate thermalization hypothesis, and quantum information dynamics in chaotic many-body quantum systems*, Phys. Rev. X **14**, 011029 (2024), [arXiv:2309.12982](https://arxiv.org/abs/2309.12982) (opened).  
[6] F. Fritzsch and P. W. Claeys, *Free Probability in a Minimal Quantum Circuit Model*, Phys. Rev. X **16**, 031027 (2026), [arXiv:2506.11197](https://arxiv.org/abs/2506.11197) (opened).  
[7] F. Fritzsch, G. O. Alves, M. A. Rampp, and P. W. Claeys, *Free Cumulants and Full Eigenstate Thermalization from Boundary Scrambling*, PRX Quantum **7**, 043003 (2026), [arXiv:2509.08060](https://arxiv.org/abs/2509.08060) (opened).  
[8] E. Vallini, L. Foini, and S. Pappalardi, *Refinements of the Eigenstate Thermalization Hypothesis under Local Rotational Invariance via Free Probability*, [arXiv:2511.23217](https://arxiv.org/abs/2511.23217) (revised Jul 2026, opened).  
[9] A. I. Abdalla, G. Di Ubaldo, and E. Tabor, *The Multi-trace Eigenstate Thermalization Hypothesis*, [arXiv:2611.00197](https://arxiv.org/abs/2611.00197) (Oct 2026, opened).
