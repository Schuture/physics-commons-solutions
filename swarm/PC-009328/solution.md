# PC-009328 — Spectral Gaps for Estimating Persistent Betti Numbers of Vietoris–Rips Clique Filtrations

## 1. Exact Definitions and Scope

Following McArdle, Gilyén, and Berta ([arXiv:2209.12887v3](https://arxiv.org/abs/2209.12887), Theorem 1, Table 4, Sec. 5.4, and Appendix C.3.3), given $N$ points in a metric space and distance thresholds $\mu_i \le \mu_j$, let $X_i \subseteq X_j$ be the Vietoris–Rips (VR) clique complexes at thresholds $\mu_i$ and $\mu_j$, with vertex-ordered oriented real chain spaces $C_k(X_i) \subseteq C_k(X_j)$ (canonical orthonormal basis of oriented $k$-simplices). Let:

- $\partial_k^i : C_k(X_i) \to C_{k-1}(X_i)$ and $\partial_{k+1}^j : C_{k+1}(X_j) \to C_k(X_j)$ be the boundary operators;
- $Z := \ker \partial_k^i \subseteq C_k(X_i)$ embedded into $C_k(X_j)$ by zero extension on late simplices $C_k(X_j) \setminus C_k(X_i)$;
- $B := \operatorname{im} \partial_{k+1}^j \subseteq C_k(X_j)$;
- $\Lambda_{\partial_k^i} := \sigma_{\min, >0}(\partial_k^i)$ and $\Lambda_{\partial_{k+1}^j} := \sigma_{\min, >0}(\partial_{k+1}^j)$ (smallest positive singular values);
- $\Lambda_{\Pi\Pi} := 1 - \sigma_{\max, <1}(P_Z P_B)$, where $\sigma_{\max, <1}(P_Z P_B)$ is the largest singular value of the projector product $P_Z P_B$ strictly in $(0,1)$, taking $\Lambda_{\Pi\Pi} = 1$ if no singular value lies in $(0,1)$.

In the QSVT algorithm of `2209.12887v3` (Theorem 1), the circuit depth scales with $\Lambda_{\Pi\Pi}^{-1/2} \min(\Lambda_{\partial_k^i}, \Lambda_{\partial_{k+1}^j})^{-1}$, where the boundary operators enter block-encodings normalized by (Table 4):

- **Direct encoding** ($N$ qubits): $\alpha_{\partial_k^i} = \sqrt{N}$, $\alpha_{\partial_{k+1}^j} = \sqrt{N}$.
- **Compact encoding** ($O(k \log N)$ qubits): $\alpha_{\partial_k^i} = \sqrt{(N+1)(k+1)}$, $\alpha_{\partial_{k+1}^j} = \sqrt{(N+1)(k+2)}$.

(Section 7.2 of `2209.12887v3` hypothetically assumes $\Lambda = \Omega(1/\mathrm{polylog}\,N)$ when assessing polynomial speedups and explicitly leaves the true $N$-dependence of the gap parameters open.)

**Summary of what this submission establishes:** We combine **five exact analytical results** (a universal Hodge–Laplacian characterization of $\Lambda_{\Pi\Pi}$, complete closed-form results for the regular $N$-gon on $S^1$, the $d$-torus grid $\mathbb{Z}_L^d$ at $k=1$, an exact **non-trivial** upper bound for $\Lambda_{\Pi\Pi}$ on $\mathbb{Z}_L^2$ at $k=2$ (assuming $\beta_2^{(m=0)}(X_{L,r_j}) = 1$, verified for $r_j \le 4$), and the full exact positive spectrum of the cross-polytope $O_d$) with **converged numerical benchmarks** on random i.i.d. point clouds on $S^1$ ($k=1$), $S^2$ ($k=1,2$), and flat $T^2$ ($k=1,2$), plus quasi-uniform Fibonacci spheres on $S^2$ ($k=2$). Our core finding is a sharp **regime dichotomy** contradicting any universal $\Omega(1/\mathrm{polylog}\,N)$ expectation:

1. **Macroscopic persistent regime ($\mu_i < \mu_j$ fixed, fixed $k, d$):** $\Lambda_{\partial_k^i}$ and $\Lambda_{\partial_{k+1}^j}$ grow as $\Theta(\sqrt{N})$ (so direct/compact normalized thresholds are $\Theta(1)$), and $\Lambda_{\Pi\Pi} \to \Theta(1)$ (specifically governed by the continuum $\ell_2$ cycle-energy ratio, scaling as $1 - \sqrt{1 - (\mu_i/\mu_j)^{(d+2)k}}$ at small angles).
2. **Birth/connectivity-to-macroscopic persistent regime ($\mu_i$ at lattice or birth scale, $\mu_j = \Theta(1)$):** $\Lambda_{\Pi\Pi}$ decays **polynomially in $N$** as $\Theta(N^{-(1+2/d)})$ on regular lattices ($k=1$), $O(N^{-4})$ on $\mathbb{Z}_L^2$ at $k=2$ (assuming $\beta_2^{(m=0)} = 1$, verified for $r_j \le 4$), and empirically $\tilde{\Theta}(N^{-3})$ on random $S^1$ ($k=1$, fitted slope $-2.907 \pm 0.119$) and $\tilde{\Theta}(N^{-2})$ on random $T^2$ ($k=1$, fitted slope $-2.005 \pm 0.109$), while $\Lambda_{\partial_1^i}$ decays as $\Theta(N^{-1})$ (regular $S^1$), $\Theta(N^{-1/2})$ (regular $T^2$), or $\tilde{\Theta}(N^{-0.68})$ (random $S^1$).
3. **Critical death transition:** On the regular $N$-gon at $r_j = N/3$ ($3 \mid N$), $\Lambda_{\partial_2^{N/3}} = \Theta(N^{-1/2})$ (direct-encoded $\Theta(N^{-1})$); random $S^1$ near $\sqrt{3}$ shows a matching drop in $\min \Lambda_{\partial_2^j}$.
4. **High-degree/high-dimension scaling:** At fixed macroscopic ratio $\mu_i/\mu_j = c \in (0,1)$, $\Lambda_{\Pi\Pi} \sim \frac{1}{2} c^{(d+2)k}$ decays **exponentially** in $k$ and $d$ (proved exactly for $k=1$ on $\mathbb{Z}_L^d$ and bounded above for $k=2$ on $\mathbb{Z}_L^2$ under $\beta_2^{(m=0)} = 1$). For the cross-polytope $O_d$ ($N = 2d$), $\Lambda_{\partial_k}(O_d) = \sqrt{N - 2k}$, dropping to $\sqrt{2} = \Theta(1)$ at $k = d-1$.
5. **Trivial persistence:** For *every* pair of simplicial complexes $X_i \subseteq X_j$ and every $k$, whenever $\beta_k^{i,j} = 0$, we have $\Lambda_{\Pi\Pi} \equiv 1$ identically.

**Note on scope:** We do *not* resolve worst-case or universal asymptotic bounds over arbitrary geometric metric spaces or arbitrary growing-$k$ random point clouds.

---

## 2. Exact Analytical Results

### Theorem 1 (Universal Hodge–Laplacian Characterization of $\Lambda_{\Pi\Pi}$)

Let $X_i \subseteq X_j$ be any finite simplicial complexes and $k \ge 0$. Let $\mathcal{H}_k(X_j) := \ker \partial_k^j \cap \ker (\partial_{k+1}^j)^T = \ker \Delta_k^j$ (dimension $\beta_k(X_j)$), and let $H_j \in \mathbb{R}^{|S_k^j| \times \beta_k(X_j)}$ have orthonormal columns spanning $\mathcal{H}_k(X_j)$. Define the $\beta_k(X_j) \times \beta_k(X_j)$ symmetric PSD contraction
$$G := H_j^T P_Z H_j \qquad (0 \preceq G \preceq I).$$
Then:
1. The singular values of $P_Z P_B$ strictly in $(0,1)$ correspond bijectively (with multiplicity) to the eigenvalues of $G$ strictly in $(0,1)$ via $\sigma = \sqrt{1 - \lambda}$. Hence
   $$\Lambda_{\Pi\Pi} = 1 - \sqrt{1 - \lambda_{\min,\,(0,1)}(G)}$$
   (with $\Lambda_{\Pi\Pi} = 1$ if $G$ has no eigenvalue in $(0,1)$).
2. The number of singular values of $P_Z P_B$ strictly in $(0,1)$ equals $\beta_k^{i,j} - \dim(Z \cap \mathcal{H}_k(X_j)) \le \beta_k^{i,j}$. In particular, **$\beta_k^{i,j} = 0 \implies Z \subseteq B \implies \Lambda_{\Pi\Pi} \equiv 1$**.
3. Equivalently, letting $\iota_* : H_k(X_i) \to H_k(X_j)$ be the inclusion-induced map, $\Lambda_{\Pi\Pi} = 1 - \sqrt{1 - \kappa^{-2}}$ where
   $$\kappa := \max_{\substack{0 \ne h \in P_{\mathcal{H}_k(X_j)}(Z) \ominus (Z \cap \mathcal{H}_k(X_j))}} \frac{\min\{\|z\|_2 : z \in Z,\; [z]_j = [h]\}}{\|h\|_2}$$
   is the largest finite $\ell_2$-cycle-energy ratio between a minimum-norm early cycle representative in $X_i$ and the harmonic (minimum-norm) late representative in $X_j$ (taking $\kappa = 1$, hence $\Lambda_{\Pi\Pi} = 1$, when $P_{\mathcal{H}_k(X_j)}(Z) \ominus (Z \cap \mathcal{H}_k(X_j)) = \{0\}$).

**Proof.** Since $X_i \subseteq X_j$, zero extension maps $Z = \ker \partial_k^i$ into $\ker \partial_k^j$. By the discrete Hodge decomposition on $C_k(X_j)$, $\ker \partial_k^j = B \oplus \mathcal{H}_k(X_j)$ orthogonally (because $\partial_k^j \partial_{k+1}^j = 0$ and $B^\perp = \ker (\partial_{k+1}^j)^T$). Therefore, on $C_k(X_j)$,
$$P_Z P_B P_Z = P_Z (I - P_{\mathcal{H}_k(X_j)}) P_Z = P_Z - (P_Z H_j)(P_Z H_j)^T.$$
The nonzero eigenvalues of $P_Z P_B P_Z$ equal $\sigma_r^2(P_Z P_B)$, so its eigenvalues in $(0,1)$ are $1 - \lambda_r$ where $\lambda_r \in (0,1)$ are the eigenvalues of $(P_Z H_j)(P_Z H_j)^T$ in $(0,1)$. Since $A A^T$ and $A^T A$ share the same nonzero eigenvalues with multiplicity, setting $A = P_Z H_j$ gives $A^T A = H_j^T P_Z^2 H_j = H_j^T P_Z H_j = G$, establishing (1). For (2), $z \in Z$ satisfies $P_Z H_j H_j^T z = 0 \iff z \perp \mathcal{H}_k(X_j) \iff z \in Z \cap B$, so $\operatorname{rank}(G) = \operatorname{rank}(P_Z H_j) = \dim Z - \dim(Z \cap B) = \beta_k^{i,j}$; meanwhile $\|P_Z h\|_2^2 = \|h\|_2^2 \iff h \in Z$, so the $1$-eigenspace of $G$ has dimension $\dim(Z \cap \mathcal{H}_k(X_j))$. Subtracting gives $n_{(0,1)}(P_Z P_B) = \beta_k^{i,j} - \dim(Z \cap \mathcal{H}_k(X_j))$. For (3), write any $z \in Z \ominus (Z \cap B)$ orthogonally as $z = b + h$ ($b \in B, h \in \mathcal{H}_k(X_j) \setminus \{0\}$); then $z \perp (Z \cap \mathcal{H}_k(X_j)) \iff h \perp (Z \cap \mathcal{H}_k(X_j))$, $z$ uniquely minimizes $\|z'\|_2$ over early cycles with $[z']_j = [h]$, and $\|P_{\mathcal{H}_k(X_j)} z\|_2^2 / \|z\|_2^2 = \|h\|_2^2 / \|z\|_2^2 = 1 / (\|z\|_2 / \|h\|_2)^2$. Minimizing over $z$ gives $\lambda_{\min,(0,1)}(G) = \kappa^{-2}$. $\square$

*(Computational payoff: $G$ has size $\beta_k(X_j) \times \beta_k(X_j)$—typically $1\times 1$ or $2\times 2$—allowing exact $\Lambda_{\Pi\Pi}$ computation to $\sim 10^{-14}$ without forming dense $Z^T B$. Verified against exact dense SVD on 30 random complexes across $S^1, S^2, T^2$, $k=1,2$: max error $1.305 \times 10^{-14}$.)*

---

### Theorem 2 (Exact Spectral Gaps of the Regular $N$-gon on $S^1$, $k = 1$)

Place $N \ge 3$ equally spaced vertices on the unit circle $S^1 \subset \mathbb{R}^2$, with chord distance $d(u,v) = 2\sin(\pi |u-v|_N / N)$. Any VR complex is determined by integer bandwidth $r \in \{1, \dots, \lfloor N/2 \rfloor\}$ with edges $\{u,v\}$ iff $1 \le |u-v|_N \le r$; denote it $X_{N,r}$. Let $1 \le r_i \le r_j \le \lfloor N/2 \rfloor$ and define $S(r) := \sum_{d=1}^r d^2 = \frac{r(r+1)(2r+1)}{6}$. Then:

1. **Exact $\Lambda_{\partial_1^{r_i}}$:** For $r_i < N/2$,
   $$\Lambda_{\partial_1^{r_i}} = \min_{1 \le m \le \lfloor N/2 \rfloor} \sqrt{2r_i + 1 - \frac{\sin(\pi m (2r_i+1)/N)}{\sin(\pi m / N)}}.$$
   In particular:
   - Fixed $r_i = O(1)$ as $N \to \infty$: $\sigma_1(1) = \frac{2\pi}{N}\sqrt{S(r_i)}(1 + O(r_i^2/N^2)) = \Theta(r_i^{3/2}/N)$ (direct- and compact-encoded $\Theta(N^{-3/2})$).
   - Fixed physical scale $r_i = \lfloor \alpha_i N \rfloor$ with $\alpha_i \in (0, 1/2)$: $\Lambda_{\partial_1^{r_i}} = \Theta(\sqrt{N})$ (direct/compact $\Theta(1)$).
   - Odd $N$, $r_i = (N-1)/2$ ($K_N$): $\Lambda_{\partial_1} = \sqrt{N}$. Even $N$, $r_i = N/2 - 1$ ($O_{N/2}$): $\Lambda_{\partial_1} = \sqrt{N-2}$. Even $N$, $r_i = N/2$ ($K_N$): $\Lambda_{\partial_1} = \sqrt{N}$.
   *(Numerically verified across all $N=5\dots 120$, $1 \le r_i < (N-1)/2$, and at $N=1000$ for $\alpha = 0.40, 0.45, 0.48, 0.49, 0.495$ that $m=1$ attains the minimum strictly below $(N-1)/2$.)*

2. **Exact $\Lambda_{\Pi\Pi}$ (all $N \ge 3$, all $1 \le r_i \le r_j \le \lfloor N/2 \rfloor$):**
   $$\beta_1^{i,j} = \begin{cases} 1, & r_j < N/3, \\ 0, & r_j \ge N/3, \end{cases} \qquad \Lambda_{\Pi\Pi}(N; r_i, r_j) = \begin{cases} 1 - \sqrt{1 - \dfrac{S(r_i)}{S(r_j)}}, & 1 \le r_i < r_j < N/3, \\[8pt] 1, & r_i = r_j \text{ or } r_j \ge N/3. \end{cases}$$
   Immediate scaling corollaries:
   - Fixed physical scales $r_i = \lfloor \alpha_i N \rfloor, r_j = \lfloor \alpha_j N \rfloor$ with $0 < \alpha_i < \alpha_j < 1/3$: $\Lambda_{\Pi\Pi} \to 1 - \sqrt{1 - (\alpha_i/\alpha_j)^3} = \Theta(1)$.
   - **Scale-separated** $r_i = O(1)$, $r_j = \lfloor \alpha_j N \rfloor$ ($0 < \alpha_j < 1/3$): $\Lambda_{\Pi\Pi} \sim \frac{3 S(r_i)}{4 \alpha_j^3} N^{-3} = \Theta(N^{-3})$.
   - One-step increment $r_j = r_i + 1$, $r_i \to \infty$: $\Lambda_{\Pi\Pi} = 1 - \sqrt{3/r_i} + O(r_i^{-3/2}) \to 1$.

3. **Critical death bound on $\Lambda_{\partial_2^{r_j}}$ at $r_j = N/3$ ($N = 3q \ge 9$):**
   $$\Lambda_{\partial_2^{N/3}}(N) \le \sqrt{\frac{18 q}{(q+1)(2q+1)}} = \frac{3\sqrt{3}}{\sqrt{N}}\left(1 - \frac{9}{4N} + O(N^{-2})\right) = O(N^{-1/2})$$
   (direct/compact $O(N^{-1})$). At $r_j = (N-1)//2$: for odd $N$, $X_{N, (N-1)/2}$ is the 2-skeleton of $K_N$, giving $\Lambda_{\partial_2} = \sqrt{N}$; for even $N \ge 6$, $G_{N, N/2-1} \cong O_{N/2}$ (complete graph minus antipodal matching; at $N=4$, $C_4$ has no triangles), so by Theorem 5 below, $\Lambda_{\partial_2} = \sqrt{N-4}$.

**Proof.** Changing from canonical vertex-ordered edges to the cyclic orientation basis $e_{u,d} = (u, u+d \bmod N)$ ($u \in \mathbb{Z}_N$, $1 \le d \le r < N/2$) is a diagonal sign (orthogonal) transformation preserving all singular values of $\partial_1^i, \partial_2^j,$ and $P_Z P_B$. Because $\mathbb{Z}_N$ acts by cyclic shifts, the unitary DFT $|\hat{m}, d\rangle = N^{-1/2} \sum_{u=0}^{N-1} \omega^{mu} |e_{u,d}\rangle$ ($\omega = e^{2\pi i/N}$, $m = 0, \dots, N-1$) block-diagonalizes all three operators.

(1) In mode $m$, $\widehat{\partial_1^{r_i}}(m) = (\omega^{-md} - 1)_{d=1}^{r_i}$, whose squared norm is $\sum_{d=1}^{r_i} 4\sin^2(\pi m d/N) = 2r_i + 1 - \frac{\sin(\pi m (2r_i+1)/N)}{\sin(\pi m/N)}$ for $m \ne 0$ (and $0$ for $m=0$). Taking the minimum over $1 \le m \le \lfloor N/2 \rfloor$ (by $m \leftrightarrow N-m$ symmetry) gives (1). At $r_i = (N-1)/2$ (odd $N$), $\sin(\pi m) = 0$ gives $\sqrt{N}$; at $r_i = N/2 - 1$ (even $N$), $\sin(\pi m - \pi m/N) = (-1)^{m+1}\sin(\pi m/N)$ gives $\sqrt{N-2}$ for odd $m$ and $\sqrt{N}$ for even $m$. For $K_N$ ($r_i = N/2$, even $N$), $L_0(K_N) = NI - \mathbf{1}\mathbf{1}^T$ has nonzero eigenvalue $N$.

(2) If $r_i = r_j$, $\Lambda_{\Pi\Pi} = 1$ trivially. If $r_j = N/2$ (even $N \ge 4$), $X_{N, r_j} = \Delta_{N-1}$ is contractible so $\beta_1^{i,j} = 0$ and $\Lambda_{\Pi\Pi} = 1$ by Theorem 1. Now assume $r_i < r_j < N/2$ (so $r_j \ge 2$ and $N \ge 5$). For each mode $m$, the non-wrap triangles $(u, u+1, u+d)$ ($2 \le d \le r_j$) are all present in $X_{N, r_j}$ and contribute $\mathbf{e}_1 + \omega^{-m}\mathbf{e}_{d-1} - \mathbf{e}_d \in B_m$. By induction on $d$, $\mathbf{e}_d \equiv (1 + \omega^{-m} + \dots + \omega^{-m(d-1)})\mathbf{e}_1 \pmod{B_m}$.
- For $m \ne 0$ ($\omega^{-m} \ne 1$): any $x \in \mathbb{C}^{r_j}$ satisfies $x \equiv \left(\sum_{d=1}^{r_j} \frac{\omega^{-md}-1}{\omega^{-m}-1} x_d\right)\mathbf{e}_1 \pmod{B_m}$, which vanishes iff $x \in \ker \widehat{\partial_1^{r_j}}(m)$. Since $B_m \subseteq \ker \widehat{\partial_1^{r_j}}(m)$, we have $B_m = \ker \widehat{\partial_1^{r_j}}(m) \supseteq Z_m$ for all $m \ne 0$.
- For $m = 0$: $\mathbf{e}_d \equiv d\mathbf{e}_1 \pmod{B_0}$. If $r_j \ge N/3$, let $a = \lfloor N/3 \rfloor, b = \lfloor (N+1)/3 \rfloor, c = \lceil N/3 \rceil$; then $1 \le a \le b \le c \le r_j$ and $a+b+c = N$, so the wrap-around triangle $(0, a, a+b)$ lies in $X_{N, r_j}$ and gives an $m=0$ vector proportional to $\mathbf{e}_a + \mathbf{e}_b + \mathbf{e}_c \equiv N\mathbf{e}_1 \pmod{B_0}$. Thus $\mathbf{e}_1 \in B_0$, so $B_0 = \mathbb{C}^{r_j} \supseteq Z_0$, $\beta_1(X_{N,r_j}) = 0$, and $\Lambda_{\Pi\Pi} = 1$. If $r_j < N/3$, no wrap-around triple exists (since $a+b+c \le 3r_j < N$), and every non-wrap triangle $(u, u+d_1, u+d_2)$ yields $\mathbf{e}_{d_1} + \mathbf{e}_{d_2-d_1} - \mathbf{e}_{d_2} \perp u := (1, 2, \dots, r_j)^T$. Hence $B_0 = u^\perp$, $\mathcal{H}_1(X_{N, r_j})$ is $1$-dimensional spanned by $h = u / \sqrt{S(r_j)}$ in mode $m=0$, $Z_0 = \mathbb{C}^{r_i} \oplus 0$, and $G = \|P_Z h\|_2^2 = S(r_i) / S(r_j) \in (0,1)$. Theorem 1 yields (2).

(3) At $N = 3q$ and $r_j = q$, the unique wrap-around triangle orbit is the equilateral triangle $(u, u+q, u+2q)$ (orbit size $q$, stabilizer $\mathbb{Z}_3$), whose normalized $m=0$ Fourier column is $v = \sqrt{3}\,\mathbf{e}_q$. All non-wrap triangle columns lie in $u^\perp$. With unit vector $\hat{u} = u/\sqrt{S(q)}$, we obtain $\Lambda_{\partial_2^{N/3}} \le \sigma_{\min}(\widehat{\partial_2^{N/3}}(0)) \le \|\widehat{\partial_2^{N/3}}(0)^T \hat{u}\|_2 = |v^T \hat{u}| = \frac{\sqrt{3} q}{\sqrt{S(q)}} = \sqrt{\frac{18 q}{(q+1)(2q+1)}}$. $\square$

*Exact numerical verification:* Matches exact dense SVD across all $N=6\dots 15$ and all $1 \le r_i \le r_j \le \lfloor N/2 \rfloor$ (including $K_N$) with max error $2.220 \times 10^{-15}$, and across $N=9,10,12,15,18$ with $1 \le r_i \le 3$, $r_i \le r_j < N/2$ with max error $1.776 \times 10^{-15}$. Exact Fourier values up to $N=360$ at $r_j = N/3$ confirm tightness of the upper bound (ratio to the Schur complement $|v^T\hat{u}|/\sqrt{1 + \|(D_0^{\mathrm{nw}})^+ v_\perp\|_2^2}$ is $0.999993$ at $N=360$; $\Lambda_{\partial_2^{N/3}}\sqrt{N} = 5.1028 \to 3\sqrt{3} = 5.1962$).

| Regular $N$-gon regime | $N$ | $\Lambda_{\partial_1^i}$ | $\Lambda_{\partial_2^j}$ | $\Lambda_{\Pi\Pi}$ | Direct $\Lambda_{\partial_1^i}/\sqrt{N}$ |
|---|---:|---:|---:|---:|---:|
| Fixed deg $(1,2)$ | $120$ ($60$ for $\partial_2$) | $0.052354$ | $1.000000$ | $0.105573$ | $0.004779$ |
| Fixed deg $(2,3)$ | $120$ ($60$ for $\partial_2$) | $0.117035$ | $1.234516$ | $0.198216$ | $0.010684$ |
| Fixed phys $(0.15N, 0.25N)$ | $400$ ($60$ for $\partial_2$) | $4.1722$ | $2.7201$ | $0.115775$ (lim $0.114562$) | $0.20861$ |
| Fixed phys $(0.10N, 0.30N)$ | $400$ | $2.3138$ | — | $0.019164$ (lim $0.018693$) | $0.11569$ |
| Scale-sep $(1, N/4)$ | $96, 128, 192, 256$ | $\Theta(N^{-1})$ | $\Theta(N^{1/2})$ | $1.02\text{e-}4,\,4.37\text{e-}5,\,1.32\text{e-}5,\,5.59\text{e-}6$ | $\Theta(N^{-3/2})$ |
| Crit. death $r_j = N/3$ | $90, 120, 180, 240$ | — | $0.5126,\,0.4507,\,0.3739,\,0.3266$ | $1$ ($\beta_1^{i,j}=0$) | $\Lambda_{\partial_2^j}\sqrt{N}\!\to\!3\sqrt{3}$ |
| Crit. death $r_j = N/3 + 1$ | $90, 120, 180, 240$ | — | $1.4718,\,1.3164,\,1.1151,\,0.9858$ | $1$ ($\beta_1^{i,j}=0$) | $\Theta(N^{-1})$ |

*(In scale-separated $(1, N/4)$, $\Lambda_{\Pi\Pi}\cdot N^3 = 90.28, 91.66, 93.07, 93.79 \to 96$.)*

---

### Theorem 3 (Exact $\Lambda_{\Pi\Pi}$ on the Flat $d$-Torus Grid $\mathbb{Z}_L^d$, $k = 1$)

Let $V = \mathbb{Z}_L^d$ ($N = L^d$) with toroidal $\ell_\infty$ distance, and let $1 \le r_i < r_j < L/3$ be integers (so $r_j \ge 2$). Then $\beta_1^{i,j} = d$ and
$$\Lambda_{\Pi\Pi}(\mathbb{Z}_L^d, k=1; r_i, r_j) = 1 - \sqrt{1 - \frac{r_i(r_i+1)(2r_i+1)^d}{r_j(r_j+1)(2r_j+1)^d}}.$$
(The same proof applies to any $\ell_p$ metric with $r_i \ge 1$, $r_j \ge 2^{1/p}$, and $r_j < L/3$, replacing the fraction by $S_1(r_i)/S_1(r_j)$ where $S_1(r) = \sum_{v \in D_r^+} v_1^2$.)

**Proof.** Apply the $d$-dimensional unitary DFT on $\mathbb{Z}_L^d$ with character $\omega^v = \exp(2\pi i\, m\cdot v / L)$, indexing edge orbits by the positive half-ball $D_r^+ = \{v \in [-r,r]^d : v >_{\mathrm{lex}} 0\}$. Setting $\tilde{\mathbf{e}}_{-v} = -\omega^{-v}\tilde{\mathbf{e}}_v$, every triangle $(0, u, v)$ with $u, v, v-u \in D_{r_j}$ contributes $\tilde{\mathbf{e}}_u + \omega^u \tilde{\mathbf{e}}_{v-u} - \tilde{\mathbf{e}}_v \in B_m$. For any coordinate pair $a \ne b$, the unit-square triangles $(0, \mathbf{e}_a, \mathbf{e}_a+\mathbf{e}_b)$ and $(0, \mathbf{e}_b, \mathbf{e}_a+\mathbf{e}_b)$ yield $(\omega_b - 1)\tilde{\mathbf{e}}_{\mathbf{e}_a} \equiv (\omega_a - 1)\tilde{\mathbf{e}}_{\mathbf{e}_b} \pmod{B_m}$. Inducting on $\|v\|_1$ by peeling off signed basis vectors $\pm \mathbf{e}_a$ (which stays inside the $\ell_\infty$ or $\ell_p$ ball $D_{r_j}$) gives, for $m \ne 0$, $\tilde{\mathbf{e}}_v \equiv (\omega^v - 1)\mathbf{g} \pmod{B_m}$ where $\mathbf{g} = \tilde{\mathbf{e}}_{\mathbf{e}_a}/(\omega_a - 1)$ for any $a$ with $\omega_a \ne 1$. Hence $B_m = \ker \widehat{\partial_1^{r_j}}(m) \supseteq Z_m$ for all $m \ne 0$. For $m = 0$, the same induction gives $\tilde{\mathbf{e}}_v \equiv \sum_{a=1}^d v_a \tilde{\mathbf{e}}_{\mathbf{e}_a} \pmod{B_0}$. Because $r_j < L/3$, every triangle lifts to a closed Euclidean triangle in $\mathbb{Z}^d$, so $B_0 = \{u^{(1)}, \dots, u^{(d)}\}^\perp$ where $u^{(a)}_v = v_a$. By coordinate sign-flip and permutation symmetries of $D_r^+$ (pairs with $v_a > 0$ match across $\pm v_b$ for $b \ne a$, and $v_a = 0$ vanishes), the vectors $u^{(1)}, \dots, u^{(d)}$ are mutually orthogonal with squared norm $S_1(r) = \frac{1}{2}\sum_{v \in [-r,r]^d} v_1^2 = (2r+1)^{d-1}\sum_{a=1}^r a^2 = \frac{r(r+1)(2r+1)^d}{6}$ (for $\ell_\infty$). Thus $G = \frac{S_1(r_i)}{S_1(r_j)} I_d$ on the $d$-dimensional harmonic space, and Theorem 1 gives the result. $\square$

**Scaling consequences:**
- Scale-separated $r_i = O(1)$, $r_j = \lfloor \alpha_j L \rfloor$ ($\alpha_j \in (0,1/3)$): $\Lambda_{\Pi\Pi} = \Theta(r_j^{-(d+2)}) = \Theta(N^{-(1+2/d)})$ ($N^{-3}$ for $d=1$, $N^{-2}$ for $d=2$, $N^{-5/3}$ for $d=3$).
- Fixed macroscopic scales $\alpha_i < \alpha_j < 1/3$: $\Lambda_{\Pi\Pi} \to 1 - \sqrt{1 - (\alpha_i/\alpha_j)^{d+2}} = \Theta(1)$ (exponentially small in $d$ at fixed $\alpha_i/\alpha_j < 1$).
- **Exact verification:** $\mathbb{Z}_L^2$ matches exact dense SVD at $L=7$ ($\ell_2$ and $\ell_\infty$) to $0.00\text{e+}00$, and 2D DFT at $L=8\dots 20$ to $\le 4.44 \times 10^{-16}$; on $\mathbb{Z}_7^3$ ($\ell_\infty, r_i=1, r_j=2$), $S_1(1)=9, S_1(2)=125$ and ranks match on all 5 tested modes. For $T^2$ ($\ell_\infty, r_i=1, r_j=\lfloor L/4\rfloor$), $\Lambda_{\Pi\Pi}\cdot N^2 = 453.6, 475.0, 505.7, 532.3 \to 576$ at $N = 1024, 1600, 3600, 10000$.
- **Boundary-gap contrast with $S^1$:** 2D DFT on $\mathbb{Z}_L^2$ ($\ell_2$) at fixed lattice scale $r_i=1, r_j=1.5, 2.0, 2.5$ ($L=9,12,15,18$) gives $\Lambda_{\partial_1^1} = \Theta(L^{-1}) = \Theta(N^{-1/2})$ *and* $\Lambda_{\partial_2^j} = \Theta(L^{-1}) = \Theta(N^{-1/2})$ (e.g., $L\cdot\Lambda_{\partial_2^{1.5}} = 3.603, 3.614, 3.619, 3.621$), unlike 1D where fixed $r_j \ge 2$ gives $\Lambda_{\partial_2^j} = \Theta(1)$.

---

### Theorem 4 (Exact $m=(0,0)$ Mode Formula and Upper Bound on $\Lambda_{\Pi\Pi}$ for $\mathbb{Z}_L^2$ at $k = 2$, $\ell_\infty$)

For $V = \mathbb{Z}_L^2$ ($N = L^2$) with toroidal $\ell_\infty$ distance and $1 \le r_i < r_j < L/3$, assume $\beta_2^{(m=0)}(X_{L,r_j}) = 1$ (verified numerically for $r_j = 1,2,3,4$). Then
$$\Lambda_{\Pi\Pi}(\mathbb{Z}_L^2, k=2; r_i, r_j) \le 1 - \sqrt{1 - \left(\frac{r_i(r_i+1)(5r_i^2+5r_i+2)}{r_j(r_j+1)(5r_j^2+5r_j+2)}\right)^2} = O\!\left(\left(\frac{r_i}{r_j}\right)^8\right).$$
In particular, for $r_i = O(1)$ and $r_j = \lfloor \alpha_j L \rfloor$ ($\alpha_j \in (0,1/3)$), $\Lambda_{\Pi\Pi} = O(N^{-4})$. Equality holds whenever $\beta_2(X_{L,r_j}) = 1$ (verified exhaustively across all nonzero Fourier modes at $L=7, r_j=2$).

**Proof.** Because $r_j < L/3$, triangles and tetrahedra lift without wrap-around to $\mathbb{Z}^2$. In the $m=(0,0)$ Fourier block, define the signed twice-area 2-chain $a_r$ assigning $\det(p_1, p_2)$ to each canonical triangle orbit $((0,0), p_1, p_2)$ (min lex vertex at $0$).
- **Closed ($\widehat{\partial_3^r}(0)^T a_r = 0$):** For any tetrahedron $(p_0,p_1,p_2,p_3)$, evaluating $\det$ on its four faces vanishes identically by the linear identity $\det(p_2-p_1, p_3-p_1) - \det(p_2-p_0, p_3-p_0) + \det(p_1-p_0, p_3-p_0) - \det(p_1-p_0, p_2-p_0) = 0$.
- **Co-closed ($\widehat{\partial_2^r}(0) a_r = 0$):** The coefficient of canonical edge $((0,0), p)$ is $\sum_{q \in B_\infty(0,r) \cap B_\infty(p,r)} \det(p, q) = \det(p, \sum_q q)$ (including $q=0,p$ adds $0$). The reflection $q \mapsto p - q$ is an involution of $B_\infty(0,r) \cap B_\infty(p,r)$, so $\sum_q q = \frac{|B_\infty(0,r)\cap B_\infty(p,r)|}{2} p$, giving $\det(p, c p) = 0$.

Thus $a_{r_j} \in \mathcal{H}_2^{(m=0)}(X_{L,r_j})$ *and* its restriction $a_{r_i} = a_{r_j}|_{X_{L,r_i}}$ lies in $Z_0 = \ker \widehat{\partial_2^{r_i}}(0)$ (so $P_Z a_{r_j} = a_{r_i}$). Writing $S_{\mathrm{area}}(r) := \|a_r\|_2^2 = \frac{1}{6}\sum_{\substack{u_x,v_x \in [-r,r]\\ |u_x-v_x|\le r}} \sum_{\substack{u_y,v_y \in [-r,r]\\ |u_y-v_y|\le r}} (u_x v_y - u_y v_x)^2$, let $M_2(r) = \sum_{a,b\in[-r,r],\,|a-b|\le r} a^2 = 2\sum_{a=1}^r a^2(2r+1-a) = \frac{r(r+1)(5r^2+5r+2)}{6}$ and $M_{11}(r) = \sum ab$. The bijection $(a,b)\mapsto(a,a-b)$ gives $\sum(a-b)^2 = M_2(r)$, hence $M_{11}(r) = \frac{1}{2}M_2(r)$ and $S_{\mathrm{area}}(r) = \frac{1}{6}(2M_2^2 - 2M_{11}^2) = \frac{1}{4}M_2(r)^2$. Since $P_Z$ is translation-invariant (block-diagonal across Fourier modes) and $\dim \mathcal{H}_2^{(m=0)}(X_{L,r_j}) = 1$, the normalized vector $\hat{a}_{r_j} = a_{r_j}/\|a_{r_j}\|_2$ is an exact eigenvector of $G = H_j^T P_Z H_j$ with eigenvalue $\|P_Z \hat{a}_{r_j}\|_2^2 = S_{\mathrm{area}}(r_i)/S_{\mathrm{area}}(r_j) = (M_2(r_i)/M_2(r_j))^2 \in (0,1)$. By Theorem 1, $\lambda_{\min,(0,1)}(G) \le (M_2(r_i)/M_2(r_j))^2$, yielding the stated upper bound (and equality whenever all nonzero Fourier modes have $\beta_2(m) = 0$). $\square$

*(Verified numerically via `check_torus_k2.py` for $r_j = 1,2,3,4$: `b2_m0 = 1`, `cos_area = 1.000000`, and exact match for $(1,2) \to 7.843258\text{e-}3$, $(1,3) \to 5.204268\text{e-}4$, $(1,4) \to 6.920655\text{e-}5$; all nonzero Fourier modes at $L=7, r_j=2$ have $\beta_2(m) = 0$.)*

---

### Theorem 5 (Exact Full Positive Spectrum of the Cross-Polytope $O_d$)

Take the $N = 2d$ points $\{\pm \mathbf{e}_1, \dots, \pm \mathbf{e}_d\} \subset S^{d-1} \subset \mathbb{R}^d$ ($d \ge 2$). At $\mu = \sqrt{2}$, the VR complex is the cross-polytope boundary $O_d \simeq S^{d-1}$ ($\beta_{d-1} = 1$, all other reduced $\tilde{\beta}_k = 0$). For every $1 \le k \le d-1$, the positive eigenvalues of $(\partial_k)^T \partial_k$ are
$$\{2m : m = d-k,\, d-k+1,\, \dots,\, d\}, \qquad \text{mult}(2m) = \binom{d}{m}\binom{m-1}{m - (d-k)}.$$
In particular:
$$\Lambda_{\partial_k}(O_d) = \sqrt{2(d - k)} = \sqrt{N - 2k}, \qquad \Lambda_{\partial_{k+1}}(O_d) = \sqrt{2(d - k - 1)} = \sqrt{N - 2k - 2}\;\;(k \le d-2).$$
At $k = d-1$, $\Lambda_{\partial_{d-1}}(O_d) = \sqrt{2} = \Theta(1)$ (direct $\sqrt{2/N}$, compact $\sqrt{2/((N+1)d)} = \Theta(N^{-1})$).

**Proof.** $O_d$ is the $d$-fold simplicial join $(S^0)^{*d}$, so its augmented chain complex is $\widetilde{C}_k(O_d) \cong \bigoplus_{a_1+\dots+a_d=k+1} V_{a_1}\otimes\dots\otimes V_{a_d}$ where $V_0 = \mathrm{span}(\emptyset)$, $V_1 = \mathrm{span}(v_+, v_-)$, $d(v_\pm) = \emptyset$, and $\tilde{\partial}$ carries standard Koszul signs. Diagonalize $V_1 = \mathrm{span}(\hat{u}, \hat{w})$ with $\hat{u} = (v_+ + v_-)/\sqrt{2}$, $\hat{w} = (v_+ - v_-)/\sqrt{2}$, so $d(\hat{u}) = \sqrt{2}\,\emptyset$ and $d(\hat{w}) = 0$. Fix the subset $W$ of $w = k+1-j$ slots carrying $\hat{w}$ ($0 \le j \le k+1$); the remaining $m := d - w = d - k - 1 + j$ slots carry $j$ copies of $\hat{u}$ and $m-j$ copies of $\emptyset$. Moving the $W$-slots to the right via the graded Koszul permutation introduces a diagonal sign factor $(-1)^{\#\{(p \in W,\, q \in U):\, p < q\}}$ (where $U$ is the set of $j$ slots carrying $\hat{u}$; orthogonal, hence spectrum-preserving), after which $\tilde{\partial}$ acts on the $m$ active slots as $\sqrt{2}$ times the augmented boundary operator of the $(m-1)$-simplex $\Delta_{m-1}$ at degree $j-1$ (since $d(\hat{w}) = 0$ and the parity of the number of degree-$1$ factors strictly before any active slot matches its position among the active slots once $W$ is moved past $U$). Because $\Delta_{m-1}$ has total augmented Laplacian $\widetilde{\Delta}(\Delta_{m-1}) = m I$ (from $\tilde{\Delta}_0 = 1$ on both $\emptyset$ and $v$, with Koszul cross-terms canceling), $\Delta_k^{\mathrm{down}} = \tilde{\partial}_k^T \tilde{\partial}_k$ acts as $2m I$ on the $\operatorname{im}(\tilde{\partial}_{j-1}^T)$ subspace of dimension $\operatorname{rank}(\tilde{\partial}_{j-1}^{\Delta_{m-1}}) = \binom{m-1}{j-1}$ (for $j \ge 1$; $0$ for $j=0$). Counting $\binom{d}{m}$ choices of active slots gives the exact spectrum and multiplicities (and for $k \ge 1$, $\tilde{\partial}_k = \partial_k$). $\square$

*(Verified to machine precision for all $d = 3,4,5,6$ and all $1 \le k \le d-1$.)*

---

## 3. Numerical Scaling Benchmarks on Random and Quasi-Uniform Point Clouds

All computations used `vr_gaps.py` (exact Hodge–Laplacian $G = H_j^T P_Z H_j$ + exact `eigh` on the smaller Gram matrix for $\Lambda_{\partial_k^i}, \Lambda_{\partial_{k+1}^j}$, tolerance `tol_eig = 1e-11` for squared Gram eigenvalues and `tol = 1e-9` for singular values), running single-threaded (`OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1`). Every benchmark suite cross-checked its first $(N, \text{seed}=0)$ instance against direct dense SVD `gaps_dense` to $< 10^{-9}$ (and independent 30-instance cross-check achieved max error $1.305 \times 10^{-14}$). Log-log OLS slopes report **all $N$ / drop-first $N$ / drop-last $N$** to expose finite-size drift.

### 3.1 Fixed Physical Scales (Macroscopic Persistent Regime)

#### $S^1$ ($k=1$), $(\mu_i, \mu_j) = (0.7, 1.2)$, 25 seeds, $N = 24 \dots 84$ (continuum uniform-density limit: $\Lambda_{\Pi\Pi}^{\mathrm{cont}} = 1 - \sqrt{1 - (\arcsin 0.35 / \arcsin 0.6)^3} = 0.08982$)

| $N$ | pers | $\Lambda_{\partial_1^i}$ med [IQR] (min) | $\Lambda_{\partial_2^j}$ med [IQR] (min) | $\Lambda_{\Pi\Pi}^{\mathrm{nt}}$ med [IQR] (min) | $\Lambda_{\partial_1^i}/\sqrt{N}$ | $\Lambda_{\partial_2^j}/\sqrt{N}$ |
|---:|---:|---:|---:|---:|---:|---:|
| 24 | 0.08 | 0.4239 [0.3147,0.5474] (0.2580) | 1.2108 [1.0836,1.3456] (1.0553) | 0.07803 [0.07645,0.07962] (0.07486) | 0.0865 | 0.2471 |
| 32 | 0.64 | 0.5108 [0.4566,0.6058] (0.2178) | 1.2791 [1.1982,1.4258] (1.0448) | 0.06693 [0.05539,0.07421] (0.05025) | 0.0903 | 0.2261 |
| 40 | 0.80 | 0.5407 [0.4957,0.6340] (0.3286) | 1.5274 [1.3788,1.6644] (1.0562) | 0.06862 [0.05883,0.07426] (0.04215) | 0.0855 | 0.2415 |
| 48 | 0.84 | 0.6482 [0.5677,0.6826] (0.2115) | 1.6369 [1.5393,1.7352] (1.0939) | 0.06636 [0.05729,0.07572] (0.04092) | 0.0936 | 0.2363 |
| 60 | 0.96 | 0.7709 [0.6916,0.8319] (0.5635) | 2.0025 [1.8477,2.1075] (1.4588) | 0.07129 [0.06159,0.07472] (0.03272) | 0.0995 | 0.2585 |
| 72 | 1.00 | 0.8907 [0.7553,0.9423] (0.4857) | 2.1294 [2.0550,2.3007] (1.5988) | 0.07461 [0.05907,0.07886] (0.03261) | 0.1050 | 0.2509 |
| 84 | 1.00 | 1.0033 [0.9314,1.0726] (0.7796) | 2.4861 [2.3183,2.5626] (1.9535) | 0.07370 [0.07056,0.08044] (0.04758) | 0.1095 | 0.2713 |

- Slopes (all / drop-first / drop-last): $\Lambda_{\partial_1^i}$: $+0.695\pm0.039$ / $+0.738\pm0.048$ / $+0.673\pm0.048$; $\Lambda_{\partial_2^j}$: $+0.590\pm0.044$ / $+0.664\pm0.036$ / $+0.556\pm0.051$; $\Lambda_{\Pi\Pi}^{\mathrm{nt}}$: $+0.006\pm0.060$ / $+0.119\pm0.033$ / $-0.019\pm0.079$.
- **Interpretation:** $\Lambda_{\Pi\Pi}^{\mathrm{nt}}$ plateaus at $\Theta(1)$ slightly below the regular-grid continuum value $0.0898$ (finite-$N$ random density fluctuations raise $\kappa^2$ by Cauchy–Schwarz); $\Lambda_{\partial_1^i}/\sqrt{N}$ climbs smoothly toward the regular-$N$-gon constant $0.1375$. Similarly for $(\mu_i,\mu_j)=(0.5,1.0)$ ($N=32\dots 112$, 25 seeds, $\Lambda_{\Pi\Pi}^{\mathrm{cont}}=0.05787$): at $N=96, 112$ ($\text{pers}=1.00$), $\Lambda_{\Pi\Pi}^{\mathrm{nt}} = 0.04596$ (min $0.02362$) and $0.04532$ (min $0.01665$), $\Lambda_{\partial_2^j}$ slope $= +0.551\pm0.033$ (drop-last $+0.524\pm0.035$).

#### Flat torus $T^2 = [0,1)^2$ ($k=1$, $\beta_1=2$), $(\mu_i,\mu_j)=(0.20, 0.30)$ ($\Lambda_{\Pi\Pi}^{\mathrm{cont}} = 1 - \sqrt{1 - (2/3)^4} = 0.10419$)

Main run ($N=24\dots 84$, 20 seeds) + extended run ($N=72\dots 112$, 15 seeds):

| $N$ (run) | pers | $\Lambda_{\partial_1^i}$ med (min) | $\Lambda_{\partial_2^j}$ med (min) | $\Lambda_{\Pi\Pi}^{\mathrm{nt}}$ med (min) |
|---:|---:|---:|---:|---:|
| 24 (m) | 0.15 | 0.4060 (0.2311) | 0.9475 (0.6327) | 0.08488 (0.05548) |
| 32 (m) | 0.55 | 0.3688 (0.2057) | 0.7383 (0.4769) | 0.07872 (0.05015) |
| 40 (m) | 0.80 | 0.3845 (0.2009) | 0.6179 (0.4138) | 0.06935 (0.03784) |
| 48 (m) | 1.00 | 0.4706 (0.2755) | 0.4971 (0.3071) | 0.04248 (0.02863) |
| 60 (m) | 1.00 | 0.6436 (0.4323) | 0.4236 (0.2283) | 0.05183 (0.02564) |
| 72 (m / ext) | 1.00 | 0.8100 / 0.7517 | 0.4925 / 0.3355 | 0.06348 / 0.06150 |
| 84 (m / ext) | 1.00 | 0.9208 / 0.9525 | 0.4648 / 0.5635 | 0.06890 / 0.07373 |
| 96 (ext) | 1.00 | 1.0063 (0.6237) | 0.5563 (0.2393) | 0.07255 (0.05102) |
| 112 (ext) | 1.00 | 1.1758 (1.0150) | 0.7591 (0.4040) | 0.08352 (0.05613) |

- **Non-monotonic crossover warning:** Fitting $\Lambda_{\partial_2^j}$ only on $N=24\dots 84$ would have falsely yielded a *negative* slope ($-0.590\pm0.116$)! Extending to $N=96, 112$ cleanly reveals the 2D coverage transition bottom near $N=60\text{--}72$, after which $\Lambda_{\partial_2^j}$ turns upward ($0.42 \to 0.76$) and $\Lambda_{\Pi\Pi}^{\mathrm{nt}}$ climbs monotonically from $0.0425$ toward $0.1042$ ($0.0835$ at $N=112$, min $0.0561$).

#### $S^2$ ($k=1$ transient, and $k=2$ true $H_2$ void, death $\sqrt{8/3} \approx 1.633$)

- **Random i.i.d. $S^2$, $k=1$, $(0.8, 1.2)$, 20 seeds ($N=16\dots 60$):** Transient $H_1$ cycles peak at $N=32$ ($\text{pers}=0.35$, $\Lambda_{\Pi\Pi}^{\mathrm{nt}} = 0.0674$) and vanish by $N=60$ ($\text{pers}=0.00 \implies \Lambda_{\Pi\Pi} \equiv 1$); $\Lambda_{\partial_2^j}$ dips at $N=48$ ($0.4841$) and rebounds at $N=60$ ($0.6806$).
- **Random i.i.d. $S^2$, $k=2$, $(1.35, 1.58)$, 15 seeds ($N=20\dots 36$; $n_{\mathrm{ok}}=14$ at $N=36$, 1 seed skipped with $|S_2^j| > 2400$):** Coverage for the $H_2$ void emerges at $N=32$ ($\text{pers}=0.47$, $\Lambda_{\Pi\Pi}^{\mathrm{nt}}$ med $0.0658$, min $0.0588$) and $N=36$ ($\text{pers}=0.64$, med $0.0562$, min $0.0346$; $\Lambda_{\Pi\Pi}^{\mathrm{cont}} = 0.1539$ using $(1.35/1.58)^8$). At lower $(\mu_i,\mu_j)=(1.1,1.45)$ ($N\le 40$) and $(1.0,1.50)$ ($N\le 36$), random samples have not yet closed the $H_2$ void ($\text{pers}=0.00\text{--}0.05$).
- **Fibonacci sphere $S^2$, $k=2$ (quasi-uniform, $\text{pers}=1.00$):**
  - $(1.05, 1.45)$ ($N=24\dots 44$, $\Lambda_{\Pi\Pi}^{\mathrm{cont}}=0.03855$): $\Lambda_{\partial_3^j}$ climbs $1.103 \to 1.493$ (drop-first slope $+0.464\pm0.016$), $\Lambda_{\Pi\Pi}^{\mathrm{nt}}$ = $0.0206, 0.0162, 0.0112, 0.0133, 0.0191, 0.0190$.
  - $(1.20, 1.50)$ ($N=20\dots 40$, $\Lambda_{\Pi\Pi}^{\mathrm{cont}}=0.08773$): $\Lambda_{\partial_3^j}$ climbs $1.042 \to 1.429$ (drop-first slope $+0.451\pm0.042$), $\Lambda_{\Pi\Pi}^{\mathrm{nt}}$ climbs $0.0249, 0.0247, 0.0354, 0.0502, 0.0667, 0.0684$.
  - Jittered Fibonacci $(0.85, 1.45)$ at $N=40$ (5 seeds, $\text{pers}=1.00$): $\Lambda_{\Pi\Pi}^{\mathrm{nt}}$ med $3.779\text{e-}3$, min $3.650\text{e-}3$ (vs continuum $7.00\text{e-}3$).
- **Random i.i.d. $T^2$, $k=2$, $(0.24, 0.31)$, 15 seeds ($N=24\dots 48$):** Below the $H_2$ formation threshold ($\text{pers}=0.00$, $\Lambda_{\Pi\Pi}\equiv 1$ throughout; $\Lambda_{\partial_2^i}$ decreases $1.211 \to 0.768$).

### 3.2 Birth/Adaptive vs Macroscopic Scale (Polynomial Decay of $\Lambda_{\Pi\Pi}$)

| Suite (all seeds with $\text{pers}=1.00$) | $N$ range | $\mu_i$ med | $\Lambda_{\partial_1^i}$ slope | $\Lambda_{\Pi\Pi}^{\mathrm{nt}}$ range (med) | $\Lambda_{\Pi\Pi}^{\mathrm{nt}}$ slope (all / drop-1st / drop-last) |
|---|---|---|---:|---|---|
| $S^1$ birth vs $\mu_j=1.0$ (25 seeds; $n_{\mathrm{ok}}=22,23$ at $N=32,48$) | $32\dots 112$ | $0.721\to 0.278$ | $-0.680\pm0.039$ | $1.607\text{e-}1\to 4.861\text{e-}3$ (min $1.873\text{e-}3$) | $-2.907\pm0.119$ / $-2.938\pm0.213$ / $-3.014\pm0.122$ |
| $S^1$ birth vs $\min(1.5, 2\cdot\text{birth})$ (25 seeds; $n_{\mathrm{ok}}=24$ at $N=24$) | $24\dots 128$ | $0.826\to 0.271$ | $-0.570\pm0.038$ | $6.01\text{e-}2\to 3.74\text{e-}2$ (flat for $N\ge 48$) | $-0.220\pm0.138$ / $-0.031\pm0.118$ / $-0.321\pm0.186$ |
| $T^2$ $0.8\sqrt{\ln N/N}$ vs $\mu_j=0.30$ (20 seeds) | $24\dots 96$ | $0.291\to 0.174$ | $-0.092\pm0.061$ | $5.777\text{e-}1\to 3.397\text{e-}2$ (min $1.453\text{e-}2$) | $-2.005\pm0.109$ / $-1.785\pm0.068$ / $-2.079\pm0.134$ |

**Direct empirical test of the universal $(d+2)k$ scaling law** (per-seed OLS regression across all persistent realizations in the small-ratio regime):
- Random $S^1$ ($d=1, k=1$, predicted exponent $+3$): slope of $\log \Lambda_{\Pi\Pi}$ vs $\log(\arcsin(\mu_i/2)/\arcsin(\mu_j/2))$ is **$+3.103$** for $\theta_i/\theta_j < 0.6$ ($n=118$; all $n=145$: $+3.447$).
- Random $T^2$ ($d=2, k=1$, predicted exponent $+4$): slope of $\log \Lambda_{\Pi\Pi}$ vs $\log(\mu_i/\mu_j)$ is **$+4.010$** for $\mu_i/\mu_j < 0.75$ ($n=60$; all $n=120$: $+5.430$, steepened by the $1-\sqrt{1-x}$ curvature near $x=1$).

### 3.3 Near-Death and Past-Death Critical Regimes

- **Random $S^1$, $(0.7, 1.72)$** (just below $\sqrt{3}=1.7321$, 20 seeds, $N=24\dots 60$): $\text{pers}=1.00$ at $N=60$, $\Lambda_{\Pi\Pi}^{\mathrm{nt}}$ med $= 0.01509$ (min $0.00982$; continuum $0.02082$), $\Lambda_{\partial_2^j}$ med $= 2.7456$ (slope $+0.566\pm0.045$).
- **Random $S^1$, $(0.7, 1.74)$** (just above $\sqrt{3}$, 15 seeds, $N=24\dots 48$): finite-sample fluctuations leave $\text{pers}=0.53$ at $N=48$, and $\min \Lambda_{\partial_2^j}$ drops monotonically: $0.2999 \to 0.2362 \to 0.1995 \to 0.1749$ (mirroring the regular $N$-gon $\Theta(N^{-1/2})$ dip at $r_j = N/3$).
- **Random $T^2$, $(0.20, 0.33)$** (near $1/3$, 20 seeds, $N=24\dots 60$): $\text{pers}=1.00$ for $N\ge 48$, $\Lambda_{\Pi\Pi}^{\mathrm{nt}}$ med $= 0.03849$ (min $0.01199$; continuum $0.06990$) at $N=60$.

### 3.4 Direct- and Compact-Encoding Normalized Thresholds at Largest $N$ (Medians)

| Suite | $N$ | $k$ | pers | $\Lambda_{\partial_k^i}$ | Direct $/\sqrt{N}$ | Compact $/\sqrt{(N+1)(k+1)}$ | $\Lambda_{\partial_{k+1}^j}$ | Direct $/\sqrt{N}$ | Compact $/\sqrt{(N+1)(k+2)}$ | $\Lambda_{\Pi\Pi}^{\mathrm{nt}}$ med (min) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $S^1$ fixed $(0.7, 1.2)$ | 84 | 1 | 1.00 | 1.0033 | 0.1095 | 0.0770 | 2.4861 | 0.2713 | 0.1557 | $7.37\text{e-}2$ ($4.76\text{e-}2$) |
| $S^1$ fixed $(0.5, 1.0)$ | 112 | 1 | 1.00 | 0.6670 | 0.0630 | 0.0444 | 2.5350 | 0.2395 | 0.1377 | $4.53\text{e-}2$ ($1.66\text{e-}2$) |
| $S^1$ near-death $(0.7, 1.72)$ | 60 | 1 | 1.00 | 0.7741 | 0.0999 | 0.0701 | 2.7456 | 0.3545 | 0.2030 | $1.51\text{e-}2$ ($9.82\text{e-}3$) |
| $S^1$ birth vs $1.0$ | 112 | 1 | 1.00 | 0.2212 | 0.0209 | 0.0147 | 2.4570 | 0.2322 | 0.1334 | $4.86\text{e-}3$ ($1.87\text{e-}3$) |
| $S^1$ birth vs $2\times$birth | 128 | 1 | 1.00 | 0.2298 | 0.0203 | 0.0143 | 1.6859 | 0.1490 | 0.0857 | $3.74\text{e-}2$ ($2.70\text{e-}2$) |
| $S^2$ rand $(0.8, 1.2)$ | 60 | 1 | 0.00 | 0.7996 | 0.1032 | 0.0724 | 0.6806 | 0.0879 | 0.0503 | $1$ (all) |
| $S^2$ Fib $(1.05, 1.45)$ | 44 | 2 | 1.00 | 0.6550 | 0.0987 | 0.0564 | 1.4930 | 0.2251 | 0.1113 | $1.90\text{e-}2$ ($1.90\text{e-}2$) |
| $S^2$ Fib $(1.20, 1.50)$ | 40 | 2 | 1.00 | 0.9031 | 0.1428 | 0.0814 | 1.4287 | 0.2259 | 0.1116 | $6.84\text{e-}2$ ($6.84\text{e-}2$) |
| $S^2$ rand $(1.35, 1.58)$ | 36 | 2 | 0.64 | 0.6221 | 0.1037 | 0.0590 | 1.1043 | 0.1841 | 0.0908 | $5.62\text{e-}2$ ($3.46\text{e-}2$) |
| $T^2$ fixed $(0.20, 0.30)$ | 112 | 1 | 1.00 | 1.1758 | 0.1111 | 0.0782 | 0.7591 | 0.0717 | 0.0412 | $8.35\text{e-}2$ ($5.61\text{e-}2$) |
| $T^2$ adapt vs $0.30$ | 96 | 1 | 1.00 | 0.6976 | 0.0712 | 0.0501 | 0.5947 | 0.0607 | 0.0349 | $3.40\text{e-}2$ ($1.45\text{e-}2$) |
| $T^2$ near-death $(0.20, 0.33)$ | 60 | 1 | 1.00 | 0.6651 | 0.0859 | 0.0602 | 0.4722 | 0.0610 | 0.0349 | $3.85\text{e-}2$ ($1.20\text{e-}2$) |

*(Full per-seed records and all $N$ values are stored in `data/exact_results.json`, `data/random_results.json`, and `data/followup_results.json`.)*

---

## 4. Prior Work Opened and What Is New

- **McArdle, Gilyén, Berta** ([arXiv:2209.12887v3](https://arxiv.org/abs/2209.12887), revised 2026-03-31; full HTML text read): poses the exact gap-scaling question (Theorem 1, Sec. 5.4, Table 4, Sec. 7.2, App. C.3.3), assuming $\Omega(1/\mathrm{polylog}\,N)$ only hypothetically.
- **Berry et al.** ([arXiv:2209.13581v3](https://arxiv.org/abs/2209.13581); full HTML text scanned): focuses on algorithm improvements for (non-persistent) Betti numbers and gap assumptions; does not compute geometric VR scaling of $\Lambda_{\Pi\Pi}$.
- **Hayakawa, Chen, Hsieh** ([arXiv:2404.15407v2](https://arxiv.org/abs/2404.15407), 2026-06-09; abstract read): quantum walk encoding of combinatorial Laplacians depending on Laplacian gap $\lambda_k$; does not characterize $(\Lambda_{\partial_k^i}, \Lambda_{\partial_{k+1}^j}, \Lambda_{\Pi\Pi})$ for geometric VR filtrations.
- **Black, Maxwell, Nayyeri** ([arXiv:2307.07073](https://arxiv.org/abs/2307.07073); abstract read, Sec. 6 cited in problem entry): worst-case exponentially small ordinary Laplacian gaps, including clique-dense complexes.
- **Botnan, Dong** ([arXiv:2606.02846v2](https://arxiv.org/abs/2606.02846), 2026-08-13; abstract/intro read): Cheeger inequalities for the persistent up $p$-Laplacian $\Delta_{q,p,\mathrm{up}}^{\mathcal{K},\mathcal{L}}$, a different spectral operator from $P_Z P_B$.

**What is new here:** The exact Hodge–Laplacian reduction (Theorem 1), the exact closed-form characterization of $\Lambda_{\Pi\Pi}$ and boundary gaps on the regular $N$-gon and $\mathbb{Z}_L^d$ flat tori (Theorems 2–4), the explicit full-spectrum join derivation for $O_d$ (Theorem 5), and converged random point-cloud benchmarks demonstrating both the $\Theta(1)$ macroscopic regime and the polynomial $\Theta(N^{-(1+2/d)})$ birth-to-macroscopic decay of $\Lambda_{\Pi\Pi}$ governed by the $(d+2)k$ exponent.

---

## 5. Weakest Step and Remaining Open Questions

- **Weakest analytical step:** In Theorem 4 ($\mathbb{Z}_L^2, k=2$), showing that $\hat{a}_{r_j}$ is an exact eigenvector of $G = H_j^T P_Z H_j$ (and thus yields $\lambda_{\min,(0,1)}(G) \le (M_2(r_i)/M_2(r_j))^2$) relies on $\beta_2^{(m=0)}(X_{L,r_j}) = 1$, which we proved only numerically for $r_j \in \{1,2,3,4\}$ (and verified all nonzero modes vanish at $L=7, r_j=2$), not proved for general $r_j < L/3$.
- **Weakest numerical step:** For random i.i.d. $S^2$ at $k=2$, simplex growth limited us to $N \le 36$ (where $\text{pers}=0.64$); for random i.i.d. $T^2$ at $k=2$, $\text{pers}=0$ up to $N=48$. For $S^1$ and $T^2$ at $k=1$, `N` reaches $112$–$128$, so finite-$N$ density fluctuations keep $\Lambda_{\Pi\Pi}$ ~15–30% below the uniform-grid continuum limit (and effective log-log slopes in the birth-vs-fixed runs include modest $1/\ln N$ corrections plus curvature near $\mu_i/\mu_j \approx 1$).
- **Still open:** Rigorous probabilistic bounds on $(\Lambda_{\partial_k^i}, \Lambda_{\partial_{k+1}^j}, \Lambda_{\Pi\Pi})$ for random geometric VR complexes at general $d, k$ (especially $k = \Theta(\mathrm{polylog}\,N)$ and $k = \Theta(N)$), proving $\beta_2(X_{L,r_j}) = 1$ for $\mathbb{Z}_L^2$ ($\ell_\infty, r_j < L/3$) and the exact asymptotic constant of $\Lambda_{\partial_2^{N/3}}$, and testing real-world high-dimensional datasets.

---

## 6. Reproduction Commands

All scripts live in `submission/PC-009328/` and run single-threaded (<1 GB RAM):

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-009328/vr_gaps.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-009328/exact_families.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-009328/check_torus_k2.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-009328/run_random_benchmarks.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-009328/run_followup_benchmarks.py
```
