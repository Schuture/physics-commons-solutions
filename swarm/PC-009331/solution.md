# Eliminating Vertex Weights in `DQC1`-Hard Clique-Laplacian Spectral Estimation (`PC-009331` — Partial Resolution)

## Status and Exact Scope

> **Partial result (Gap #1 closed; Gap #2 open).**
> Problem `PC-009331` asks whether estimating the **full-space** normalized spectral density
> $$F(b) = \frac{\#\{\lambda_i(\Delta_k/(2N)) \le b\}}{\dim C_k(X)}$$
> of an **unweighted** clique-complex Laplacian $\Delta_k(\mathrm{Cl}(\widehat G))/(2N)$ to inverse-polynomial additive error $\epsilon$ and smoothing width $\xi$ is $\mathsf{DQC}_1$-hard. The prior best theorem (Lowe, Kim, Bondesan, and Hayakawa, `arXiv:2607.03278v3`, 4 Dec 2026, Theorem 2) carries **two** gaps relative to `PC-009331`:
> 1. **Gap #1 (vertex weights):** It requires polynomially bounded positive vertex weights $0 < w_i \le \mathrm{poly}(n)$ (via Rayudu's weighted fermion-hardcore universal simulation, `arXiv:2411.03230`).
> 2. **Gap #2 (normalizer):** It normalizes by the low-energy subspace dimension $\dim \mathcal{S}_{\le \eta}$ (Problem 2, `LESD`), rather than the full chain-space dimension $\dim C_k(X)$.
>
> **We completely close Gap #1** — proving $\mathsf{DQC}_1$-hardness of `LESD for TDA`, `LENS for TDA` (with fixed inverse-polynomial state-preparation accuracy), and `NQHP` on **unweighted** clique complexes $\mathrm{Cl}(\widehat G)$ (both unrescaled and under the exact $\Delta_k/(2N)$ normalization of `PC-009331`) — by combining `arXiv:2607.03278v3` with the clique blow-up framework of Hayakawa (`arXiv:2608.02726`, 3 Aug 2026) and a **custom two-tier asymmetric decoupling lemma** for Rayudu's triangle–mediator graph.
>
> **Gap #2 remains open.** As shown in Section 6, the blow-up leaves $\dim \mathcal{S}_{\le L\eta'}/\dim C_{m-1}(\mathrm{Cl}(\widehat G)) \le 2^{N_q}/(3M_{\mathrm{tri}})^m = 2^{-\Omega(m\log M_{\mathrm{tri}})}$ exponentially small, so full-space `F(b)` estimation is **not** proved $\mathsf{DQC}_1$-hard here.

*(Literature status checked through Dec 25, 2026: `arXiv:2607.03278v3` contains zero references to `arXiv:2608.02726`, and `arXiv:2608.02726` Section 8 explicitly notes that replacing vertex weights by unweighted multiplicity in `DQC1`-hard normalized persistence remains open. Web search found no subsequent paper resolving either Gap #1 or Gap #2.)*

---

## 1. Main Theorem

**Theorem (Unweighted `DQC1`-hardness of `LESD`, `LENS`, and `NQHP` on clique complexes).**
Let $X = \mathrm{Cl}(\widehat G)$ be the clique complex of an unweighted simple graph $\widehat G$ on $N$ vertices, with degree-$d$ unweighted combinatorial Laplacian $\Delta_d(X) = \partial_d^*\partial_d + \partial_{d+1}\partial_{d+1}^*$ on $C_d(X)$ ($0 \le d \le N-1$, one fixed orientation per simplex), and consider the `PC-009331`-normalized PSD operator
$$A := \frac{\Delta_d(X)}{2N}$$
(which satisfies $0 \preceq A \preceq \frac{1}{2}I \preceq I$). Under polynomial-time truth-table reductions from $\mathsf{DQC}_1$:

1. **Unweighted `LESD` (`arXiv:2607.03278v3`, Problem 2 / Theorem 2):** Estimating the low-energy spectral density
   $$\frac{\#\{0 \le \lambda_i(A) \le b\}}{\dim \mathcal{S}_{\le \eta}(A)}$$
   with smoothing width $\xi \ge 1/\mathrm{poly}(N)$, additive error $\tilde\epsilon \ge 1/\mathrm{poly}(N)$, gap $\delta > \xi$ ($\delta \ge 1/\mathrm{poly}(N)$, no eigenvalue in $(\eta, \eta+\delta]$), $0 \le b \le \eta \le 1$, and success probability $\mu > 1/2$ is $\mathsf{DQC}_1$-hard for **unweighted** clique complexes $X = \mathrm{Cl}(\widehat G)$ — **even with** a polynomial-size quantum circuit preparing a state $\tilde\rho$ in the compact simplex basis satisfying $\|\tilde\rho - \rho_{\mathcal{S}_{\le \eta}(A)}\|_1 \le \tilde\epsilon/3$.
2. **Unweighted `LENS` (`arXiv:2607.03278v3`, Problem 1 / Theorem 1):** Estimating $\frac{1}{\dim\mathcal{S}_{\le\eta}(A)}\sum_{0\le\lambda_i(A)\le\eta}\lambda_i(A)$ to additive error $\epsilon_A \ge 1/\mathrm{poly}(N)$ (gap $\delta_A \ge 1/\mathrm{poly}(N)$) is $\mathsf{DQC}_1$-hard for **unweighted** clique complexes (even when a polynomial-size circuit prepares $\rho_{\mathcal{S}_{\le\eta}(A)}$ to any prescribed inverse-polynomial trace-distance error $\tau_0 = 1/\mathrm{poly}(n)$ chosen independently of the simulator penalty $\Delta$). *(Remark: see Section 5.2 for why the stronger global-norm state-prep clause $\epsilon_A/(3\max\{1,\|A\|\})$ of `2607.03278v3` Theorem 1 is **not** claimed using the bare raw Rayudu encoding.)*
3. **Unweighted `NQHP` (`arXiv:2607.03278v3`, Problem 6 / Theorem 6):** `Normalized Quasi-Harmonic Persistence` on identical unweighted clique complexes $\widehat G_1 = \widehat G_2 = \widehat G$ is $\mathsf{DQC}_1$-hard with large-overlap parameter $a_{\min} = 1$ (and polynomial-size state preparation of $\rho_{\mathrm{Im}\,\mathcal{P}_{1,\hat\eta}}$ to trace-distance error $\tilde\epsilon/3$).

All three statements hold identically for the unrescaled unweighted Laplacian $\Delta_d(X)$ (multiplying the thresholds $\eta, \delta, b, \xi$, and in (2) $\epsilon_A$, by $2N = \mathrm{poly}(n)$).

### Why Black-Box `arXiv:2608.02726` Is Not Enough

In `arXiv:2608.02726` (Theorem 4.3 / `\label{thm:asymmetric-decoupling}`), blowing up each base vertex $v$ of weight $w(v)$ into a clique of size $m_v \in \mathbb{Z}_{\ge 1}$ gives:
$$\Phi\,\widehat\Delta_k\big|_{T_k}\,\Phi^{-1} = \Delta_{\sqrt{m},\,k}, \qquad \widehat\Delta_k\big|_{T_k^\perp} \succeq \Big(\min_{v\in V} m_v\Big) I.$$
In `arXiv:2608.02726`'s $\mathsf{QMA}_1$ setting, the target decision gap is between eigenvalue $0$ and $1/\mathrm{poly}(n)$, so any $\min_v m_v \ge 1$ separates $0$ from $T_k^\perp$.

In `arXiv:2607.03278v3`'s $\mathsf{DQC}_1$ setting, however, Rayudu's graph $G_{\mathrm{ind}}$ has:
- $3m$ **encoding-triangle vertices** $V_{\mathrm{tri}}$ with weight $u_v = \sqrt{\Delta}$, and
- $3k_{\mathrm{int}}$ **mediator vertices** $V_{\mathrm{med}}$ with weight $u_x = \sqrt{\mu_{i,j}}$ (typically $O(1)$ or $\mathrm{poly}(n)$),

while the target spectrum sits around the **additive shift**
$$C_{\mathrm{Ray}} = \frac{3}{4}\sum_{(i,j)\in\mathcal{I}} \mu_{i,j} \gg \min_{(i,j)\in\mathcal{I}} \mu_{i,j} = \min_{v\in V} u_v^2.$$
If one sets $m_v = \lceil L u_v^2\rceil$, the global factor $L$ cancels between $L C_{\mathrm{Ray}}$ and $\min_v m_v \approx L\min_{i,j}\mu_{i,j}$, so black-box Theorem 4.3 of `2608.02726` leaves mediator-asymmetric states **far below** the target cutoff $L\eta'$.

Our Lemma 2 overcomes this by decomposing $T_{m-1}^\perp$ into triangle-asymmetric states $T_{\mathrm{tri}}^\perp$ and mediator-asymmetric sectors $W_S$ ($S \subseteq V_{\mathrm{med}}$ nonempty), proving that **every** state in $T_{m-1}^\perp$ actually has energy at least $\frac{3}{4} L\Delta \gg L\Lambda_2 > L(\eta' + \delta')$.

---

## 2. Exact Convention Match and Global Norm Bound (Lemma 1)

Fix a finite simple graph $G_{\mathrm{ind}} = (V, E_{\mathrm{ind}})$ with positive vertex weights $u = (u_v)_{v\in V}$, and let $G = \overline{G_{\mathrm{ind}}}$ be its complement, so that $\mathrm{Cl}(G) = \mathrm{Ind}(G_{\mathrm{ind}})$. Fix an ordering on $V$ inducing the canonical orientation $(v_0 < v_1 < \dots < v_k)$ of every $k$-simplex $\sigma \in \mathrm{Cl}(G)_k$.

Following `arXiv:2608.02726` Section 2.1 (coboundary-first convention), set $w(\sigma) = \prod_{v\in\sigma} u_v$, inner product $\langle \sigma, \tau\rangle_w = w(\sigma)^2\delta_{\sigma,\tau}$, ordinary algebraic coboundary $d_k|\sigma\rangle = \sum_{\tau\supset\sigma,\,|\tau|=k+2} [\tau:\sigma]|\tau\rangle$ (with incidence sign $[\tau:\sigma] = (-1)^{\mathrm{pos}(v,\tau)}$ when $\tau = \sigma\cup\{v\}$), weighted adjoint $\partial_{w,k+1} = d_k^\dagger$, and $\Delta_{w,k}(\mathrm{Cl}(G)) = \partial_{w,k+1}d_k + d_{k-1}\partial_{w,k}$. In the orthonormal simplex basis $|\sigma\rangle' = w(\sigma)^{-1}|\sigma\rangle$, $\langle\tau'|d_k|\sigma'\rangle = [\tau:\sigma]u_v$.

Following `arXiv:2607.03278v3` Appendix B, define the weighted fermion hardcore Hamiltonian on $G_{\mathrm{ind}}$:
$$H_{G_{\mathrm{ind}}}(u) = \sum_{(i,j)\in\vec E_{\mathrm{ind}}} u_i u_j\, P_i a_i^\dagger a_j P_j + \sum_{i\in V} u_i^2 P_i, \qquad P_i = \prod_{j:(i,j)\in E_{\mathrm{ind}}}(I - a_j^\dagger a_j),$$
where $(i,j)\in\vec E_{\mathrm{ind}}$ sums over both ordered orientations of every undirected edge of $E_{\mathrm{ind}}$, and fermionic basis states $|\sigma\rangle_F = a_{v_0}^\dagger \cdots a_{v_k}^\dagger |\mathrm{vac}\rangle$ ($v_0 < \dots < v_k$) span the $(k+1)$-fermion hardcore subspace $\Pi_{\mathrm{hc}}\mathcal{F}^{(k+1)}$.

**Lemma 1 (Exact equivalence and global norm bound).**
1. Under the unitary identification $|\sigma\rangle' \leftrightarrow |\sigma\rangle_F$, for every $0 \le k \le |V|-1$,
   $$\Delta_{w,k}(\mathrm{Cl}(G)) = H_{G_{\mathrm{ind}}}(u)\big|_{\Pi_{\mathrm{hc}}\mathcal{F}^{(k+1)}}.$$
   *(In particular, $w(v) = u_v$, with no inversion $u_v \mapsto u_v^{-1}$.)*
2. For any unweighted simplicial complex $X$ on $N$ vertices and any $0 \le k \le N-1$,
   $$0 \preceq \Delta_k(X) \preceq N I,$$
   and hence $\|A\| = \|\Delta_k(X)/(2N)\| \le 1/2 \le 1$.

*Proof.*
(1) Take $\sigma, \sigma' \in \mathrm{Cl}(G)_k$ (i.e., independent sets of size $k+1$ in $G_{\mathrm{ind}}$).
- *Diagonal ($\sigma' = \sigma$):* $\langle\sigma'|d_{k-1}\partial_{w,k}|\sigma'\rangle = \sum_{u\in\sigma} u_u^2$ (every face $\sigma\setminus\{u\}$ belongs to $\mathrm{Cl}(G)$), and $\langle\sigma'|\partial_{w,k+1}d_k|\sigma'\rangle = \sum_{v\notin\sigma:\,\sigma\cup\{v\}\in\mathrm{Cl}(G)} u_v^2$. Since $\sigma$ is an independent set in $G_{\mathrm{ind}}$, a vertex $v\in V$ satisfies $P_v(\sigma) = 1$ iff $v$ has no neighbor in $\sigma$, i.e., iff either $v\in\sigma$ or ($v\notin\sigma$ and $\sigma\cup\{v\}\in\mathrm{Cl}(G)$). The sum equals $\sum_{v\in V} u_v^2 P_v(\sigma)$.
- *Off-diagonal ($\sigma' \neq \sigma$):* Both operators vanish unless $|\sigma'\setminus\sigma| = 1$, say $\rho = \sigma\cap\sigma'$, $\sigma = \rho\cup\{j\}$, $\sigma' = \rho\cup\{i\}$ with $i \neq j$. For $d_{k-1}\partial_{w,k}$, the unique intermediate simplex is $\rho$, giving $[\sigma:\rho][\sigma':\rho]\,u_i u_j$. Notice removing $j$ from $\sigma$ gives sign $[\sigma:\rho]$ and inserting $i$ into $\rho$ gives sign $[\sigma':\rho]$, matching $\langle\sigma'_F|a_i^\dagger a_j|\sigma_F\rangle = [\sigma:\rho][\sigma':\rho]$. For $\partial_{w,k+1}d_k$, the unique candidate intermediate simplex is $\tau = \rho\cup\{i,j\}$, which lies in $\mathrm{Cl}(G)$ iff $(i,j)\notin E_{\mathrm{ind}}$. When it exists, the sign product is $[\tau:\sigma][\tau:\sigma'] = -[\sigma:\rho][\sigma':\rho]$ (swapping the insertion order of $i$ and $j$ into $\rho$ reverses sign), so the two terms cancel identically. When $(i,j)\in E_{\mathrm{ind}}$, $\partial_{w,k+1}d_k$ contributes $0$ and $P_i(\sigma') = P_j(\sigma) = 1$ (since neither $i$ nor $j$ has a neighbor in $\rho$), leaving $[\sigma:\rho][\sigma':\rho]\,u_i u_j = \langle\sigma'_F|u_i u_j P_i a_i^\dagger a_j P_j|\sigma_F\rangle$.

(2) Given $f \in C_k(X)$, extend $f$ by zero to $\tilde f \in C_k(\mathrm{Cl}(K_N))$. Because $X$ is downward-closed, every $(k-1)$-face of every $\sigma\in\mathrm{supp}(f)$ belongs to $X$, so $\|\partial_k^X f\|^2 = \|\partial_k^{K_N}\tilde f\|^2$. Because $X_{k+1}\subseteq (K_N)_{k+1}$, dropping coordinates outside $X_{k+1}$ gives $\|d_k^X f\|^2 \le \|d_k^{K_N}\tilde f\|^2$. By `arXiv:2608.02726` Lemma 2.2 (complete-complex spectrum, Gundert–Wagner 2015), $\Delta_k(\mathrm{Cl}(K_N)) \preceq NI$ (with equality for $1\le k\le N-1$, and eigenvalues $\{0, N\}$ for $k=0$). Thus $\langle f, \Delta_k(X) f\rangle \le \langle\tilde f, \Delta_k(\mathrm{Cl}(K_N))\tilde f\rangle \le N\|f\|^2$. $\square$

---

## 3. Rayudu Blow-Up and Two-Tier Asymmetric Decoupling (Lemma 2)

Let $m \ge 2$ and let $\mathcal{I} \subseteq \{(i,j)\in\{1,\dots,m\}^2 : i<j\}$ be a nonempty set of interactions with $k_{\mathrm{int}} := |\mathcal{I}| \ge 1$. Recall Rayudu's independence graph $G_{\mathrm{ind}} = (V, E_{\mathrm{ind}})$ (`arXiv:2607.03278v3` Appendix B):
- $V = V_{\mathrm{tri}} \sqcup V_{\mathrm{med}}$, with $|V_{\mathrm{tri}}| = 3m$ triangle vertices $\{i_1, i_2, i_3\}_{i=1}^m$ and $|V_{\mathrm{med}}| = 3k_{\mathrm{int}}$ mediator vertices $\{x_{i,j}, y_{i,j}, z_{i,j}\}_{(i,j)\in\mathcal{I}}$;
- $E_{\mathrm{ind}}$ consists of the $m$ disjoint triangles on $\{i_1, i_2, i_3\}$ plus, for each $(i,j)\in\mathcal{I}$, the six triangle–mediator edges $\{i_1 z_{i,j}, z_{i,j} j_1, i_2 x_{i,j}, x_{i,j} j_2, i_3 y_{i,j}, y_{i,j} j_3\}$.

Note two structural facts: **(i)** there are no mediator–mediator edges in $G_{\mathrm{ind}}$; **(ii)** every mediator vertex $x\in V_{\mathrm{med}}$ has degree **exactly $2$** in $G_{\mathrm{ind}}$, with neighbor set $N(x) \subseteq V_{\mathrm{tri}}$.

Fix any positive integer multiplicities $M_{\mathrm{tri}} \ge 1$ (for every $v\in V_{\mathrm{tri}}$) and $M_{\mathrm{med}}(x) \ge 1$ (for every $x\in V_{\mathrm{med}}$). Write $m_v := M_{\mathrm{tri}}$ ($v\in V_{\mathrm{tri}}$) and $m_x := M_{\mathrm{med}}(x)$ ($x\in V_{\mathrm{med}}$). Construct the unweighted blow-up graph $\widehat G$ of $G = \overline{G_{\mathrm{ind}}}$ as in `arXiv:2608.02726` Definition 4.1: replace each $v\in V$ by a clique block $\widehat{\bm B}_v$ of size $m_v$, and each edge $uv\in E(G)$ by a complete bipartite graph between $\widehat{\bm B}_u$ and $\widehat{\bm B}_v$. Then its complement $\widehat G_{\mathrm{ind}} = \overline{\widehat G}$ replaces each $v\in V$ by an **independent set** $\widehat{\bm B}_v$ of size $m_v$ and each edge $uv\in E_{\mathrm{ind}}$ by a complete bipartite graph between $\widehat{\bm B}_u$ and $\widehat{\bm B}_v$, with total vertex count
$$N := |V(\widehat G)| = 3m M_{\mathrm{tri}} + \sum_{x\in V_{\mathrm{med}}} M_{\mathrm{med}}(x).$$

Order $V(\widehat G)$ so that each block $\widehat{\bm B}_v$ is contiguous, with all blocks of triangle $1$ preceding triangle $2$, $\dots$, preceding triangle $m$, preceding all mediator blocks.

Let $\widehat\Delta_{m-1} := \Delta_{m-1}(\mathrm{Cl}(\widehat G))$ be the **unweighted** degree-$(m-1)$ clique Laplacian (note $m-1 \ge 1$, so augmented and ordinary Laplacians coincide). For each $v\in V$, let $\widehat{\bm A}_v = \frac{1}{m_v!}\sum_{\pi\in S_{\widehat{\bm B}_v}} U_\pi$ be the orthogonal projector averaging over copy permutations in $\widehat{\bm B}_v$. Define:
$$T_{\mathrm{tri}} := \bigcap_{v\in V_{\mathrm{tri}}} \operatorname{im}\widehat{\bm A}_v, \qquad T := T_{\mathrm{tri}} \cap \bigcap_{x\in V_{\mathrm{med}}} \operatorname{im}\widehat{\bm A}_x,$$
and for each nonempty subset $S \subseteq V_{\mathrm{med}}$,
$$W_S := T_{\mathrm{tri}} \cap \Big(\bigcap_{x\in S} \ker\widehat{\bm A}_x\Big) \cap \Big(\bigcap_{x\in V_{\mathrm{med}}\setminus S} \operatorname{im}\widehat{\bm A}_x\Big).$$

**Lemma 2 (Arbitrary-multiplicity symmetric reduction and two-tier decoupling).**
1. The projectors $\{\widehat{\bm A}_v\}_{v\in V}$ pairwise commute and commute with $\widehat\Delta_{m-1}$, yielding the $\widehat\Delta_{m-1}$-invariant orthogonal decomposition
   $$C_{m-1}(\mathrm{Cl}(\widehat G)) = T \;\oplus\; T_{\mathrm{tri}}^\perp \;\oplus\; \bigoplus_{\emptyset \neq S \subseteq V_{\mathrm{med}}} W_S.$$
2. There is an isometric isomorphism $\Phi : T \to C_{m-1}(\mathrm{Cl}(G), \widetilde w)$ with $\widetilde w(v) = \sqrt{m_v}$ satisfying
   $$\Phi\,\widehat\Delta_{m-1}\big|_T\,\Phi^{-1} = \Delta_{\widetilde w,\,m-1}(\mathrm{Cl}(G)).$$
   In particular, for any $L > 0$, setting $u'(v) := \sqrt{m_v/L}$ gives $\Phi\,\widehat\Delta_{m-1}|_T\,\Phi^{-1} = L\,\Delta_{u',\,m-1}(\mathrm{Cl}(G))$.
3. On $T_{\mathrm{tri}}^\perp$,
   $$\widehat\Delta_{m-1}\big|_{T_{\mathrm{tri}}^\perp} \succeq M_{\mathrm{tri}}\,I.$$
4. On every mediator-asymmetric sector $W_S$ ($\emptyset\neq S\subseteq V_{\mathrm{med}}$),
   $$\widehat\Delta_{m-1}\big|_{W_S} \succeq \left(|S|\,M_{\mathrm{tri}} - 2\sqrt{M_{\mathrm{tri}}}\sum_{x\in V_{\mathrm{med}}\setminus S}\sqrt{M_{\mathrm{med}}(x)}\right) I.$$
   Consequently, $\widehat\Delta_{m-1}\big|_{T^\perp} \succeq \left(M_{\mathrm{tri}} - 2\sqrt{M_{\mathrm{tri}}}\sum_{x\in V_{\mathrm{med}}}\sqrt{M_{\mathrm{med}}(x)}\right) I$.

*Proof.*
(1) Immediate because copy permutations inside each block $\widehat{\bm B}_v$ are automorphisms of $\widehat G$ preserving the contiguous block ordering (and the operators act on disjoint vertex blocks, so they pairwise commute).

(2) `arXiv:2608.02726` Lemma 4.2 (`\label{lem:symmetric-reduction}`) proves $\Phi\,\widehat\Delta_k|_T\,\Phi^{-1} = \Delta_{\widetilde w, k}$ with $\widetilde w(v) = \sqrt{m_v}$ for arbitrary positive integer block sizes $m_v \ge 1$ (it does not require $m_v = M r^{-\ell(v)}$). Rescaling all weights by $L^{-1/2}$ scales every coboundary matrix element by $L^{-1/2}$ and therefore scales $\Delta$ by $L^{-1}$.

(3) Enumerate $V_{\mathrm{tri}} = \{v_1, \dots, v_{3m}\}$ and define the pairwise orthogonal projectors $\widehat{\bm Q}_j = \widehat{\bm A}_{v_1}\cdots \widehat{\bm A}_{v_{j-1}}(I - \widehat{\bm A}_{v_j})$. These commute with $\widehat\Delta_{m-1}$ and satisfy $T_{\mathrm{tri}}^\perp = \bigoplus_{j=1}^{3m} \operatorname{im}\widehat{\bm Q}_j$. Every $\psi\in\operatorname{im}\widehat{\bm Q}_j$ satisfies $\widehat{\bm A}_{v_j}\psi = 0$, so $\psi$ is orthogonal to all simplices disjoint from $\widehat{\bm B}_{v_j}$. Thus $\psi$, $\partial_{m-1}\psi$, and $d_{m-1}\psi$ are supported inside the expanded star $\widehat{\bm S}_{v_j} = \mathrm{Cl}(K_{\widehat{\bm B}_{v_j}}) * \widehat{\bm L}_{v_j}$ (`arXiv:2608.02726`, proof of Theorem 4.3). Since $m-1 \ge 1$, the ordinary and augmented Laplacians agree on $\widehat{\bm S}_{v_j}$. By the Horak–Jost join formula (`2608.02726` Lemma 2.1), $C_{m-1}(\widehat{\bm S}_{v_j}) = \bigoplus_{r+s=m-2} C_r(\mathrm{Cl}(K_{\widehat{\bm B}_{v_j}})) \otimes C_s(\widehat{\bm L}_{v_j})$. The condition $\widehat{\bm A}_{v_j}\psi = 0$ kills the $r = -1$ summand, and on every $r \ge 0$ summand, `2608.02726` Lemma 2.2 gives $\Delta^{\mathrm{aug}}_r(\mathrm{Cl}(K_{\widehat{\bm B}_{v_j}})) = m_{v_j} I = M_{\mathrm{tri}} I$, while the link Laplacian is PSD. Hence $\langle\psi, \widehat\Delta_{m-1}\psi\rangle \ge M_{\mathrm{tri}}\|\psi\|^2$ for every $\psi\in\operatorname{im}\widehat{\bm Q}_j$.

(4) Fix a nonempty $S\subseteq V_{\mathrm{med}}$. By Lemma 1(1), $\widehat\Delta_{m-1} = H_{\widehat G_{\mathrm{ind}}}(\mathbf{1})|_{\Pi_{\mathrm{hc}}\mathcal{F}^{(m)}}$. Since $\widehat G_{\mathrm{ind}}$ has no mediator–mediator edges, it splits into three Hermitian operators:
$$\widehat\Delta_{m-1} = \widehat H_0 + \widehat V_{\mathrm{main}} + \widehat V_{\mathrm{extra}},$$
where:
- $\widehat H_0 = \sum_{t=1}^m \widehat H_{0,t}$, with $\widehat H_{0,t}$ containing all vertex terms $\widehat P_{v_s}$ ($v\in t$, $s\in\widehat{\bm B}_v$) and all intra-triangle hopping terms $\widehat P_{u_r} a_{u_r}^\dagger a_{v_s} \widehat P_{v_s}$ ($u\neq v\in t$);
- $\widehat V_{\mathrm{main}} = \sum_{x\in V_{\mathrm{med}}} \sum_{v\in N(x)} \widehat V_{x,v}$, with $\widehat V_{x,v} = \sum_{r\in\widehat{\bm B}_x}\sum_{s\in\widehat{\bm B}_v} (\widehat P_{x_r} a_{x_r}^\dagger a_{v_s} \widehat P_{v_s} + \widehat P_{v_s} a_{v_s}^\dagger a_{x_r} \widehat P_{x_r})$;
- $\widehat V_{\mathrm{extra}} = \sum_{x\in V_{\mathrm{med}}} \sum_{r\in\widehat{\bm B}_x} \widehat P_{x_r}$.

Because each sum runs symmetrically over entire blocks and every $\widehat P_w$ is block-permutation invariant, **each** of $\widehat H_0$, $\widehat V_{\mathrm{main}}$, each individual $\widehat V_{x,v}$, and $\widehat V_{\mathrm{extra}}$ commutes with every $\widehat{\bm A}_u$ ($u\in V$), and hence leaves $W_S$ invariant.

We bound the three terms on $W_S$ separately. Recall that on $T_{\mathrm{tri}}$ (and thus $W_S$), no simplex contains two copies from the same triangle block $\widehat{\bm B}_v$ (swapping them fixes the vertex set while reversing orientation, so $\widehat{\bm A}_v$ annihilates it). Likewise, for every $x\in V_{\mathrm{med}}\setminus S$, no simplex in $W_S$ contains two copies from $\widehat{\bm B}_x$. For any $v\in V_{\mathrm{tri}}$ (or $x\notin S$), write $|\widehat v\rangle = M_{\mathrm{tri}}^{-1/2}\sum_{s\in\widehat{\bm B}_v} |v_s\rangle$ (resp. $|\widehat x\rangle = M_{\mathrm{med}}(x)^{-1/2}\sum_{r\in\widehat{\bm B}_x} |x_r\rangle$).

- **Lower bound on $\widehat H_0|_{W_S}$:** Consider an orthonormal basis of $W_S$ labeled by triangle configurations (at most one symmetric copy $|\widehat v\rangle$ per triangle vertex) and mediator configurations $\alpha$ (arbitrary occupation counts $c_x \ge 0$ in each block $\widehat{\bm B}_x$, projected onto $\ker\widehat{\bm A}_x$ for $x\in S$ and symmetric $c_x\in\{0,1\}$ for $x\notin S$). Because every simplex with $c_x = 0$ is fixed by $\widehat{\bm A}_x$ and hence orthogonal to $\ker\widehat{\bm A}_x$, **every** basis element in $W_S$ satisfies $c_x \ge 1$ for all $x\in S$. Let $q := \sum_{x\in V_{\mathrm{med}}} c_x \ge |S| \ge 1$ be the total number of mediator fermions, and let $p = m - q$ be the number of triangle fermions.

  Notice $\widehat H_0$ preserves $\alpha$ and every triangle's occupation number $n_t \in \{0,1\}$ (two distinct vertices of a triangle are adjacent in $\widehat G_{\mathrm{ind}}$, and repeated copies from the same block are absent on $T_{\mathrm{tri}}$, so $n_t \le 1$). For fixed $\alpha$, let $U_t(\alpha) \subseteq t$ be the set of triangle vertices in triangle $t$ having no neighbor $x\in V_{\mathrm{med}}$ with $c_x \ge 1$.
  - On any occupied triangle ($n_t = 1$), $\widehat H_{0,t}$ acts on the symmetric span $\{|\widehat v\rangle : v\in U_t(\alpha)\}$ as $M_{\mathrm{tri}} J_{|U_t(\alpha)|}$ (where $J_r$ is the $r\times r$ all-ones matrix, since $\widehat P_{v_s} = 1$ for the occupied vertex $v$, $\widehat P_{u_r} = 0$ for $u\neq v$, and the hopping amplitude between $|\widehat v\rangle$ and $|\widehat u\rangle$ is $M_{\mathrm{tri}}^{-1}\cdot M_{\mathrm{tri}} = 1$ times $M_{\mathrm{tri}}$, i.e., $M_{\mathrm{tri}}$ — check: $a_{v_s}|\widehat v\rangle = M_{\mathrm{tri}}^{-1/2}|0\rangle$ summed over $s$ gives $M_{\mathrm{tri}}^{1/2}|0\rangle$, and $\sum_r a_{u_r}^\dagger|0\rangle = M_{\mathrm{tri}}^{1/2}|\widehat u\rangle$, product $M_{\mathrm{tri}}$!), which has eigenvalues $\{M_{\mathrm{tri}}|U_t(\alpha)|, 0\} \ge 0$, hence $\widehat H_{0,t} \succeq 0$.
  - On any empty triangle ($n_t = 0$), every hopping term vanishes and $\widehat H_{0,t} = \sum_{v\in U_t(\alpha)} \sum_{s\in\widehat{\bm B}_v} 1 = M_{\mathrm{tri}}\,|U_t(\alpha)|$.

  There are $m - p = q$ empty triangles, containing $3q$ triangle vertices in total. The $q$ mediator fermions occupy at most $q$ distinct mediator base vertices $x\in V_{\mathrm{med}}$; since each $x$ has $|N(x)| = 2$, they block at most $2q$ vertices of $V_{\mathrm{tri}}$. Hence $\sum_{t:n_t=0} |U_t(\alpha)| \ge 3q - 2q = q \ge |S|$, so on every fixed-$\alpha$ block of $W_S$,
  $$\widehat H_0 \succeq q M_{\mathrm{tri}}\,I \succeq |S|\,M_{\mathrm{tri}}\,I.$$

- **Vanishing of $\widehat V_{x,v}|_{W_S}$ for $x\in S$:** Fix $x\in S$ and $v\in N(x)$. Every basis state in $W_S$ has $c_x \ge 1$.
  - If $c_x \ge 2$, then at least one copy of $x$ remains after applying $a_{x_r}$ or $a_{x_r}^\dagger$, forcing $\widehat P_{v_s} = 0$ on both input and output, so $\widehat V_{x,v}$ vanishes.
  - If $c_x = 1$, then $\widehat P_{v_s} = 0$ on the input (killing $\widehat P_{x_r} a_{x_r}^\dagger a_{v_s}\widehat P_{v_s}$), while $\widehat P_{v_s} a_{v_s}^\dagger a_{x_r}\widehat P_{x_r}$ maps into the $c_x = 0$ subspace, which is fixed by $\widehat{\bm A}_x$ and hence orthogonal to $W_S \subseteq \ker\widehat{\bm A}_x$. Because $\widehat V_{x,v}(W_S)\subseteq W_S$, this projection is zero.
  Thus $\widehat V_{x,v}|_{W_S} = 0$ identically for all $x\in S$.

- **Norm bound on $\widehat V_{x,v}|_{W_S}$ for $x\notin S$:** Fix $x\in V_{\mathrm{med}}\setminus S$ and $v\in N(x)$. On $W_S \subseteq \operatorname{im}\widehat{\bm A}_x \cap \operatorname{im}\widehat{\bm A}_v$, we have $c_x, c_v \in \{0,1\}$ with $(c_x, c_v) \neq (1,1)$ (by the hardcore edge $(x,v)\in E_{\mathrm{ind}}$). For each fixed configuration `rest` on $V\setminus\{x,v\}$, if any neighbor of $x$ or $v$ in `rest` is occupied then $\widehat V_{x,v} = 0$; otherwise, because the blocks $\widehat{\bm B}_x$ and $\widehat{\bm B}_v$ are contiguous in the vertex ordering, the fermionic insertion/removal signs are independent of $r\in\widehat{\bm B}_x$ and $s\in\widehat{\bm B}_v$, so $\widehat V_{x,v}$ acts on $\mathrm{span}\{|0_x, \widehat v, \mathrm{rest}\rangle, |\widehat x, 0_v, \mathrm{rest}\rangle\}$ as $\pm \sqrt{M_{\mathrm{tri}} M_{\mathrm{med}}(x)}\begin{pmatrix}0&1\\1&0\end{pmatrix}$ and annihilates $|0_x, 0_v, \mathrm{rest}\rangle$. Thus $\|\widehat V_{x,v}|_{W_S}\|_{\mathrm{op}} \le \sqrt{M_{\mathrm{tri}} M_{\mathrm{med}}(x)}$. Summing over all $x\in V_{\mathrm{med}}\setminus S$ and $|N(x)| = 2$ gives
  $$\|\widehat V_{\mathrm{main}}\big|_{W_S}\|_{\mathrm{op}} \le 2\sqrt{M_{\mathrm{tri}}}\sum_{x\in V_{\mathrm{med}}\setminus S}\sqrt{M_{\mathrm{med}}(x)}.$$

- **Positivity of $\widehat V_{\mathrm{extra}}$:** Each $\widehat P_{x_r}$ is an orthogonal projector, so $\widehat V_{\mathrm{extra}} \succeq 0$.

Combining the four bounds gives (4), and since $|S| \ge 1$ and every $M_{\mathrm{med}}(x) > 0$, combining (3) and (4) yields the lower bound on $T^\perp$. $\square$

---

## 4. Non-Circular Parameter Selection, Rounding Error, and Simulation (Lemma 3)

Given a $\mathsf{DQC}_1$ instance $x$ on $N_q$ qubits (circuit $U = U_T\cdots U_1$ of size $T = \mathrm{poly}(N_q)$) and a target accuracy $\epsilon = 1/\mathrm{poly}(N_q) \in (0, 1]$ for estimating $\mu_{\mathrm{yes}}$ (in `arXiv:2607.03278v3` Appendix A.2, $1 - \mu_{\mathrm{yes}} = 2^{-(N_q-1)}\sum_{i=0}^{2^{N_q-1}-1}\langle\psi_i|A_{\mathrm{acc}}|\psi_i\rangle$ with $A_{\mathrm{acc}} = U^\dagger(|0\rangle\langle 0|\otimes I)U$, $\|A_{\mathrm{acc}}\|\le 1$, and $H_{\mathrm{DQC}} = (T+1)H_{\mathrm{out}} + J_{\mathrm{in}}H_{\mathrm{in}} + J_{\mathrm{prop}}H_{\mathrm{prop}} + J_{\mathrm{clock}}H_{\mathrm{clock}}$ acts on $n = N_q + T$ qubits).

Choose parameters strictly **in order** (no circularity):

1. **Shifted quadrature accuracy (independent of $C_{\mathrm{tot}}, \eta, \Delta, L, N$):**
   Set
   $$M_{\mathrm{quad}} := \left\lceil \frac{9}{\epsilon} \right\rceil, \qquad \tilde\epsilon := \frac{\epsilon}{18 M_{\mathrm{quad}}} = \Theta(\epsilon^2).$$
   *(All $2^{N_q-1}$ low-energy eigenvalues of $H_{\mathrm{DQC}}$ lie in $[0, 1]$, so after simulation they occupy an interval $[b_0, b_1] = [C_{\mathrm{tot}} - \epsilon_{\mathrm{sim}}, C_{\mathrm{tot}} + 2 + \epsilon_{\mathrm{sim}}]$ of length $\le 3$ regardless of how large $C_{\mathrm{tot}}, \eta, \Delta, L, N$ are!)*

2. **Clock Hamiltonian $H_{\mathrm{DQC}}$ (`arXiv:2607.03278v3`, App. A.2):**
   Write $H = J_{\mathrm{prop}}H_{\mathrm{prop}} + J_{\mathrm{clock}}H_{\mathrm{clock}}$ with $J_{\mathrm{prop}} = J_{\mathrm{clock}}$, spectral gap $\Delta_H \ge c_0 J_{\mathrm{prop}} T^{-3}$ above $\ker H = \operatorname{im}\Pi = \mathrm{span}\{|\eta_i\rangle : 0\le i < 2^{N_q}\}$, $H_{\mathrm{in}} = |1\rangle\langle 1|_1\otimes|0\rangle\langle 0|^c$ (so $\|H_{\mathrm{in}}^{1/2}\| = 1$), and unperturbed history subspace $S = \mathrm{span}\{|\eta_i\rangle : 0\le i < 2^{N_q-1}\}$ (projector $\Pi_S$, where $\Pi H_{\mathrm{in}}\Pi = (T+1)^{-1}(\Pi - \Pi_S)$).
   Set
   $$\eta := \frac{J_{\mathrm{in}}}{2(T+1)} \ge \max\!\left\{4,\;\frac{10^4}{\tilde\epsilon^2},\;\frac{c_1(T+1)^2}{\epsilon}\right\}, \qquad J_{\mathrm{in}} := 2(T+1)\eta = \mathrm{poly}(N_q, 1/\epsilon),$$
   where $c_1 > 0$ is chosen so that $J_{\mathrm{in}} \ge 2c_1(T+1)^3/\epsilon$ meets the Schrieffer–Wolff threshold of `arXiv:2607.03278v3` Appendix A.2 (`J_{in} = (T+1)^3 \varepsilon^{-1}`), and choose $J_{\mathrm{prop}} = \mathrm{poly}(N_q, 1/\epsilon)$ sufficiently large that (i) $\Delta_H \ge \max\{3J_{\mathrm{in}} + 2\eta,\, 10^4(T+1)/\tilde\epsilon^2\}$ and (ii) the Schrieffer–Wolff error of `2607.03278v3` Appendix A.2 satisfies $|\lambda_i(H_{\mathrm{DQC}}) - \tilde\lambda_i| \le \epsilon/12$ for all $i = 0,\dots,2^{N_q-1}-1$ (with $2^{-(N_q-1)}\sum \tilde\lambda_i = 1 - \mu_{\mathrm{yes}}$).

   *Check spectral bounds and state prep for $H_{\mathrm{DQC}}$:*
   - For every unit $|\psi\rangle\in S$, $\langle\psi|H_{\mathrm{DQC}}|\psi\rangle = (T+1)\langle\psi|H_{\mathrm{out}}|\psi\rangle \le 1$; by Courant–Fischer, $\lambda_i(H_{\mathrm{DQC}}) \le 1$ for all $1 \le i \le 2^{N_q-1}$.
   - For every unit $|\phi\rangle \perp S$, write $|\phi\rangle = |\phi_0\rangle + |\phi_\perp\rangle$ with $|\phi_0\rangle = (\Pi - \Pi_S)|\phi\rangle$ and $|\phi_\perp\rangle = \Pi^\perp|\phi\rangle$. Using $\|H_{\mathrm{in}}^{1/2}(\phi_0+\phi_\perp)\|^2 \ge \frac{3}{4}\|H_{\mathrm{in}}^{1/2}\phi_0\|^2 - 3\|H_{\mathrm{in}}^{1/2}\phi_\perp\|^2$ (since $a^2 - 2ab + b^2 - \frac{3}{4}a^2 + 3b^2 = (\frac{a}{2}-2b)^2 \ge 0$), $\|H_{\mathrm{in}}^{1/2}\phi_0\|^2 = (T+1)^{-1}\|\phi_0\|^2$, and $\|H_{\mathrm{in}}^{1/2}\| = 1$,
     $$\langle\phi|H_{\mathrm{DQC}}|\phi\rangle \ge \Delta_H\|\phi_\perp\|^2 + \frac{3}{4}\frac{J_{\mathrm{in}}}{T+1}\|\phi_0\|^2 - 3J_{\mathrm{in}}\|\phi_\perp\|^2 \ge \frac{3}{2}\eta\|\phi_0\|^2 + (\Delta_H - 3J_{\mathrm{in}})\|\phi_\perp\|^2 \ge \frac{3}{2}\eta.$$
     By Courant–Fischer, $\lambda_{2^{N_q-1}+1}(H_{\mathrm{DQC}}) \ge \frac{3}{2}\eta$, giving gap $\delta := \frac{1}{2}\eta \ge 2$ above $\eta$ (and $\dim\mathcal{S}_{\le\eta}(H_{\mathrm{DQC}}) = 2^{N_q-1}$).
   - Consequently, every unit $|\phi\rangle \in \mathcal{S}_{\le\eta}(H_{\mathrm{DQC}})$ satisfies $\langle\phi|H_{\mathrm{DQC}}|\phi\rangle \le \lambda_{2^{N_q-1}}(H_{\mathrm{DQC}}) \le 1$; since all four terms of $H_{\mathrm{DQC}}$ are PSD, we have $\|\phi_\perp\| \le \Delta_H^{-1/2}$ and $\|H_{\mathrm{in}}^{1/2}\phi\| \le J_{\mathrm{in}}^{-1/2}$. Because $H_{\mathrm{in}}\Pi_S = 0$, the triangle inequality yields
     $$\|(\Pi - \Pi_S)\phi\| = \sqrt{T+1}\,\|H_{\mathrm{in}}^{1/2}(\Pi - \Pi_S)\phi\| \le \sqrt{\frac{T+1}{J_{\mathrm{in}}}} + \sqrt{\frac{T+1}{\Delta_H}} = \frac{1}{\sqrt{2\eta}} + \sqrt{\frac{T+1}{\Delta_H}}.$$
     Hence $\|(I-\Pi_S)\phi\| \le \big(\frac{1}{\sqrt{2\eta}} + \sqrt{\frac{T+1}{\Delta_H}}\big) + \frac{1}{\sqrt{\Delta_H}} \le \frac{\tilde\epsilon}{100}(\frac{1}{\sqrt{2}} + 1 + 1) < \frac{\tilde\epsilon}{24}$. Since $\mathrm{rank}\,P_{\le\eta}(H_{\mathrm{DQC}}) = \mathrm{rank}\,\Pi_S = 2^{N_q-1}$, $\|P_{\le\eta}(H_{\mathrm{DQC}}) - \Pi_S\|_{\mathrm{op}} = \|(I-\Pi_S)P_{\le\eta}(H_{\mathrm{DQC}})\|_{\mathrm{op}} \le \tilde\epsilon/24$, so
     $$\|\rho_{\mathrm{hist}} - \rho_{\mathcal{S}_{\le\eta}(H_{\mathrm{DQC}})}\|_1 \le 2\|P_{\le\eta}(H_{\mathrm{DQC}}) - \Pi_S\|_{\mathrm{op}} \le \frac{\tilde\epsilon}{12}.$$
     *(Here we used the standard identity $\|P/r - Q/r\|_1 \le \frac{1}{r}\cdot 2r\|P-Q\|_{\mathrm{op}} = 2\|P-Q\|_{\mathrm{op}}$ for any two rank-$r$ orthogonal projectors, since $\mathrm{rank}(P-Q) \le 2r$.)*

3. **Simulation accuracy $\epsilon_{\mathrm{sim}}$ and CMP simulation (`cubittUniversalQuantumHamiltonians2018`):**
   Set
   $$\epsilon_{\mathrm{sim}} := \min\!\left\{\frac{\epsilon}{6},\;\frac{\delta}{10},\;\frac{1}{4},\;\frac{\delta\tilde\epsilon}{144}\right\} = \frac{1}{\mathrm{poly}(N_q, 1/\epsilon)}.$$
   Apply the complex-to-real + $XX+ZZ$ CMP simulation (`arXiv:2607.03278v3` Appendix C.1) to $H_{\mathrm{DQC}}$ with simulation error $\epsilon_{\mathrm{CMP}} \le \epsilon_{\mathrm{sim}}/2$ and local-encoding error $\eta_{\mathrm{CMP}} \le \tilde\epsilon/24$. This yields (in polynomial classical time)
   $$\tilde H = \sum_{(i,j)\in\mathcal{I}} \nu_{i,j}(X_i X_j + Z_i Z_j) \qquad (\nu_{i,j} > 0)$$
   on $m = \mathrm{poly}(N_q, 1/\epsilon)$ qubits ($m\ge 2$, $k_{\mathrm{int}} = |\mathcal{I}| \ge 1$), shift $C_{\mathrm{CMP}} \ge 0$, cutoff $\Lambda_1 > C_{\mathrm{CMP}} + \|H_{\mathrm{DQC}}\|$ inside a gap $(\Lambda_1-\gamma, \Lambda_1+\gamma)$ of $\tilde H$ ($\gamma \ge 1/\mathrm{poly}(N_q, 1/\epsilon)$), and encoding $\tilde{\mathcal{E}}(X) = \tilde V_{\mathrm{CMP}}(X\otimes|0\rangle\langle 0| + \bar X\otimes|1\rangle\langle 1|)\tilde V_{\mathrm{CMP}}^\dagger$ with $\tilde{\mathcal{E}}(I) = P_1 := P_{\le\Lambda_1}(\tilde H)$, $\|V_{\mathrm{CMP}} - \tilde V_{\mathrm{CMP}}\| \le \eta_{\mathrm{CMP}}$, and $\|P_1 \tilde H P_1 - \tilde{\mathcal{E}}(H_{\mathrm{DQC}} + C_{\mathrm{CMP}}I)\| \le \epsilon_{\mathrm{CMP}}$. *(In particular, since $\|H_{\mathrm{DQC}}\| \ge \lambda_{2^{N_q-1}+1}(H_{\mathrm{DQC}}) \ge \frac{3}{2}\eta = \eta + \delta$, we have $\tau = \Lambda_1 + C_{\mathrm{Ray}} > C_{\mathrm{tot}} + \eta + \delta$.)*

4. **Rayudu parameters (`arXiv:2607.03278v3`, App. B):**
   Set $\mu_{i,j} := \frac{8}{3}\nu_{i,j} > 0$, $C_{\mathrm{Ray}} := \frac{3}{4}\sum_{(i,j)\in\mathcal{I}}\mu_{i,j}$, $C_{\mathrm{tot}} := C_{\mathrm{CMP}} + C_{\mathrm{Ray}}$, $\tau := \Lambda_1 + C_{\mathrm{Ray}}$, and
   $$\Lambda := \max\!\left\{6\sum_{(i,j)\in\mathcal{I}}\sqrt{\mu_{i,j}},\; 3\sum_{(i,j)\in\mathcal{I}}\mu_{i,j}\right\} = \mathrm{poly}(N_q, 1/\epsilon).$$
   Notice $\|\tilde H + C_{\mathrm{Ray}}I\| \le 2\sum\nu_{i,j} + \frac{3}{4}\sum\mu_{i,j} = \frac{3}{2}\sum\mu_{i,j} \le \Lambda$, and since $\tilde H$ simulates $H_{\mathrm{DQC}} + C_{\mathrm{CMP}}I$ with eigenvalue spread $\ge \frac{3}{2}\eta - 1 - 2\epsilon_{\mathrm{CMP}} \ge 2$, we have $2\|\tilde H\| \ge 2 \implies \|\tilde H\| \ge 1 \implies C_{\mathrm{Ray}} = 2\sum\nu_{i,j} \ge \|\tilde H\| \ge 1 > \epsilon_{\mathrm{sim}}$, hence $C_{\mathrm{tot}} \ge C_{\mathrm{Ray}} \ge 1 > \epsilon_{\mathrm{sim}}$ (and $b_0 := C_{\mathrm{tot}} - \epsilon_{\mathrm{sim}} > 0$).

   Let $K_\gamma := 1 + 4\|\tilde H + C_{\mathrm{Ray}}I\|/\gamma = \mathrm{poly}(N_q, 1/\epsilon)$. Choose Rayudu simulation error $\delta_R > 0$ and encoding error $\eta_R > 0$ satisfying
   $$\delta_R < \frac{\gamma}{4}, \qquad \delta_R K_\gamma \le \frac{\epsilon_{\mathrm{sim}}}{4}, \qquad \frac{8\tau\delta_R}{\gamma} \le \frac{\delta\tilde\epsilon}{144}, \qquad \eta_R \le \frac{\tilde\epsilon}{24}.$$
   Choose an **integer** penalty scale
   $$\Delta := \left\lceil \max\!\left\{\Delta_{\mathrm{BH}}(\Lambda, \delta_R, \eta_R),\; 16(\Lambda+1)^2,\; 2(\tau + \delta + 1),\; 8\right\}\right\rceil = \mathrm{poly}(N_q, 1/\epsilon),$$
   where $\Delta_{\mathrm{BH}} = O(\delta_R^{-2}\Lambda^6 + \eta_R^{-2}\Lambda^2)$ is the threshold of `2607.03278v3` Theorem 7 (`\label{thm: second order simulation}`), so that with cutoff $\Lambda_2 := \Delta/2$, the weighted base Laplacian $\Delta_{u,m-1}(\mathrm{Cl}(G))$ (with $u_v = \sqrt{\Delta}$ for $v\in V_{\mathrm{tri}}$ and $u_x = \sqrt{\mu_{i,j}}$ for $x\in\{x_{i,j},y_{i,j},z_{i,j}\}$) satisfies
   $$\bigl\|\Delta_{u,m-1}(\mathrm{Cl}(G))_{\le\Lambda_2} - \tilde V(\tilde H + C_{\mathrm{Ray}}I)\tilde V^\dagger\bigr\| \le \delta_R$$
   and $\|V - \tilde V\| \le \eta_R$. *(Note that $K_\gamma \ge 1$ and $\delta_R K_\gamma \le \epsilon_{\mathrm{sim}}/4 \le 1/16 < 1$ force $\delta_R < 1$, hence $\Lambda + \delta_R < \Lambda + 1 < \Delta/4$ for $\Delta \ge 16(\Lambda+1)^2$. Moreover, writing $\Delta_{u,m-1} = \Delta H_0 + \Delta^{1/2}V_{\mathrm{main}} + V_{\mathrm{extra}}$ with $V_{\mathrm{extra}} \succeq 0$, $\|V_{\mathrm{main}}\| \le \Lambda$, and $H_0 \succeq I$ on $(\ker H_0)^\perp$ of codimension $2^m$, Courant–Fischer gives $\lambda_{2^m+1}(\Delta_{u,m-1}) \ge \Delta - \sqrt{\Delta}\,\Lambda > \frac{3}{4}\Delta$. Thus $\Delta_{u,m-1}$ has a spectral gap containing $(\Lambda + \delta_R, \frac{3}{4}\Delta)$, of width $> \Delta/2$, around $\Lambda_2 = \Delta/2$.)*

5. **Integer blow-up rounding factor $L$ and multiplicities:**
   Set
   $$\epsilon_{\mathrm{round}} := \min\!\left\{\frac{\gamma}{12},\;\frac{\epsilon_{\mathrm{sim}}}{12 K_\gamma},\;\frac{\delta\tilde\epsilon}{288}\cdot\frac{\gamma}{12\tau},\;\frac{\Delta}{8}\right\} = \frac{1}{\mathrm{poly}(N_q, 1/\epsilon)},$$
   $$L := \left\lceil \max\!\left\{\frac{144 k_{\mathrm{int}}^2 \Delta}{\epsilon_{\mathrm{round}}^2},\;\frac{6 k_{\mathrm{int}}}{\epsilon_{\mathrm{round}}},\;100 k_{\mathrm{int}}^2\right\}\right\rceil = \mathrm{poly}(N_q, 1/\epsilon),$$
   and define the **exact positive integer** block sizes
   $$M_{\mathrm{tri}} := L\Delta \in \mathbb{Z}_{\ge 1}, \qquad M_{\mathrm{med}}(x_{i,j}) = M_{\mathrm{med}}(y_{i,j}) = M_{\mathrm{med}}(z_{i,j}) := \lceil L\mu_{i,j}\rceil \in \mathbb{Z}_{\ge 1}.$$
   Let $\widehat G$ be the resulting unweighted blow-up graph, with
   $$N = |V(\widehat G)| = 3m L\Delta + 3\sum_{(i,j)\in\mathcal{I}}\lceil L\mu_{i,j}\rceil = \mathrm{poly}(N_q, 1/\epsilon),$$
   and simplex degree $d = m - 1 \le 3m - 1 < N$. Note that $\widehat G$ is explicitly constructible in classical polynomial time.

**Lemma 3 (Rounding, spectral accuracy, decoupling, and state preparation).**
With the parameters above, define $\eta' := \eta + C_{\mathrm{tot}} + \epsilon_{\mathrm{sim}}$, $\delta' := \delta - 3\epsilon_{\mathrm{sim}} \ge \frac{7}{10}\delta$, and $\Lambda' := \max\{6\sum\sqrt{\mu'_{i,j}}, 3\sum\mu'_{i,j}\}$ where $\mu'_{i,j} = \lceil L\mu_{i,j}\rceil/L$. Then:
1. *(Zero lower-bound rounding error)* $\|\Delta_{u',m-1}(\mathrm{Cl}(G)) - \Delta_{u,m-1}(\mathrm{Cl}(G))\| \le \epsilon_{\mathrm{round}}$ and $\Lambda' \le \Lambda + 1$.
2. *(Complete decoupling of $T^\perp$)* $\widehat\Delta_{m-1}|_{T^\perp} \succeq \frac{3}{4}L\Delta\,I$, with $\frac{3}{4}\Delta > \tau + \delta + 1 > \eta' + \delta'$.
3. *(Exact low-energy spectrum)* The eigenvalues of $\widehat\Delta_{m-1}/L$ in $[0, \tau]$ coincide (with identical multiplicities) with those of $\Delta_{u',m-1}(\mathrm{Cl}(G))$ in $[0, \tau]$. In particular, letting $\lambda_0(H_{\mathrm{DQC}}) \le \dots \le \lambda_{2^{N_q-1}-1}(H_{\mathrm{DQC}})$ be the low-energy eigenvalues of $H_{\mathrm{DQC}}$ (0-indexed):
   - $\dim\mathcal{S}_{\le L\eta'}(\widehat\Delta_{m-1}) = 2^{N_q}$ (exact doubled multiplicity from complex-to-real CMP encoding);
   - for every $i = 0,\dots,2^{N_q-1}-1$ and $r\in\{0,1\}$,
     $$\bigl|\lambda_{2i+r}(\widehat\Delta_{m-1}/L) - (\lambda_i(H_{\mathrm{DQC}}) + C_{\mathrm{tot}})\bigr| \le \epsilon_{\mathrm{sim}},$$
     so all $2^{N_q}$ eigenvalues below $L\eta'$ lie inside $[L b_0, L(C_{\mathrm{tot}} + 1 + \epsilon_{\mathrm{sim}})] \subseteq [L b_0, L b_1]$ where $b_0 = C_{\mathrm{tot}} - \epsilon_{\mathrm{sim}} > 0$ and $b_1 = C_{\mathrm{tot}} + 2 + \epsilon_{\mathrm{sim}} < \eta'$;
   - $\widehat\Delta_{m-1}/L$ has no eigenvalues in $(\eta', \eta' + \delta']$ (nor in $(b_1, b_1 + \frac{1}{2}]$).
4. *(Efficient state preparation)* There is a polynomial-size quantum circuit preparing a state $\tilde\rho$ in the canonical compact simplex register of $C_{m-1}(\mathrm{Cl}(\widehat G))$ such that
   $$\|\tilde\rho - \rho_{\mathcal{S}_{\le L\eta'}(\widehat\Delta_{m-1})}\|_1 \le \frac{\tilde\epsilon}{3}.$$

*Proof.*
(1) Since $u'_v = u_v = \sqrt{\Delta}$ on $V_{\mathrm{tri}}$ and there are no mediator–mediator edges, Lemma 1(1) gives
$$\Delta_{u',m-1} - \Delta_{u,m-1} = \sum_{x\in V_{\mathrm{med}}}\sum_{v\in N(x)} \sqrt{\Delta}(u'_x - u_x)(P_x a_x^\dagger a_v P_v + P_v a_v^\dagger a_x P_x) + \sum_{x\in V_{\mathrm{med}}}\big((u'_x)^2 - u_x^2\big)P_x.$$
Because $0 \le \mu'_{i,j} - \mu_{i,j} \le L^{-1}$, we have $0 \le u'_x - u_x = \sqrt{\mu'_{i,j}} - \sqrt{\mu_{i,j}} \le L^{-1/2}$ (requiring **no** lower bound on $\mu_{i,j}$!). Each hopping term $P_x a_x^\dagger a_v P_v + \mathrm{h.c.}$ acts as $\begin{pmatrix}0&1\\1&0\end{pmatrix}$ on disjoint admissible pairs and $0$ elsewhere, so has operator norm $\le 1$, and $\|P_x\| \le 1$. With $|V_{\mathrm{med}}| = 3k_{\mathrm{int}}$ and $|N(x)| = 2$,
$$\|\Delta_{u',m-1} - \Delta_{u,m-1}\| \le 6k_{\mathrm{int}}\sqrt{\Delta}\,L^{-1/2} + 3k_{\mathrm{int}}L^{-1} \le \frac{\epsilon_{\mathrm{round}}}{2} + \frac{\epsilon_{\mathrm{round}}}{2} = \epsilon_{\mathrm{round}}.$$
Also $\Lambda' \le \Lambda + 6k_{\mathrm{int}}L^{-1/2} + 3k_{\mathrm{int}}L^{-1} \le \Lambda + 0.6 + 0.03 < \Lambda + 1$ since $L \ge 100k_{\mathrm{int}}^2$.

(2) By Lemma 2(3)–(4) and $2\sum_{x\in V_{\mathrm{med}}}\sqrt{M_{\mathrm{med}}(x)} = 6\sum_{(i,j)\in\mathcal{I}}\sqrt{L\mu'_{i,j}} \le \sqrt{L}\,\Lambda'$,
$$\widehat\Delta_{m-1}\big|_{T^\perp} \succeq L\big(\Delta - \sqrt{\Delta}\,\Lambda'\big)I \ge \frac{3}{4}L\Delta\,I,$$
using $\Delta \ge 16(\Lambda+1)^2 \ge 16(\Lambda')^2 \implies \Lambda' \le \sqrt{\Delta}/4$. Since $\Delta \ge 2(\tau + \delta + 1)$ and $\eta' + \delta' = \eta + C_{\mathrm{tot}} + \delta - \epsilon_{\mathrm{sim}} < \tau + \delta$, we have $\frac{3}{4}\Delta > \frac{3}{2}(\tau+\delta+1) > \eta' + \delta'$.

(3) By (2) and Lemma 2(2), the spectrum of $\widehat\Delta_{m-1}/L$ in $[0, \tau]$ equals that of $\Delta_{u',m-1}(\mathrm{Cl}(G))$ in $[0, \tau]$ via the isometry $\Phi$. Write $Q'_{\Lambda_2} := P_{\le\Lambda_2}(\Delta_{u',m-1})$ and $Q_{\Lambda_2} := P_{\le\Lambda_2}(\Delta_{u,m-1})$. By Weyl's inequality and $\epsilon_{\mathrm{round}} \le \Delta/8$, all $2^m$ low eigenvalues of $\Delta_{u',m-1}$ lie in $[0, \Lambda + \delta_R + \epsilon_{\mathrm{round}}] \subset [0, \frac{3}{8}\Delta)$ while all remaining eigenvalues of $\Delta_{u',m-1}$ are $> \frac{3}{4}\Delta - \epsilon_{\mathrm{round}} \ge \frac{5}{8}\Delta$. Thus $\mathrm{rank}\,Q'_{\Lambda_2} = \mathrm{rank}\,Q_{\Lambda_2} = 2^m$, $\|\Delta_{u,m-1}Q_{\Lambda_2}\| \le \Lambda + \delta_R < \frac{1}{4}\Delta$, and $\|Q'_{\Lambda_2}\Delta_{u',m-1}\| \le \Lambda + \delta_R + \epsilon_{\mathrm{round}}$. Applying the Davis–Kahan $\sin\Theta$ theorem across the gap $\frac{5}{8}\Delta - \frac{1}{4}\Delta = \frac{3}{8}\Delta$ gives $\|Q'_{\Lambda_2} - Q_{\Lambda_2}\| \le \frac{8}{3}\epsilon_{\mathrm{round}}/\Delta$. By the exact telescoping identity (using $Q'_{\Lambda_2}\Delta_{u',m-1} = \Delta_{u',m-1}Q'_{\Lambda_2}$),
$$Q'_{\Lambda_2}\Delta_{u',m-1}Q'_{\Lambda_2} - Q_{\Lambda_2}\Delta_{u,m-1}Q_{\Lambda_2} = Q'_{\Lambda_2}(\Delta_{u',m-1} - \Delta_{u,m-1})Q_{\Lambda_2} + (Q'_{\Lambda_2} - Q_{\Lambda_2})(\Delta_{u,m-1}Q_{\Lambda_2}) + (Q'_{\Lambda_2}\Delta_{u',m-1})(Q'_{\Lambda_2} - Q_{\Lambda_2}),$$
and therefore
$$\|(\Delta_{u',m-1})_{\le\Lambda_2} - (\Delta_{u,m-1})_{\le\Lambda_2}\| \le \epsilon_{\mathrm{round}} + \bigl(2(\Lambda+\delta_R) + \epsilon_{\mathrm{round}}\bigr)\cdot\frac{8\epsilon_{\mathrm{round}}}{3\Delta} \le \left(1 + \frac{8}{3}\cdot\frac{5}{8}\right)\epsilon_{\mathrm{round}} = \frac{8}{3}\epsilon_{\mathrm{round}} < 3\epsilon_{\mathrm{round}}.$$
Setting $\delta'_R := \delta_R + 3\epsilon_{\mathrm{round}}$, our choices of $\delta_R$ and $\epsilon_{\mathrm{round}}$ give $\delta'_R < \gamma/2$, $\delta'_R K_\gamma \le \epsilon_{\mathrm{sim}}/2$, and $4\tau\delta'_R/\gamma \le \delta\tilde\epsilon/144$. Applying the exact triangle-inequality + Davis–Kahan argument from `arXiv:2607.03278v3` Appendix C.1 (Lemma 10) with $Q'_\tau := P_{\le\tau}(\Delta_{u',m-1})$ gives $\|Q'_\tau - \tilde V P_1 \tilde V^\dagger\| \le 2\delta'_R/\gamma$ and
$$\bigl\|(\Delta_{u',m-1})_{\le\tau} - (\tilde V\circ\tilde{\mathcal{E}})(H_{\mathrm{DQC}} + C_{\mathrm{tot}}I)\bigr\| \le \epsilon_{\mathrm{CMP}} + \delta'_R K_\gamma \le \epsilon_{\mathrm{sim}}.$$
*(Note on rank: $\delta'_R < \gamma/2$ gives $\|Q'_\tau - \tilde V P_1 \tilde V^\dagger\| \le 2\delta'_R/\gamma < 1$, forcing $\mathrm{rank}\,Q'_\tau = \mathrm{rank}(\tilde V P_1 \tilde V^\dagger)$.)*
Let $A_1 := (\Delta_{u',m-1})_{\le\tau}$ and $A_0 := (\tilde V\circ\tilde{\mathcal{E}})(H_{\mathrm{DQC}} + C_{\mathrm{tot}}I)$, both PSD and supported on subspaces of the same dimension $r_1 := \mathrm{rank}\,P_1$. Because $C_{\mathrm{tot}} \ge 1 > \epsilon_{\mathrm{sim}}$, all $r_1$ eigenvalues of $A_0$ on $\operatorname{im}(\tilde V P_1 \tilde V^\dagger)$ are $\ge C_{\mathrm{tot}} > \epsilon_{\mathrm{sim}}$, so the top $r_1$ eigenvalues of $A_0$ are $\lambda_i(H_{\mathrm{DQC}}) + C_{\mathrm{tot}}$ (each doubled) and the top $r_1$ eigenvalues of $A_1$ are the $r_1$ eigenvalues of $\Delta_{u',m-1}$ in $[0, \tau]$ (since all nonzero eigenvalues of $A_1$ are $\ge C_{\mathrm{tot}} - \epsilon_{\mathrm{sim}} > 0$ by Weyl!). By Weyl's inequality $\|A_1 - A_0\| \le \epsilon_{\mathrm{sim}}$, each pair satisfies $|\lambda_{2i+r}(\Delta_{u',m-1}) - (\lambda_i(H_{\mathrm{DQC}}) + C_{\mathrm{tot}})| \le \epsilon_{\mathrm{sim}}$ ($r\in\{0,1\}$, 0-indexed). Since $H_{\mathrm{DQC}}$ has exactly $2^{N_q-1}$ eigenvalues in $[0, 1]$ and all others $\ge \frac{3}{2}\eta$, all $2^{N_q}$ low eigenvalues of $\Delta_{u',m-1}$ lie in $[C_{\mathrm{tot}} - \epsilon_{\mathrm{sim}}, C_{\mathrm{tot}} + 1 + \epsilon_{\mathrm{sim}}] \subseteq [b_0, b_1]$, while the next eigenvalue is $\ge C_{\mathrm{tot}} + \frac{3}{2}\eta - \epsilon_{\mathrm{sim}} = \eta' + \delta - 2\epsilon_{\mathrm{sim}} > \eta' + \delta'$ (strictly excluding the right endpoint of $(\eta', \eta' + \delta']$ for $\delta' = \delta - 3\epsilon_{\mathrm{sim}}$; and since $\eta \ge 4$ and $\epsilon_{\mathrm{sim}} \le \frac{1}{4}$, $\eta' - b_1 = \eta - 2 \ge 2$, leaving no eigenvalue in $(b_1, b_1 + \frac{1}{2}]$).

(4) Define $\tilde\rho := \Phi\bigl(\frac{1}{2}(V\circ\mathcal{E})(\rho_{\mathrm{hist}})\bigr)\Phi^\dagger$ (with the $\frac{1}{2}$ normalizing the doubled rank $2\cdot 2^{N_q-1} = 2^{N_q}$ from complex-to-real CMP encoding, i.e., $\frac{1}{2}\mathcal{E}(\rho) = V_{\mathrm{CMP}}\big(\frac{1}{2}(\rho\otimes|0\rangle\langle 0| + \bar\rho\otimes|1\rangle\langle 1|)\big)V_{\mathrm{CMP}}^\dagger$).
- *Circuit efficiency:* $\rho_{\mathrm{hist}}$ is prepared in $\mathrm{poly}(N_q)$ gates (`2607.03278v3` Lemma 8); preparing a maximally mixed bit $c\in\{0,1\}$ controlling complex conjugation of the gates $U_t$ yields $\frac{1}{2}(\rho_{\mathrm{hist}}\otimes|0\rangle\langle 0| + \bar\rho_{\mathrm{hist}}\otimes|1\rangle\langle 1|)$ in $\mathrm{poly}(N_q)$ gates; applying the product of local isometries $V_{\mathrm{CMP}}$ takes $\mathrm{poly}(m)$ gates; finally, $\Phi\circ V$ maps each computational basis state $|x_1\cdots x_m\rangle$ to $\widehat S_{1,x_1}\cdots \widehat S_{m,x_m}|\mathrm{vac}\rangle$, where
  $$\widehat S_{i,0} = \frac{-2\widehat a_{i_1}^\dagger + (1+\sqrt{3})\widehat a_{i_2}^\dagger + (1-\sqrt{3})\widehat a_{i_3}^\dagger}{2\sqrt{3}}, \qquad \widehat S_{i,1} = \frac{-2\widehat a_{i_1}^\dagger + (1-\sqrt{3})\widehat a_{i_2}^\dagger + (1+\sqrt{3})\widehat a_{i_3}^\dagger}{2\sqrt{3}},$$
  and $\widehat a_{i_r}^\dagger = M_{\mathrm{tri}}^{-1/2}\sum_{s\in\widehat{\bm B}_{i_r}} a_s^\dagger$. Because the $m$ triangles are pairwise disjoint and ordered $1 < 2 < \dots < m$ in our vertex ordering, every tuple $(v_1, \dots, v_m)$ with $v_i\in\bigcup_{r=1}^3 \widehat{\bm B}_{i_r}$ is **already strictly ascending** (sign $+1$ identically!). In the compact simplex encoding (storing $m$ vertex indices of $\lceil\log_2 N\rceil$ bits each), implementing $\Phi\circ V$ performs independently on each qubit $i=1,\dots,m$ a constant-size rotation $|x_i\rangle \mapsto \sum_{r=1}^3 c_{x_i,r}|i_r\rangle$, prepares the uniform superposition $M_{\mathrm{tri}}^{-1/2}\sum_{s=0}^{M_{\mathrm{tri}}-1}|s\rangle$ on $\lceil\log_2 M_{\mathrm{tri}}\rceil$ qubits in $O(\log M_{\mathrm{tri}})$ gates (standard exact uniform-superposition circuit), and maps $(i_r, s)$ to its canonical vertex index. Total gate count is $\mathrm{poly}(N_q, 1/\epsilon)$.
- *Trace-distance bound:* Let $\rho_1 := \frac{1}{2}(\tilde V\circ\tilde{\mathcal{E}})(\rho_{\mathcal{S}_{\le\eta}(H_{\mathrm{DQC}})})$ (uniform mixture of rank $2^{N_q}$). By triangle inequality and isometry invariance of trace norm (using $\|A B A^\dagger - \tilde A B \tilde A^\dagger\|_1 \le 2\|A - \tilde A\|_{\mathrm{op}}\|B\|_1$):
  - $\|\tilde\rho - \Phi(\frac{1}{2}(\tilde V\circ\tilde{\mathcal{E}})(\rho_{\mathrm{hist}}))\Phi^\dagger\|_1 \le 2\eta_R + 2\eta_{\mathrm{CMP}} \le \frac{\tilde\epsilon}{6}$;
  - $\|\Phi(\frac{1}{2}(\tilde V\circ\tilde{\mathcal{E}})(\rho_{\mathrm{hist}}))\Phi^\dagger - \Phi(\rho_1)\Phi^\dagger\|_1 = \|\rho_{\mathrm{hist}} - \rho_{\mathcal{S}_{\le\eta}(H_{\mathrm{DQC}})}\|_1 \le \frac{\tilde\epsilon}{12}$;
  - To bound $\|\Phi(\rho_1)\Phi^\dagger - \rho_{\mathcal{S}_{\le L\eta'}(\widehat\Delta_{m-1})}\|_1 = \|\rho_1 - \rho_{\mathcal{S}_{\le\eta'}(\Delta_{u',m-1})}\|_1$, apply the Davis–Kahan $\sin\Theta$ theorem to the two Hermitian operators $B_1 := A_1 + \tau(I - Q'_\tau)$ and $B_0 := A_0 + \tau(I - \tilde V P_1 \tilde V^\dagger)$. We have
    $$\|B_1 - B_0\| \le \|A_1 - A_0\| + 2\tau\|Q'_\tau - \tilde V P_1 \tilde V^\dagger\| \le \epsilon_{\mathrm{sim}} + \frac{4\tau\delta'_R}{\gamma} \le \frac{\delta\tilde\epsilon}{144} + \frac{\delta\tilde\epsilon}{144} = \frac{\delta\tilde\epsilon}{72}.$$
    On $\operatorname{im}((\tilde V\circ\tilde{\mathcal{E}})(P_{\le\eta}(H_{\mathrm{DQC}})))$, all eigenvalues of $B_0$ are $\le \eta + C_{\mathrm{tot}}$, while on $\mathcal{S}_{\le\eta'}(\Delta_{u',m-1})^\perp$, all eigenvalues of $B_1$ are $\ge \min\{\eta + C_{\mathrm{tot}} + \delta - \epsilon_{\mathrm{sim}},\, \tau\} = \eta + C_{\mathrm{tot}} + \delta - \epsilon_{\mathrm{sim}}$. The gap is $\delta - \epsilon_{\mathrm{sim}} \ge 0.9\delta$, so the equal-rank ($2^{N_q}$) projectors satisfy $\|(\tilde V\circ\tilde{\mathcal{E}})(P_{\le\eta}(H_{\mathrm{DQC}})) - P_{\le\eta'}(\Delta_{u',m-1})\|_{\mathrm{op}} \le \frac{\delta\tilde\epsilon/72}{0.9\delta} < \frac{\tilde\epsilon}{60}$, yielding trace distance $\le \frac{\tilde\epsilon}{30}$.
  Summing gives $\|\tilde\rho - \rho_{\mathcal{S}_{\le L\eta'}(\widehat\Delta_{m-1})}\|_1 \le (\frac{1}{6} + \frac{1}{12} + \frac{1}{30})\tilde\epsilon = \frac{17}{60}\tilde\epsilon < \frac{\tilde\epsilon}{3}$. $\square$

---

## 5. Proof of the Main Theorem

Set $A := \widehat\Delta_{m-1}/(2N)$ (note $0 \preceq A \preceq \frac{1}{2}I$ by Lemma 1(2)) and define the rescaling factor $\alpha := \frac{L}{2N}$. Since $N = 3m L\Delta + 3\sum_{(i,j)}\lceil L\mu_{i,j}\rceil$, the factor $L$ cancels asymptotically:
$$\alpha = \frac{1}{6m\Delta + 6\sum_{(i,j)}\mu'_{i,j}} \ge \frac{1}{\mathrm{poly}(N_q, 1/\epsilon)} \ge \frac{1}{\mathrm{poly}(N)},$$
and $\alpha\eta' \le \frac{\eta'}{6m\Delta} < \frac{1}{6m} < 1$. All eigenvalues of $A$ below $\alpha\eta'$ lie in $[\alpha b_0, \alpha b_1]$ with $\alpha b_0 > 0$, $\alpha b_1 < \alpha\eta' < 1$, and $A$ has no eigenvalues in $(\alpha\eta', \alpha(\eta'+\delta')]$ nor in $(\alpha b_1, \alpha(b_1 + \frac{1}{2})]$.

### 5.1 Proof of (1): Unweighted `LESD` is $\mathsf{DQC}_1$-hard

Split $[b_0, b_1]$ (length $b_1 - b_0 = 2 + 2\epsilon_{\mathrm{sim}} \le 2.5 < 3$) into $M_{\mathrm{quad}} = \lceil 9/\epsilon\rceil$ subintervals of width $\Delta_{\mathrm{grid}} := (b_1 - b_0)/M_{\mathrm{quad}} < \epsilon/3$, with endpoints $x_j := b_0 + (j+1)\Delta_{\mathrm{grid}}$ ($j = -1, 0, \dots, M_{\mathrm{quad}}-1$). Set $\xi := \min\{\Delta_{\mathrm{grid}}/3, \frac{1}{2}, \delta'/2\} \ge 1/\mathrm{poly}(N_q, 1/\epsilon)$.

Query the unweighted `LESD` oracle on $(A, \alpha\eta', \alpha\delta', \alpha\xi, \tilde\epsilon)$ at $b = \alpha x_j \in [0, \alpha\eta']$ for $j = 0, \dots, M_{\mathrm{quad}}-1$ (all parameter lower bounds are $\ge 1/\mathrm{poly}(N)$, and by Lemma 3(4) the state-preparation condition $\|\tilde\rho - \rho_{\mathcal{S}_{\le\alpha\eta'}(A)}\|_1 \le \tilde\epsilon/3$ holds for every query!). Denote the outputs by $\tilde\chi_j$ (amplify success probability by majority vote so all $M_{\mathrm{quad}}$ queries succeed simultaneously with probability $\ge 2/3$).

Let $Y_j = \tilde y_j + \tilde\gamma_j$ with $\tilde y_j = 2^{-N_q}\#\{\lambda_i(\widehat\Delta_{m-1}/L) \le x_j\}$, $0 \le \tilde\gamma_j \le 2^{-N_q}\#\{x_j < \lambda_i(\widehat\Delta_{m-1}/L) \le x_j + \xi\}$, and $|\tilde\chi_j - Y_j| \le \tilde\epsilon$. Set $\chi_0 = \tilde\chi_0$, $\chi_j = \tilde\chi_j - \tilde\chi_{j-1}$ ($j\ge 1$), and similarly $y_j, \gamma_j$. Because there are zero eigenvalues below $b_0$ and zero in $(b_1, b_1 + \xi]$, we have $\tilde y_{M_{\mathrm{quad}}-1} = 1$, $\tilde\gamma_{M_{\mathrm{quad}}-1} = 0$, and $\sum_{j=0}^{M_{\mathrm{quad}}-1} y_j = 1$. Define the classical postprocessing estimate
$$\widehat E := b_0 + \sum_{j=0}^{M_{\mathrm{quad}}-1} \chi_j (j+1)\Delta_{\mathrm{grid}}, \qquad \Gamma := b_0 + \sum_{j=0}^{M_{\mathrm{quad}}-1} (y_j + \gamma_j)(j+1)\Delta_{\mathrm{grid}} = \sum_{j=0}^{M_{\mathrm{quad}}-1} (y_j + \gamma_j) x_j.$$
Exact quadrature bounds (mirroring `arXiv:2607.03278v3` Appendix A.3, with shifted origin $b_0$ eliminating the $\eta'$-dependence of $\tilde\epsilon$):
- $|\Gamma - \widehat E| \le \sum_{j=0}^{M_{\mathrm{quad}}-1} 2\tilde\epsilon (j+1)\Delta_{\mathrm{grid}} \le 2 M_{\mathrm{quad}}\tilde\epsilon(b_1 - b_0) < 6 M_{\mathrm{quad}}\tilde\epsilon = \epsilon/3$;
- $|\sum_{j=0}^{M_{\mathrm{quad}}-1} y_j x_j - 2^{-N_q}\sum_{\lambda_i\le\eta'}\lambda_i(\widehat\Delta_{m-1}/L)| \le \Delta_{\mathrm{grid}} < \epsilon/3$;
- $\sum_{j=0}^{M_{\mathrm{quad}}-1} \gamma_j x_j = \tilde\gamma_{M_{\mathrm{quad}}-1} x_{M_{\mathrm{quad}}-1} - \Delta_{\mathrm{grid}}\sum_{j=1}^{M_{\mathrm{quad}}-1}\tilde\gamma_{j-1} = -\Delta_{\mathrm{grid}}\sum_{j=1}^{M_{\mathrm{quad}}-1}\tilde\gamma_{j-1}$, whose magnitude is $\le \Delta_{\mathrm{grid}} < \epsilon/3$ (since the intervals $(x_{j-1}, x_{j-1}+\xi]$ are pairwise disjoint for $\xi \le \Delta_{\mathrm{grid}}/3$, giving $\sum \tilde\gamma_{j-1} \le 1$).

By the triangle inequality, $|\widehat E - 2^{-N_q}\sum_{\lambda_i\le\eta'}\lambda_i(\widehat\Delta_{m-1}/L)| \le \epsilon$. Combining with Lemma 3(3) (error $\le \epsilon_{\mathrm{sim}} \le \epsilon/6$) and the $H_{\mathrm{DQC}}$ accuracy (error $\le \epsilon/12$), we obtain
$$\bigl|(1 - (\widehat E - C_{\mathrm{tot}})) - \mu_{\mathrm{yes}}\bigr| \le \epsilon + \frac{\epsilon}{6} + \frac{\epsilon}{12} = \frac{5}{4}\epsilon,$$
which decides any $\mathsf{DQC}_1$ promise instance (choose $\epsilon$ sufficiently small inverse-polynomial, e.g., $\frac{2}{5}$ times the promise gap). Notice that replacing $A = \widehat\Delta_{m-1}/(2N)$ by unrescaled $\widehat\Delta_{m-1}$ simply drops the factor $\frac{1}{2N}$ from $\alpha$. $\square$

### 5.2 Proof of (2): Unweighted `LENS` is $\mathsf{DQC}_1$-hard

Query the unweighted `LENS` oracle on $(A, \alpha\eta', \alpha\delta', \alpha\epsilon/2)$ (note $\alpha\epsilon/2 \ge 1/\mathrm{poly}(N)$). If it returns $\chi$, output $1 - (\chi/\alpha - C_{\mathrm{tot}})$, which estimates $\mu_{\mathrm{yes}}$ to error $\epsilon/2 + \epsilon_{\mathrm{sim}} + \epsilon/12 \le \frac{3}{4}\epsilon$. For any prescribed state-preparation accuracy $\tau_0 = 1/\mathrm{poly}(N_q)$ fixed before choosing $\Delta$ and $L$, setting $\tilde\epsilon := 3\tau_0$ in Lemma 3(4) yields $\|\tilde\rho - \rho_{\mathcal{S}_{\le\alpha\eta'}(A)}\|_1 \le \tau_0$.

*(Honest caveat on `2607.03278v3` Theorem 1's exact state-prep clause: Theorem 1 asks for $\|\tilde\rho - \rho_{\mathcal{S}_{\le\eta}}\|_1 \le \epsilon_A/(3\max\{1,\|A\|\})$. For $A = \widehat\Delta_{m-1}/(2N)$, $\epsilon_A = \alpha\epsilon/2 = \Theta(\epsilon/(m\Delta))$ scales as $\Delta^{-1}$, whereas the bare raw Rayudu encoding satisfies $\|V - \tilde V\| = O(\Lambda/\sqrt{\Delta})$, scaling only as $\Delta^{-1/2}$. Thus we do **not** claim the bare raw encoding $V$ meets $\epsilon_A/3$ for `2607.03278v3` Theorem 1's `LENS` formulation without higher-order dressed state preparation; by contrast, `LESD` (part 1) avoids this completely because its error $\tilde\epsilon = \Theta(\epsilon^2)$ is dimensionless and independent of $\Delta, L, N$.)*

### 5.3 Proof of (3): Unweighted `NQHP` is $\mathsf{DQC}_1$-hard

Identical to `arXiv:2607.03278v3` Appendix C.2 (`\label{sec:NQHP}`): for each `LESD` query $(A, \alpha\eta', \alpha\delta', \alpha\xi, \tilde\epsilon, b = \alpha x_j)$ in Section 5.1, query unweighted `NQHP` with $\widehat G_1 = \widehat G_2 = \widehat G$, degree $d = m-1$, $\hat\eta := \alpha(\eta' + \xi)$, $\hat\delta := \alpha(\delta' - \xi)$, cutoff $b = \alpha x_j$, smoothing width $\alpha\xi$, and error $\tilde\epsilon$. Because $\alpha\delta' > \alpha\xi$ and $A$ has no eigenvalue in $(\alpha\eta', \alpha(\eta'+\delta')]$, we have $\mathcal{S}_{\le\hat\eta}(A) = \mathcal{S}_{\le\alpha\eta'}(A)$ (so $\tilde\beta^1_{d,\hat\eta} = \dim\mathcal{S}_{\le\alpha\eta'}(A) = 2^{N_q}$ and $\rho_{\mathrm{Im}\,\mathcal{P}_{1,\hat\eta}}$ is approximated to trace distance $\tilde\epsilon/3$ by Lemma 3(4)), $b + \alpha\xi \le \hat\eta$ (since $x_j + \xi \le b_1 + \frac{1}{2} < \eta'$), $\mathrm{Im}\,\mathcal{P}_{2,b}|_{\mathrm{Im}\,\mathcal{P}_{1,\hat\eta}} = \mathcal{S}_{\le b}(A)$, and $\mathcal{P}_{2,b}\Pi_{\mathrm{Im}\,\mathcal{P}_{1,\hat\eta}}\mathcal{P}_{2,b} = \mathcal{P}_{2,b}$ (large-overlap parameter $a_{\min} = 1$). *(Note: `2607.03278v3` Problem 6 / Theorem 6 writes "prepares $\rho_{\mathrm{Im}\,\mathcal{P}_{1,\eta}}$" verbatim, while Appendix C.2 supplies the $\tilde\epsilon/3$-approximate circuit inherited from `LESD`; the same applies here.)*

---

## 6. Why Gap #2 (Full-Space Normalizer $\dim C_k(X)$) Remains Open

In our unweighted blow-up $\widehat G$, choosing one copy from each of the $m$ disjoint encoding triangles (with any of the 3 vertices per triangle) already gives at least $(3M_{\mathrm{tri}})^m$ distinct $(m-1)$-simplices in $\mathrm{Cl}(\widehat G)$, so
$$\frac{\dim \mathcal{S}_{\le L\eta'}(\widehat\Delta_{m-1})}{\dim C_{m-1}(\mathrm{Cl}(\widehat G))} \le \frac{2^{N_q}}{(3M_{\mathrm{tri}})^m} = 2^{-\Omega(m\log M_{\mathrm{tri}})}.$$
For any cutoff $b \le \alpha\eta'$, the full-space spectral density $F(b)$ in `PC-009331` is therefore exponentially close to $0$ and indistinguishable from $0$ at inverse-polynomial additive precision $\epsilon \ge 1/\mathrm{poly}(N)$. (Even for the weighted base complex $G$, the ratio is $\le 2^{N_q}/3^m = 2^{-\Omega(m)}$.)

Notice that closing Gap #2 for `PC-009331` would require a fundamentally different embedding in which the encoded $\mathsf{DQC}_1$-hard spectral band occupies a $\ge 1/\mathrm{poly}(N)$ fraction of **all** cliques in $\mathrm{Cl}(\widehat G)$ (not even the constant-local Hamiltonian analogue `LLSD` is known to be $\mathsf{DQC}_1$-hard; `arXiv:2607.03278v3` cites only log-local `LLSD` hardness from Gyurik–Cade–Dunjko 2022).

---

## 7. Independent Numerical Verification

The standalone single-threaded script `submission/PC-009331/verify_rayudu_blowup.py` (stdlib + `numpy` only) directly constructs both $H_{G_{\mathrm{ind}}}(u)$ and coboundary-first $\Delta_{w,m-1}(\mathrm{Cl}(\overline{G_{\mathrm{ind}}}))$ and verifies Lemmas 1–2, the rounding bound of Lemma 3(1), and the explicit compact state-preparation encoding of Lemma 3(4) on finite Rayudu blow-up instances (including unequal mediator multiplicities and a 3-qubit chain with 2 interactions):

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-009331/verify_rayudu_blowup.py
```

Key verified checks (`ALL CHECKS PASSED`, 1m16s, 1 core):
- **Lemma 1(1) convention match:** `m=2, k_int=1` random weights: `max|Delta_{w,1} - H_G| = 3.55e-15`; `m=3, k_int=2` random weights: `max|Delta_{w,2} - H_G| = 7.11e-15`.
- **Lemma 3(1) rounding bound (`mus=[0.37, 1.42], Delta=25, k_int=2`):** `L=10` gives `||Delta_{u'} - Delta_u|| = 0.850554 <= 19.573666` (`L=100, 1000, 10000` give `0.000000` since `100*mu` are integers).
- **Lemmas 1(2) & 2 (all 4 blow-up cases, full sector partition & exhaustive `W_S` checks):**
  - `m=2, k_int=1, M_tri=4, M_med=[2]` (`N=30, |C_1|=291`): `decomp_err=0.0`, `lambda_max=28.00 <= 30`, `max_comm=0.0`, `sym_err=2.49e-14`, `T_tri^perp (243): min_eig=5.2554 >= 4`, all 6 nonempty `W_S` satisfy `H0>=8.00`, `max|V_S|=0.0`, `||V_main||<=4.00`, `Ve>=4.00`, `D>=8.88` (and `14.00` for `|S|=2`); `V^T V = I_4`, `im(V) <= T cap ker(H_hat_0)`.
  - `m=2, k_int=1, M_tri=10, M_med=[1]` (`N=63, |C_1|=1293`): `lambda_max=62.00 <= 63`, `sym_err=6.26e-14`, `T_tri^perp (1269): min_eig=10.5341 >= 10`.
  - `m=2, k_int=1, M_tri=6, M_med=[2]` (`N=42, |C_1|=573`): `lambda_max=40.00 <= 42`, `sym_err=3.55e-14`, `T_tri^perp (525): min_eig=7.1898 >= 6`, all 6 nonempty `W_S` satisfy `H0>=12.00`, `max|V_S|=0.0`, `||V_main||<=4.90`, `Ve>=4.00`, `D>=12.00` (and `18.00` for `|S|=2`).
  - `m=3, k_int=2, M_tri=2, M_med=[1, 2]` (`N=27, |C_2|=1431`, unequal mediator blocks): `decomp_err=0.0`, `lambda_max=24.2112 <= 27`, `max_comm=0.0`, `dim(T)=221`, `sym_err=5.33e-14`, `T_tri^perp (984): min_eig=3.6884 >= 2`, all nonempty `W_S` pass (`|S|=1`: `dim=64, H0>=4.00, max|V_S|<=1.5e-31, ||V_main||=5.39<=16.49, Ve>=4.00, D>=7.12`; `|S|=2`: `dim=11, H0>=4.00, max|V_S|=0.0, ||V_main||=3.08<=12.49, Ve>=6.00, D>=11.42`); `V^T V = I_8`, `im(V) <= T cap ker(H_hat_0)`.

## References (All Opened Directly)

1. D. Lowe, M. S. Kim, R. Bondesan, and R. Hayakawa, *"Complexity of Normalized Persistence Problems for Topological Data Analysis and Local Hamiltonians"*, `arXiv:2607.03278v3` (submitted 3 Jul 2026; revised 4 Dec 2026). Opened: `revised_norevtex.tex` (Problems 1, 2, 6; Theorems 1, 2, 6; Lemma 8; Theorem 7 (`thm: second order simulation`); Lemma 10; Appendices A.1–A.3, B, C.1–C.2, D.1) and `main.bib`.
2. R. Hayakawa, *"Unweighted Gapped Clique Homology is $\mathsf{QMA}_1$-complete"*, `arXiv:2608.02726` (3 Aug 2026). Opened: `main.tex`, `sections/preliminaries.tex` (Lemmas 2.1–2.2), `sections/blowup-reduction.tex` (Def. 4.1, Lemma 4.2, Theorem 4.3, Cor. 4.4), and `sections/discussion.tex` (Section 8).
3. C. Rayudu, *"Fermionic Independent Set and Laplacian of an independence complex are QMA-hard"*, `arXiv:2411.03230` (2024) — abstract opened; construction read in full as reproduced in `arXiv:2607.03278v3` Appendix B.
4. C. Gyurik, C. Cade, and V. Dunjko, *"Towards quantum advantage via topological data analysis"*, *Quantum* **6**, 855 (2022); `arXiv:2209.13581` (Berry et al., abstract opened).
5. T. Cubitt, A. Montanaro, and S. Piddock, *"Universal Quantum Hamiltonians"*, *PNAS* **115**(38), 9497–9502 (2018); `arXiv:1701.05182` (cited via `arXiv:2607.03278v3`).
6. S. Bravyi and M. Hastings, *"On complexity of the quantum Ising model"*, `arXiv:1410.0703` (2014) (cited via `arXiv:2607.03278v3`).
