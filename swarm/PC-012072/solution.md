# Slowly decaying oscillations in triangular and kagome Rydberg-blockade lattices (PC-012072)

## 1. Summary

We study the nearest-neighbor Rydberg-blockade (2D PXP) model on the regular two-dimensional **triangular** and **kagome** lattices, for which Michailidis *et al.* (`arXiv:2003.02825`, Discussion) and Desaules *et al.* (`arXiv:2605.05297`, Discussion and End Matter) ask whether robust scar oscillations exist:
$$H_{\mathrm{PXP}} = \sum_{r} \tilde{\sigma}_r^x, \qquad \tilde{\sigma}_r^x = \left(\prod_{r' \in N(r)} P_{r'}\right)\sigma_r^x\left(\prod_{r' \in N(r)} P_{r'}\right), \qquad P_{r'} = |\downarrow\rangle\langle\downarrow|_{r'}.$$

This is a **partial result**. It consists of exact statements about product states and clique covers, and of numerical dynamics on periodic clusters with up to $N=36$ sites and times $t\le 16$.

1. **No Type-I clique cover (Theorem 1).** Neither lattice admits a Type-I clique cover with a bipartite quotient graph (in the sense of `arXiv:2605.05297`). That paper already reports finding no such partition for either lattice; what is added here is a proof, by finite forbidden induced subgraphs (the 7-vertex wheel $W_6$ on the triangular lattice, a 17-vertex patch $H_{17}$ on the kagome lattice).

2. **A three-phase clock state on one triangular sublattice (Theorem 2).** Among product trajectories on a maximum independent set $I$ with all other sites in $|\downarrow\rangle$, the period-averaged squared leakage density obeys $\overline{\gamma^2}\ge\lambda^2/48$ on the triangular lattice, where $\lambda$ is the ratio of the Rabi rate on $C=V\setminus I$ to that on $I$. Equality holds for a state with phases $2\pi k/3$ on the $\sqrt3\times\sqrt3$ sub-sublattices of $I$. This is half the value of the two-phase state of `arXiv:2605.05297`. On the kagome lattice the bound is $\lambda^2/12$, reached by two-phase alternation.

3. **Pure PXP ($\lambda=1$, $g=0$).** On the triangular lattice the three-phase state has a first revival $F_1=0.1798$ at $N=36$ (compared with $0.0189$ for the two-phase state), but the oscillation is lost after one or two cycles. On the kagome lattice all tested states thermalize within about one cycle. All tested states thermalize in pure PXP; the question remains open there.

4. **Slowly decaying oscillations with a uniform, symmetry-preserving coupling on the triangular lattice.** With the two-body term
   $$H_{\mathrm{sg}}(g) = \sum_r \tilde{\sigma}_r^x \left(1 + g \sum_{r'' \in N_{\mathrm{same}}(r)} n_{r''}\right),$$
   where $N_{\mathrm{same}}(r)$ is the six-site next-nearest-neighbor shell, the three-phase state shows several revivals for $g=0.10$–$0.20$. At $g=0.15$ and $N=36$: $F_1=0.8406$, $F_5=0.6347$, and a late-time ($10\le t\le16$) sublattice-occupation amplitude of $0.661$. These are **slowly decaying oscillations over roughly 5–10 periods on finite clusters; persistence at large size is not established**.

5. **Size dependence.** Within the data of this folder the late-time amplitude at $g=0.15$ is $0.571$ ($N=27$) and $0.661$ ($N=36$). These two clusters do not show a trend. A separate later calculation on a 45-site torus (vectors $(6,3),(-3,6)$; its code and data are not part of this folder) gave the smaller value $0.491$ in the same time window, and $0.400$, $0.495$, $0.242$ for $N=27,36,45$ in the window $20\le t\le 26$. The oscillations are therefore weaker at $N=45$ than at $N=36$, and we make no claim that they persist or grow with system size.

6. **Sublattice Rabi imbalance and kagome.** For comparison we also give data for a sublattice-dependent Rabi rate ($\lambda<1$). On the triangular lattice at $\lambda=0.70$ the late-time amplitude is $0.628$ ($N=27$) and $0.614$ ($N=36$); the same 45-site calculation gave $0.433$. For small $\lambda$ the model approaches the trivial limit $\lambda\to0$, in which an independent sublattice of free spins precesses, so long-lived oscillations at $\lambda\lesssim0.5$ are expected and are not evidence for a non-trivial scar mechanism. On the kagome lattice the tested coupling $g=0.50$ is not weak (peak dressing $4g=2.0$), and its late-time amplitude falls from $0.140$ ($N=30$) to $0.096$ ($N=36$): **the kagome oscillations are not stabilized by $H_{\mathrm{sg}}$**.

---

## 2. Theorem 1: Exact Graph-Theoretic Obstruction to Type-I Scars and MIS Neighbor-Degree Law

### 2.1 Equivalence of Type-I Clique Covers to 2-Cluster Partitionability

Following `arXiv:2605.05297`, a graph $G=(V,E)$ admits a **Type-I scar partition** if there is a partition $S = \{s_j\}$ of $V$ such that:
- (i) every $s_j \in S$ induces a clique $G[s_j]$;
- (ii) the quotient graph $G_S = G/S$ is bipartite.

**Lemma 1.** *A graph $G=(V,E)$ admits a Type-I scar partition if and only if $V$ can be 2-colored as $V = A \sqcup B$ such that neither induced subgraph $G[A]$ nor $G[B]$ contains an induced path $P_3$ (three vertices $u,v,w$ with $uv, vw \in E$ and $uw \notin E$).*

*Proof.* ($\Rightarrow$) Let $S = \mathcal{A} \sqcup \mathcal{B}$ be the bipartition of $G_S$, and set $A = \bigcup_{s\in \mathcal{A}} s$, $B = \bigcup_{s\in \mathcal{B}} s$. Because $\mathcal{A}$ is an independent set in $G_S$, no edges connect distinct cliques $s, s' \in \mathcal{A}$. Hence the connected components of $G[A]$ are precisely the cliques $s \in \mathcal{A}$, so $G[A]$ is a disjoint union of cliques (a cluster graph), which is characterized by having no induced $P_3$. Identically $G[B]$ is induced-$P_3$-free.
($\Leftarrow$) Conversely, if both $G[A]$ and $G[B]$ are induced-$P_3$-free, then every connected component of $G[A]$ and every connected component of $G[B]$ is a clique. Taking $S$ to be the union of these connected components satisfies (i), and coloring components of $G[A]$ vs $G[B]$ yields a valid bipartition of $G_S$, satisfying (ii). $\square$

### 2.2 Theorem 1(a): Triangular Lattice Obstruction ($W_6$)

**Theorem 1(a).** *No graph containing the 7-vertex wheel $W_6$ as an induced subgraph—in particular, no finite or infinite patch of the 2D triangular lattice with at least one interior vertex—admits a Type-I scar partition. Moreover, $W_6$ is vertex-minimal.*

*Proof.* Let $v_0$ be the center vertex of $W_6$ and $C_6 = (v_1, v_2, v_3, v_4, v_5, v_6)$ its induced 6-cycle neighborhood. Suppose $V(W_6) = A \sqcup B$ is an induced-$P_3$-free 2-coloring, and without loss of generality take $v_0 \in A$. Let $N_A = V(C_6) \cap A$ and $N_B = V(C_6) \cap B$. Because every vertex in $N_A$ is adjacent to $v_0 \in A$, the set $\{v_0\} \cup N_A$ lies in a single connected component of $G[A]$, which must be a clique; hence $N_A$ is a clique in $C_6$. Since the clique number of $C_6$ is $\omega(C_6) = 2$, we have $|N_A| \le 2$, and if $|N_A|=2$ its vertices are adjacent on $C_6$. Consequently, $N_B = V(C_6)\setminus N_A$ forms a contiguous arc of $6 - |N_A| \ge 4$ vertices along the induced 6-cycle $C_6$. Any 4 consecutive vertices of $C_6$ induce $P_4$, which contains an induced $P_3$ in $G[B]$, a contradiction. Deleting any single vertex of $W_6$ leaves either $C_6$ (bipartite, hence Type-I with 1-cliques) or the 6-vertex fan $F_5$ on $\{v_0, v_1, v_2, v_3, v_4, v_5\}$, which admits the valid Type-I partition $A = \{v_0, v_2, v_3\}$ ($K_3$) and $B = \{v_1\} \sqcup \{v_4, v_5\}$ ($K_1 \sqcup K_2$, with no edges between $v_1$ and $\{v_4, v_5\}$). Thus $W_6$ is vertex-minimal. $\square$

Exhaustive verification in `solve_pc012072.py` confirms $0/64$ valid colorings for $W_6$ (15 induced $P_3$'s) and confirms all 7 six-vertex deletions have valid Type-I colorings.

### 2.3 Theorem 1(b): Kagome Lattice Obstruction ($H_{17}$)

**Theorem 1(b).** *No graph containing the 17-vertex, 26-edge kagome patch $H_{17}$ as an induced subgraph—in particular, neither the infinite 2D kagome lattice nor any periodic kagome torus containing $H_{17}$ (nor $2\times 2$ PBC, which already fails directly)—admits a Type-I scar partition. Moreover, $H_{17}$ is vertex-minimal.*

*Proof / Certificate.* Define the kagome lattice with unit-cell coordinates $(x,y) \in \mathbb{Z}^2$ and sublattice index $s \in \{0,1,2\}$, with up-triangle edges $(x,y,0)\text{--}(x,y,1)\text{--}(x,y,2)\text{--}(x,y,0)$ and down-triangle edges $(x,y,1)\text{--}(x+1,y,0)$, $(x,y,2)\text{--}(x,y+1,0)$, $(x,y,2)\text{--}(x-1,y+1,1)$. Let $H_{17}$ be the induced subgraph on the 17 vertices:
$$(0,2,0),(0,2,1),(0,2,2),(0,3,0),(0,3,1),(1,1,0),(1,1,1),(1,1,2),(1,2,0),(1,2,1),(1,2,2),(1,3,0),(2,0,2),(2,1,0),(2,1,1),(2,1,2),(2,2,0).$$
$H_{17}$ contains 26 edges, 8 triangles, and 37 induced $P_3$ triples. Fixing vertex $0 \in A$ by color-exchange symmetry leaves $2^{16} = 65{,}536$ candidate 2-colorings. Exhaustive enumeration (`exhaustive_type1_check` in `solve_pc012072.py`) checks every coloring against all 37 induced $P_3$ constraints and certifies **0 valid Type-I partitions**, while every one of the 17 single-vertex deletions of $H_{17}$ admits at least one valid Type-I partition (vertex-minimality). Note that smaller symmetric patches such as a single Star of David ($n=12$) or two adjacent Stars of David ($n=16$) do still admit boundary-assisted Type-I colorings, explaining why a 17-vertex obstruction is needed in open patches. $\square$

### 2.4 Proposition 1: Exact MIS Neighbor-Degree Law

**Proposition 1.** *Let $I \subset V$ be any maximum independent set (MIS) of a periodic triangular torus ($3\mid L_x, L_y$ or $3\mid N$ 3-colorable) or periodic kagome torus, and let $C = V \setminus I$.*
1. *On the triangular lattice, $|I| = N/3$ (uniquely one of the three sublattices $S_0, S_1, S_2$), and every $c \in C$ has exact degree $d_{c\to I} = |N(c)\cap I| = 3$.*
2. *On the kagome lattice, $|I| = N/3$ (equivalently, any perfect matching / dimer covering of the dual honeycomb lattice), and **for every MIS $I$**, every $c \in C$ has exact degree $d_{c\to I} = |N(c)\cap I| = 2$.*

*Proof.*
1. Every site lies in 6 of the $2N$ elementary triangles, and an independent set contains at most one vertex of each triangle; counting over all $2N$ triangles gives $3|I| \le N$, with equality iff every triangle contains exactly 1 vertex of $I$. Once one vertex $v \in I$ is chosen, all 6 neighbors are excluded, forcing the unique 3-sublattice extension. For $I = S_0$, every $c \in S_1 \cup S_2$ has 3 neighbors in $S_0$ and 3 neighbors in the remaining sublattice.
2. The kagome lattice is the line graph $L(\mathcal{H})$ of the hexagonal (honeycomb) lattice $\mathcal{H}$. Its $N$ vertices partition cleanly into $N/3$ vertex-disjoint up-triangles (corresponding to the $N/3$ $A$-vertices of $\mathcal{H}$), and also into $N/3$ vertex-disjoint down-triangles (the $N/3$ $B$-vertices of $\mathcal{H}$). Because an independent set contains at most 1 vertex per triangle, $|I| \le N/3$, with equality iff **every** up-triangle AND **every** down-triangle contains **exact** 1 vertex of $I$ (a perfect matching of $\mathcal{H}$). Since every buffer vertex $c \in C = V\setminus I$ lies in exactly 1 up-triangle and 1 down-triangle (and these two triangles share only $c$), $c$ has exactly 1 neighbor in $I$ from its up-triangle and 1 neighbor in $I$ from its down-triangle, giving $d_{c\to I} = 2$ identically for *every* MIS of the kagome lattice. $\square$

---

## 3. Theorems 2 & 3: Leakage Bounds for Clock States and TDVP Equations

### 3.1 Theorem 2: Exact Variational Optimality of $\mathbb{Z}_3$-Clock (Triangular) and $\mathbb{Z}_2$-Clock (Kagome) Type-II States

Consider the generalized Rydberg-blockade Hamiltonian with sublattice Rabi ratio $\lambda = \Omega_C / \Omega_I$:
$$H(\lambda) = \sum_{r \in I} \tilde{\sigma}_r^x + \lambda \sum_{c \in C} \tilde{\sigma}_c^x,$$
where $I$ is an MIS ($|I|=N/3$) and $C = V\setminus I$ ($|C|=2N/3$). Initialize the system on the MIS-buffered product manifold ($\theta_C \equiv 0$, $\phi_r \equiv 0$):
$$|\Psi(\vec{\theta}(t))\rangle = \bigotimes_{r \in I} \left(\cos\frac{\theta_r(t)}{2}|\downarrow\rangle_r - i\sin\frac{\theta_r(t)}{2}|\uparrow\rangle_r\right) \otimes \bigotimes_{c \in C} |\downarrow\rangle_c.$$
Because all sites in $C$ are in $|\downarrow\rangle$ and $I$ is an independent set, every site $r \in I$ is completely unblockaded; thus $H_I = \sum_{r\in I}\tilde{\sigma}_r^x$ generates exact free precession $\theta_r(t) = 2t + \theta_r(0)$ with zero entanglement and zero contribution to the orthogonal TDVP leakage vector $|\delta\rangle = (H(\lambda) - E)|\Psi\rangle - i\partial_t|\Psi\rangle$. Because $\langle \Psi|H(\lambda)|\Psi\rangle = 0$ identically for $\phi=0$, the exact orthogonal leakage is simply $|\delta\rangle = \lambda \sum_{c\in C}\tilde{\sigma}_c^x |\Psi\rangle$. Since different terms $\tilde{\sigma}_c^x |\Psi\rangle$ ($c \neq c'$) have single excitations on distinct $C$-sites and are therefore mutually orthogonal, the **exact** instantaneous squared quantum leakage density $\gamma^2(t) = \langle \delta|\delta\rangle / N$ is
$$\gamma^2(t) = \frac{\lambda^2}{N}\sum_{c \in C} \langle \Psi | \prod_{r \in N(c)\cap I} P_r | \Psi \rangle = \frac{\lambda^2}{N}\sum_{c \in C} \prod_{r \in N(c)\cap I} \cos^2\!\left(t + \frac{\theta_r(0)}{2}\right).$$

**Theorem 2 (Exact Variational Optimality of $\mathbb{Z}_q$-Clock States).** *Let $\overline{\gamma^2} = \frac{1}{\pi}\int_0^\pi \gamma^2(t)\,dt$ be the period-averaged squared quantum leakage density over one precession cycle $T=\pi$.*
1. *On the 2D **triangular** lattice ($d_{c\to I} = 3$ for all $c\in C$):*
   $$\overline{\gamma^2} = \frac{\lambda^2}{48}\left(1 + \frac{1}{|C|}\sum_{c \in C} \left|\sum_{r \in N(c)\cap I} e^{i\theta_r(0)}\right|^2\right) \ge \frac{\lambda^2}{48} \approx 0.020833\,\lambda^2.$$
   *Equality holds **if and only if** the three $I$-neighbors of every $c\in C$ have phases spaced by $2\pi/3$ modulo $2\pi$, which is uniquely realized (up to global shift $\alpha_0$ and permutation) by the $\sqrt{3}\times\sqrt{3}$ 3-coloring $I = A_0 \sqcup A_1 \sqcup A_2$ ($\theta_k(0) = \alpha_0 + 2\pi k/3$, $k=0,1,2$): the **$\mathbb{Z}_3$-clock Type-II state**. On this state:*
   $$\gamma^2_{\mathrm{tri},\mathbb{Z}_3}(t) = \frac{\lambda^2}{24}\cos^2(3t + \tfrac{3}{2}\alpha_0), \qquad \oint_0^\pi \gamma_{\mathrm{tri},\mathbb{Z}_3}(t)\,dt = \frac{\lambda}{\sqrt{6}} \approx 0.408248\,\lambda.$$
   *By comparison, any 2-phase Type-II bipartition $I = A \sqcup B$ ($\theta_r(0) \in \{\pm \pi/2\}$, as in `arXiv:2605.05297` Fig. 7c) has $|\sum_{r\in N(c)\cap I} e^{i\theta_r(0)}|^2 = 1$ at every $c\in C$, yielding $\overline{\gamma^2} = \frac{\lambda^2}{24}$ ($2\times$ higher), peak unblockade probability $4/27 \approx 0.1481$ vs $1/16 = 0.0625$ ($2.37\times$ higher), and lower harmonic frequency.*
2. *On the 2D **kagome** lattice ($d_{c\to I} = 2$ for all $c\in C$, for any MIS $I$):*
   $$\overline{\gamma^2} = \frac{\lambda^2}{12}\left(1 + \frac{1}{2|C|}\sum_{c \in C} \left|\sum_{r \in N(c)\cap I} e^{i\theta_r(0)}\right|^2\right) \ge \frac{\lambda^2}{12} \approx 0.083333\,\lambda^2.$$
   *Equality holds **if and only if** the two $I$-neighbors of every $c\in C$ have opposite phases $\theta_{r_1}(0) - \theta_{r_2}(0) \equiv \pi \pmod{2\pi}$ (realized e.g. by the checkerboard bipartition $(x+y)\bmod 2$ on one kagome sublattice $I=S_0$). On this **$\mathbb{Z}_2$-clock** state:*
   $$\gamma^2_{\mathrm{kag},\mathbb{Z}_2}(t) = \frac{\lambda^2}{6}\sin^2(2t + \alpha_0), \qquad \oint_0^\pi \gamma_{\mathrm{kag},\mathbb{Z}_2}(t)\,dt = \sqrt{\frac{2}{3}}\,\lambda \approx 0.816497\,\lambda,$$
   *which has exactly $4\times$ larger $\overline{\gamma^2}$ and $2\times$ larger integrated leakage per cycle than the triangular $\mathbb{Z}_3$-clock state.*

*Proof.* Write $\cos^2(t + \beta_j/2) = \frac{1}{2}(1 + \cos(2t + \beta_j))$ where $\beta_j = \theta_{r_j}(0)$.
- For $d=3$: expanding $\prod_{j=1}^3 \frac{1+\cos(2t+\beta_j)}{2}$ and averaging over $t\in[0,\pi)$ kills all odd-harmonic terms ($\cos(2t+\beta_j)$ and $\prod_{j=1}^3\cos(2t+\beta_j)$), leaving $\frac{1}{8}[1 + \frac{1}{2}\sum_{j<k}\cos(\beta_j-\beta_k)]$. Using $|\sum_{j=1}^3 e^{i\beta_j}|^2 = 3 + 2\sum_{j<k}\cos(\beta_j-\beta_k)$ gives
  $$\overline{p_{\mathrm{free}}} = \frac{1}{8}\left(1 + \frac{1}{4}\left|\sum_{j=1}^3 e^{i\beta_j}\right|^2 - \frac{3}{4}\right) = \frac{1}{32}\left(1 + \left|\sum_{j=1}^3 e^{i\beta_j}\right|^2\right).$$
  Multiplying by $|C|\lambda^2/N = \frac{2}{3}\lambda^2$ gives the stated bound. When $\beta_k = \alpha_0 + 2\pi k/3$, the trigonometric identity $\cos(x)\cos(x+\frac{\pi}{3})\cos(x+\frac{2\pi}{3}) = -\frac{1}{4}\cos(3x)$ yields $p_{\mathrm{free}}(t) = \frac{1}{16}\cos^2(3t+\frac{3}{2}\alpha_0)$, hence $\gamma^2(t) = \frac{\lambda^2}{24}\cos^2(3t+\frac{3}{2}\alpha_0)$ and $\int_0^\pi |\cos(3t)|\,dt = 2 \implies \oint_0^\pi \gamma\,dt = \frac{2\lambda}{2\sqrt{6}} = \frac{\lambda}{\sqrt{6}}$. On the $\sqrt{3}\times\sqrt{3}$ triangular sublattice $I=S_0$ (coordinates $x-y \equiv 0\pmod 3$), every buffer site $c \in C$ sits at the centroid of a minimal triangle of $S_0$, whose three vertices have distinct $y \bmod 3 \in \{0,1,2\}$, uniquely realizing $A_0, A_1, A_2$.
- For $d=2$: $\overline{\prod_{j=1}^2 \frac{1+\cos(2t+\beta_j)}{2}} = \frac{1}{4}(1 + \frac{1}{2}\cos(\beta_1-\beta_2)) = \frac{1}{8}(1 + \frac{1}{2}|e^{i\beta_1}+e^{i\beta_2}|^2)$. Multiplying by $\frac{2}{3}\lambda^2$ gives $\overline{\gamma^2} = \frac{\lambda^2}{12}(1 + \frac{1}{2}|e^{i\beta_1}+e^{i\beta_2}|^2) \ge \frac{\lambda^2}{12}$. At $\beta_2 = \beta_1 + \pi$, $\cos^2(t+\frac{\beta_1}{2})\sin^2(t+\frac{\beta_1}{2}) = \frac{1}{4}\sin^2(2t+\beta_1)$, giving $\gamma^2 = \frac{\lambda^2}{6}\sin^2(2t+\beta_1)$ and $\oint_0^\pi \gamma\,dt = \frac{2\lambda}{\sqrt{6}} = \sqrt{\frac{2}{3}}\,\lambda$. $\square$

### 3.2 Pure-PXP 3-Sublattice Projected-Product-State (PPS) TDVP: Why $|M_A\rangle$ Fails to Form a $\mathbb{Z}_3$ Scar

To directly test the suggestion of Michailidis *et al.* (`arXiv:2003.02825`, p. 5) that 3-sublattice symmetry might support a $\mathbb{Z}_3$-type scar analogous to 1D $|Z_3\rangle$, we evaluate the exact 3-sublattice projected-product-state TDVP equations $\dot{\vec{\theta}} = G^{-1}\vec{F}$ and exact leakage $\gamma^2(\vec{\theta}) = \frac{1}{N}(\langle H^2\rangle - \dot{\vec{\theta}}^T G \dot{\vec{\theta}})$ on the constrained Hilbert space of periodic triangular ($3\times 6$, $N=18$, $D=418$) and kagome ($2\times 2$, $N=12$, $D=108$) clusters for pure PXP ($\lambda=1, g=0$).

Initializing near $|M_A\rangle = (\pi - 10^{-2}, 10^{-2}, 10^{-2})$:
- **Triangular $3\times 6$**: $\max_{t\in[0,6]} |\theta_B(t) - \theta_C(t)| = 2.81\times 10^{-11}$, $\max\gamma = 0.3541$, $\int_0^5 \gamma\,dt = 0.8340$.
- **Kagome $2\times 2$**: $\max_{t\in[0,6]} |\theta_B(t) - \theta_C(t)| = 3.27\times 10^{-9}$, $\max\gamma = 0.3219$, $\int_0^5 \gamma\,dt = 0.7475$.

Because $|M_A\rangle$ is invariant under the exact sublattice swap $B \leftrightarrow C$, the TDVP flow strictly preserves $\theta_B(t) \equiv \theta_C(t)$, preventing sequential $|M_A\rangle \to |M_B\rangle \to |M_C\rangle$ transfer and driving both sublattices $B$ and $C$ simultaneously into mutual blockade competition, yielding integrated leakage $\sim 5\times$ larger than 2D square $|Z_2\rangle$ ($\oint \gamma\,dt \simeq 0.16$ in `arXiv:2311.08965`).

### 3.3 Theorem 3: Clock TDVP Equations Under a $p6m$-Preserving Perturbation

Define the local, Hermitian, **$p6m$-space-group-invariant** 2-body PXP perturbation (weak $g=0.10\text{–}0.20$ on triangular; moderate $O(1)$ $g=0.50$ on kagome, where mean active-site dressing is $2g=1.0$ and peak $4g=2.0$):
$$H_{\mathrm{sg}}(g) = \sum_r \tilde{\sigma}_r^x \left(1 + g \sum_{r'' \in N_{\mathrm{same}}(r)} n_{r''}\right), \qquad n_{r''} = |\uparrow\rangle\langle\uparrow|_{r''},$$
where:
- on the **triangular** lattice, $N_{\mathrm{same}}(r)$ is the 6-site next-nearest-neighbor shell (Euclidean distance $\sqrt{3}a$, graph distance 2 with 2 common nearest neighbors);
- on the **kagome** lattice, $N_{\mathrm{same}}(r)$ is the 4-site straight-line distance-$2a$ shell (two sites along each of the two kagome lines passing through $r$).

Because $r'' \notin N(r)\cup\{r\}$, $[n_{r''}, \tilde{\sigma}_r^x] = 0$, so every term is strictly Hermitian and preserves the full $p6m$ space group and chiral symmetry $\mathcal{C} = \prod_r \sigma_r^z$ ($\mathcal{C} H_{\mathrm{sg}}(g) \mathcal{C} = -H_{\mathrm{sg}}(g)$). Crucially, on both lattices $N_{\mathrm{same}}(r)$ lies *entirely inside the same sublattice* as $r$ ($r\in S_\alpha \implies N_{\mathrm{same}}(r) \subset S_\alpha$).

**Theorem 3 (Nonlinear Clock TDVP Equations & Exact Total Leakage Decomposition).** *Projecting $H_{\mathrm{sg}}(g)$ onto the Type-II clock manifold $|\Psi(\{\theta_k\})\rangle$ ($\theta_C \equiv 0$) yields the exact closed TDVP ODEs:*
1. *Triangular $\mathbb{Z}_3$-clock ($S_0 = A_0\sqcup A_1\sqcup A_2$; every $r\in A_k$ has 3 NNNs in $A_{k+1}$ and 3 NNNs in $A_{k+2}$):*
   $$\dot{\theta}_k = 2\left[1 + 3g\left(\sin^2\frac{\theta_{k+1}}{2} + \sin^2\frac{\theta_{k+2}}{2}\right)\right], \qquad k \in \{0,1,2\}\pmod 3.$$
   *We integrate numerically the $\mathbb{Z}_3$-symmetric periodic orbit $\theta_k(t) = f(t + kT/3)$ with $\theta(0) = (0, a_*(g), 2\pi - a_*(g))$ and $f(t+T)=f(t)+2\pi$.*
2. *Kagome $\mathbb{Z}_2$-clock ($S_0 = A\sqcup B$ checkerboard; every $r\in A$ has all 4 straight-line distance-$2a$ neighbors in $B$, and vice versa):*
   $$\dot{\theta}_A = 2\left(1 + 4g\sin^2\frac{\theta_B}{2}\right), \qquad \dot{\theta}_B = 2\left(1 + 4g\sin^2\frac{\theta_A}{2}\right).$$
   *The symmetric periodic orbit passes through the computational-basis Fock product state $(\theta_A, \theta_B) = (0, \pi)$ (i.e., $|B=\uparrow, A=C=\downarrow\rangle$).*
3. *Exact Two-Channel TDVP Leakage Decomposition:* For $g \neq 0$, the exact orthogonal TDVP leakage vector $|\delta\rangle = H_{\mathrm{sg}}(g)|\Psi\rangle - i\partial_t|\Psi\rangle = |\delta_C\rangle + |\delta_I\rangle$ splits into two mutually orthogonal channels: the buffer-excitation channel $|\delta_C\rangle = \sum_{c\in C}\tilde{\sigma}_c^x|\Psi\rangle$ ($n_C = 1$) with squared density $\gamma_C^2(t) = \frac{2}{3}p_{\mathrm{free}}(t)$, and the intra-sublattice two-body entangling channel
   $$|\delta_I\rangle = g\sum_{r\in I}\sum_{r''\in N_{\mathrm{same}}(r)} \sigma_r^x\bigl(n_{r''} - \langle n_{r''}\rangle\bigr)|\Psi\rangle = -\frac{i}{2}g\sum_{\{r,r''\}\in E_{\mathrm{same}}(I)} (\sin\theta_r + \sin\theta_{r''})\,|e_\perp(\theta_r)\rangle_r |e_\perp(\theta_{r''})\rangle_{r''}\!\prod_{j\neq r,r''}|\psi_j\rangle$$
   ($n_C = 0$, where $|e_\perp(\theta)\rangle = \sigma^x|\psi(\theta)\rangle$ is the single-site orthogonal state and $(n-\langle n\rangle)|\psi(\theta)\rangle = -\frac{i}{2}\sin\theta\,|e_\perp(\theta)\rangle$). Summing coherently over the $N$ unordered $E_{\mathrm{same}}(I)$ bonds on triangular ($N/3$ per sub-sublattice pair) and the $2N/3$ unordered $E_{\mathrm{same}}(I)$ bonds on kagome gives the exact total squared leakage density $\gamma_{\mathrm{tot}}^2(t) = \gamma_C^2(t) + \gamma_I^2(t)$, with
   $$\gamma_{I,\mathrm{tri}}^2(t) = \frac{g^2}{12}\Bigl[(\sin\theta_0+\sin\theta_1)^2 + (\sin\theta_1+\sin\theta_2)^2 + (\sin\theta_2+\sin\theta_0)^2\Bigr], \qquad \gamma_{I,\mathrm{kag}}^2(t) = \frac{g^2}{6}(\sin\theta_A + \sin\theta_B)^2.$$

*Physical mechanism and two-channel tradeoff.* For any $g > 0$, $H_{\mathrm{sg}}(g)$ simultaneously produces: (i) **dynamical Rabi separation** without breaking lattice symmetry, because buffer sites $c\in C$ have $\langle n_{r''}\rangle \approx 0$ ($\Omega_C^{\mathrm{eff}} = 1$) whereas active clock sites $r \in I$ have $\langle \sum_{r''\in N_{\mathrm{same}}(r)} n_{r''}\rangle \approx z_{\mathrm{same}}/2$ ($\Omega_I^{\mathrm{eff}} \approx 1 + 3g$ on triangular, $1 + 2g$ on kagome); and (ii) **nonlinear phase-velocity squeezing**, because when an active spin passes through the unblockading state $|\downarrow\rangle$ ($\theta_k \approx 0$), its opposite-phase neighbors in $N_{\mathrm{same}}$ have maximal excitation, accelerating it across $|\downarrow\rangle$ (up to $\dot{\theta} = 2(1 + \frac{9}{2}g)$ on triangular and $2(1+4g)$ on kagome) while slowing it near the blockading state $|\uparrow\rangle$.

Exact numerical integration (`solve_pc012072.py`, Table 1) shows a **two-channel tradeoff**: the buffer-excitation leakage $\overline{\gamma_C^2}$ and $\oint_0^T \gamma_C\,dt$ decrease monotonically with $g$ on both lattices, whereas the intra-$I$ two-body leakage $\overline{\gamma_I^2}$ grows as $O(g^2)$ on triangular (and only $O(g^4)$ on kagome, since $\sin\theta_A + \sin\theta_B \equiv 0$ on the $g=0$ $\mathbb{Z}_2$ orbit). Consequently, on triangular the total squared leakage density $\overline{\gamma_{\mathrm{tot}}^2} = \overline{\gamma_C^2} + \overline{\gamma_I^2}$ is **non-monotonic** in $g$ with an optimal minimum near $g \approx 0.15$ ($\overline{\gamma_{\mathrm{tot}}^2} = 0.01584$, rising above $g=0$ by $g=0.30$), whereas the total per-cycle integrated leakage $\oint_0^T \gamma_{\mathrm{tot}}\,dt$ (controlling revival fidelity per period because $T(g)$ shortens simultaneously) **still decreases monotonically** across all tested $g$ on both lattices:

**Table 1: Exact nonlinear clock TDVP orbits and two-channel leakage decomposition ($\gamma_{\mathrm{tot}}^2 = \gamma_C^2 + \gamma_I^2$).**

| Lattice & Clock | Perturbation | $T_{\mathrm{TDVP}}$ | $a_*(g)/\pi$ | $\overline{\gamma_C^2}$ | $\overline{\gamma_I^2}$ | $\overline{\gamma_{\mathrm{tot}}^2}$ | $\oint_0^T \gamma_C\,dt$ | $\oint_0^T \gamma_{\mathrm{tot}}\,dt$ | $\max p_{\mathrm{free}}$ |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Triangular $\mathbb{Z}_3$ | Pure PXP ($g=0, \lambda=1$) | $3.1416$ | $0.6667$ | $0.02083$ | $0.00000$ | $0.02083$ | $0.4082$ | $0.4082$ | $0.06250$ |
| Triangular $\mathbb{Z}_3$ | $H_{\mathrm{sg}}(g=0.05)$ | $2.7203$ | $0.6843$ | $0.01710$ | $0.00031$ | $0.01741$ | $0.3202$ | $0.3266$ | $0.05128$ |
| Triangular $\mathbb{Z}_3$ | $H_{\mathrm{sg}}(g=0.10)$ | $2.3854$ | $0.6971$ | $0.01468$ | $0.00125$ | $0.01593$ | $0.2603$ | $0.2800$ | $0.04403$ |
| Triangular $\mathbb{Z}_3$ | $H_{\mathrm{sg}}(g=0.15)$ | $2.1171$ | $0.7067$ | $0.01304$ | $0.00280$ | **$0.01584$** | $0.2177$ | $0.2536$ | $0.03909$ |
| Triangular $\mathbb{Z}_3$ | $H_{\mathrm{sg}}(g=0.20)$ | $1.8994$ | $0.7140$ | $0.01188$ | $0.00496$ | $0.01684$ | $0.1864$ | $0.2391$ | $0.03557$ |
| Triangular $\mathbb{Z}_3$ | $H_{\mathrm{sg}}(g=0.30)$ | $1.5708$ | $0.7245$ | $0.01035$ | $0.01111$ | $0.02146$ | $0.1440$ | $0.2281$ | $0.03094$ |
| Triangular $\mathbb{Z}_3$ | Imbalance $\lambda=0.70$ | $3.1416$ | $0.6667$ | $0.01021$ | $0.00000$ | $0.01021$ | $0.2858$ | $0.2858$ | $0.06250$ |
| Triangular $\mathbb{Z}_3$ | Imbalance $\lambda=0.50$ | $3.1416$ | $0.6667$ | $0.00521$ | $0.00000$ | $0.00521$ | $0.2041$ | $0.2041$ | $0.06250$ |
| Kagome $\mathbb{Z}_2$ | Pure PXP ($g=0, \lambda=1$) | $3.1416$ | — | $0.08333$ | $0.00000$ | $0.08333$ | $0.8165$ | $0.8165$ | $0.25000$ |
| Kagome $\mathbb{Z}_2$ | $H_{\mathrm{sg}}(g=0.15)$ | $2.3562$ | — | $0.04943$ | $0.00010$ | $0.04953$ | $0.4702$ | $0.4709$ | $0.15091$ |
| Kagome $\mathbb{Z}_2$ | $H_{\mathrm{sg}}(g=0.25)$ | $1.9918$ | — | $0.03794$ | $0.00054$ | $0.03848$ | $0.3469$ | $0.3502$ | $0.11851$ |
| Kagome $\mathbb{Z}_2$ | $H_{\mathrm{sg}}(g=0.35)$ | $1.7177$ | — | $0.03069$ | $0.00156$ | $0.03225$ | $0.2678$ | $0.2770$ | $0.09833$ |
| Kagome $\mathbb{Z}_2$ | $H_{\mathrm{sg}}(g=0.50)$ | $1.4189$ | — | $0.02398$ | $0.00450$ | $0.02848$ | $0.1940$ | $0.2178$ | $0.07977$ |
| Kagome $\mathbb{Z}_2$ | Imbalance $\lambda=0.50$ | $3.1416$ | — | $0.02083$ | $0.00000$ | $0.02083$ | $0.4082$ | $0.4082$ | $0.25000$ |
| Kagome $\mathbb{Z}_2$ | Imbalance $\lambda=0.40$ | $3.1416$ | — | $0.01333$ | $0.00000$ | $0.01333$ | $0.3266$ | $0.3266$ | $0.25000$ |

At $g=0.15$ on the triangular lattice $\overline{\gamma_{\mathrm{tot}}^2}$ is close to its minimum, with $\oint\gamma_{\mathrm{tot}}\,dt = 0.2536$ (compared with $0.2858$ at $\lambda=0.70$). The leakage is a short-time variational quantity and does not by itself determine the lifetime of the oscillations.

---

## 4. Krylov Dynamics on Periodic 2D Clusters up to $N = 36$

We perform exact sparse Krylov time evolution (`scipy.sparse.linalg.expm_multiply`) on periodic 2D clusters measuring return fidelity $F(t) = |\langle \psi(0)|e^{-iHt}|\psi(0)\rangle|^2$, intensive revival fidelity density $d_k = -\frac{1}{N}\ln F(t_k)$ at the $k$-th revival peak, early ($t\in[0.5,5]$) and late-time ($t\ge 10$) peak-to-peak sublattice occupation oscillation amplitudes $\Delta n_A^{\mathrm{early}}$, $\Delta n_A^{\mathrm{late}}$, and mean buffer excitation $\overline{n}_C$ ($t \ge 2$).

### 4.1 Regular 2D Triangular Lattice ($N = 9, 18, 27, 36$)

We study four 3-phase-compatible periodic tori: $3\times 3$ ($N=9, D=22$), $3\times 6$ ($N=18, D=418$), $D_6$-symmetric tilted $(3,3)$ ($N=27, D=8{,}311$), and $6\times 6$ ($N=36, D=162{,}314$). Note that $N=27$ and $N=36$ have all 6 NNNs in $N_{\mathrm{same}}(r)$ strictly distinct (no wrap-around self-collision; $N=9$ and $N=18$ have wrap-around along length-3 cycles, reducing their effective $g$).

**Table 2: Triangular lattice, $N=18, 27, 36$, $t \le 16$.**

| Model & Initial State | $N$ ($D$) | $t_1$ ($T_{\mathrm{TDVP}}$) | $F_1$ ($d_1$) | $F_2$ ($d_2$) | $F_3$ ($d_3$) | $F_4$ ($d_4$) | $F_5$ ($d_5$) | $\Delta n_A^{\mathrm{late}}$ | $\overline{n}_C$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Pure PXP, $|0\rangle$ | 36 ($162{,}314$) | 2.90 | 0.0302 (0.0972) | 0.0311 (0.0964) | 0.0574 (0.0794) | 0.0585 (0.0788) | 0.0434 (0.0872) | 0.016 | 0.1551 |
| Pure PXP, $|M_A\rangle$ | 36 ($162{,}314$) | 4.10 | 0.0308 (0.0967) | 0.0123 (0.1221) | 0.0065 (0.1397) | — | — | 0.021 | 0.1696 |
| Pure PXP, Type-II 2-ph (`2605.05297`)$^*$ | 18 ($418$) | 2.85 | 0.1485 (0.1060) | 0.1151 (0.1201) | 0.0869 (0.1357) | 0.3494 (0.0584) | 0.1735 (0.0973) | 0.284 | 0.1093 |
| Pure PXP, Type-II 2-ph (`2605.05297`)$^*$ | 36 ($162{,}314$) | 2.70 | 0.0189 (0.1103) | 0.0011 (0.1896) | 0.0012 (0.1867) | 0.0025 (0.1663) | 0.0010 (0.1911) | 0.009 | 0.1587 |
| **Pure PXP, $\mathbb{Z}_3$-clock (new)** | **18 ($418$)** | 2.90 (3.14) | **0.4474 (0.0447)** | 0.3668 (0.0557) | 0.2934 (0.0681) | 0.5121 (0.0372) | 0.4481 (0.0446) | 0.501 | 0.0760 |
| **Pure PXP, $\mathbb{Z}_3$-clock (new)** | **27 ($8{,}311$)** | 2.85 (3.14) | **0.3020 (0.0443)** | 0.1439 (0.0718) | 0.0582 (0.1053) | 0.0451 (0.1147) | 0.1032 (0.0841) | 0.057 | 0.1191 |
| **Pure PXP, $\mathbb{Z}_3$-clock (new)** | **36 ($162{,}314$)** | 2.90 (3.14) | **0.1798 (0.0477)** | 0.0337 (0.0942) | 0.0275 (0.0999) | 0.0097 (0.1288) | 0.0058 (0.1429) | 0.033 | 0.1387 |
| **$H_{\mathrm{sg}}(g=0.10)$, $\mathbb{Z}_3$-nl** | **27 ($8{,}311$)** | 2.30 (2.39) | **0.7840 (0.0090)** | 0.6778 (0.0144) | 0.5500 (0.0221) | 0.4533 (0.0293) | 0.3967 (0.0342) | 0.412 | 0.0615 |
| **$H_{\mathrm{sg}}(g=0.10)$, $\mathbb{Z}_3$-nl** | **36 ($162{,}314$)** | 2.30 (2.39) | **0.7242 (0.0090)** | 0.5927 (0.0145) | 0.5378 (0.0172) | 0.4724 (0.0208) | 0.4093 (0.0248) | **0.485** | 0.0703 |
| **$H_{\mathrm{sg}}(g=0.15)$, $\mathbb{Z}_3$-nl** | **27 ($8{,}311$)** | 2.05 (2.12) | **0.8733 (0.0050)** | 0.8122 (0.0077) | 0.7104 (0.0127) | 0.6445 (0.0163) | 0.5792 (0.0202) | 0.571 | 0.0441 |
| **$H_{\mathrm{sg}}(g=0.15)$, $\mathbb{Z}_3$-nl** | **36 ($162{,}314$)** | 2.10 (2.12) | **0.8406 (0.0048)** | 0.7355 (0.0085) | 0.7255 (0.0089) | 0.6881 (0.0104) | 0.6347 (0.0126) | **0.661** | 0.0423 |
| **$H_{\mathrm{sg}}(g=0.15)$, $\mathbb{Z}_3$-eq** | **36 ($162{,}314$)** | 2.10 (2.12) | **0.8730 (0.0038)** | 0.7479 (0.0081) | 0.7335 (0.0086) | 0.6969 (0.0100) | 0.6447 (0.0122) | **0.664** | 0.0418 |
| **$H_{\mathrm{sg}}(g=0.20)$, $\mathbb{Z}_3$-nl** | **27 ($8{,}311$)** | 1.85 (1.90) | **0.9138 (0.0033)** | 0.8630 (0.0055) | 0.7931 (0.0086) | 0.7305 (0.0116) | 0.6589 (0.0154) | 0.629 | 0.0338 |
| **$H_{\mathrm{sg}}(g=0.20)$, $\mathbb{Z}_3$-nl** | **36 ($162{,}314$)** | 1.90 (1.90) | **0.8830 (0.0035)** | 0.8033 (0.0061) | 0.8060 (0.0060) | 0.7677 (0.0073) | 0.7020 (0.0098) | **0.744** | 0.0288 |
| **Imbalance $\lambda=0.80$, $\mathbb{Z}_3$-eq** | **27 ($8{,}311$)** | 2.95 (3.14) | 0.6338 (0.0169) | 0.5339 (0.0232) | 0.4118 (0.0329) | 0.2972 (0.0449) | 0.2409 (0.0527) | 0.366 | 0.0799 |
| **Imbalance $\lambda=0.80$, $\mathbb{Z}_3$-eq** | **36 ($162{,}314$)** | 3.00 (3.14) | 0.5131 (0.0185) | 0.4133 (0.0245) | 0.3733 (0.0274) | 0.2658 (0.0368) | — | **0.388** | 0.0831 |
| **Imbalance $\lambda=0.70$, $\mathbb{Z}_3$-eq** | **18 ($418$)** | 3.00 (3.14) | 0.8438 (0.0094) | 0.8913 (0.0064) | 0.8111 (0.0116) | 0.8289 (0.0104) | — | 0.819 | 0.0198 |
| **Imbalance $\lambda=0.70$, $\mathbb{Z}_3$-eq** | **27 ($8{,}311$)** | 3.00 (3.14) | **0.7835 (0.0090)** | 0.6935 (0.0136) | 0.6252 (0.0174) | 0.5318 (0.0234) | — | 0.628 | 0.0514 |
| **Imbalance $\lambda=0.70$, $\mathbb{Z}_3$-eq** | **36 ($162{,}314$)** | 3.00 (3.14) | **0.7114 (0.0095)** | 0.6651 (0.0113) | 0.5829 (0.0150) | 0.5419 (0.0170) | — | **0.614** | 0.0514 |
| **Imbalance $\lambda=0.50$, $\mathbb{Z}_3$-eq** | **27 ($8{,}311$)** | 3.10 (3.14) | **0.9491 (0.0019)** | 0.8990 (0.0039) | 0.8903 (0.0043) | 0.8892 (0.0043) | — | 0.903 | 0.0117 |
| **Imbalance $\lambda=0.50$, $\mathbb{Z}_3$-eq** | **36 ($162{,}314$)** | 3.10 (3.14) | **0.9346 (0.0019)** | 0.8923 (0.0032) | 0.8634 (0.0041) | 0.8604 (0.0042) | — | **0.895** | 0.0124 |

$^*$Note: a defect-free periodic 2-phase Type-II bipartition of $S_0$ requires even $|S_0|$ (satisfied on `Tri18` with $|S_0|=6$ and `Tri36` with $|S_0|=12$, where every buffer site has mixed `(2,1)` or `(1,2)` $S_0$-neighbors, giving $d_1 = 0.1060$ and $0.1103$; `Tri27` has odd $|S_0|=9$ and cannot host a defect-free periodic 2-phase bipartition).

Reading of Table 2:
- **Pure triangular PXP**: the $\mathbb{Z}_3$-clock state has a first-revival density $d_1 \approx 0.044$–$0.048$, lower than the $0.1103$ of the two-phase state of `arXiv:2605.05297` at $N=36$ (for comparison, `arXiv:2605.05296` reports $d_1=0.052$ for a quasi-1D triangle-decorated ring). The oscillation is lost by $t \gtrsim 8$ (late amplitude $0.033$).
- **$H_{\mathrm{sg}}(g)$ with $g = 0.10, 0.15, 0.20$ and Rabi imbalance $\lambda \le 0.80$**: revivals are visible over roughly 5–10 periods. The first-revival density $d_1$ depends little on $N$, but this is expected for any short-time quench under a local Hamiltonian and is not evidence of long-lived scars. The higher revivals and the late amplitude differ between $N=27$ and $N=36$ in a way that depends on the cluster geometry, and two sizes do not define a trend. As stated in Section 1, the late amplitude at $N=45$ is smaller than at $N=36$ for both $g=0.15$ and $\lambda=0.70$.
- For $\lambda=0.50$ the model is already close to the trivial limit $\lambda\to0$ of free spins on one sublattice.

### 4.2 Regular 2D Kagome Lattice ($N = 12, 24, 30, 36$, Full Dim $1{,}157{,}484$)

We study four 2-phase-compatible periodic kagome tori: $2\times 2$ ($N=12, D=108$), $2\times 4$ ($N=24, D=11{,}208$), genuinely 2D tilted $(3,1)/(-1,3)$ ($N=30, D=113{,}232$), and genuinely 2D $D_6$-symmetric tilted $(2,2)/(-4,2)$ ($N=36$, full $D=1{,}157{,}484$, evolved exactly in the order-6 even-translation $T_6$-invariant sector of dimension $D_{\mathrm{sym}} = 193{,}138$, verified Hermitian to $<10^{-12}$). Both $N=30$ and $N=36$ have all 4 straight-line distance-$2a$ neighbors strictly distinct ($N=12, 24$ have length-2 wrap-around along $x$, so $N=30$ and $36$ are the relevant sizes for $H_{\mathrm{sg}}(g)$).

**Table 3: Kagome lattice, $N=24, 30, 36$, $t \le 15$.**

| Model & Initial State | $N$ ($D$) | $t_1$ ($T_{\mathrm{TDVP}}$) | $F_1$ ($d_1$) | $F_2$ ($d_2$) | $F_3$ ($d_3$) | $F_4$ ($d_4$) | $\Delta n_A^{\mathrm{late}}$ | $\overline{n}_C$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Pure PXP, $|Y_{\gamma=0.7}\rangle$ | 30 ($113{,}232$) | 2.40 | 0.0043 (0.1818) | 0.0061 (0.1699) | 0.0029 (0.1951) | 0.0018 (0.2103) | 0.023 | 0.1942 |
| Pure PXP, $|Y_{\gamma=0.7}\rangle$ | 36 ($1{,}157{,}484$) | 2.30 | 0.0006 (0.2056) | 0.0030 (0.1615) | 0.0004 (0.2172) | 0.0006 (0.2063) | 0.020 | 0.1940 |
| Imbalance $\lambda=0.70$, $|Y_{\gamma=0.7}\rangle$ | 30 ($113{,}232$) | 2.60 | 0.1043 (0.0753) | 0.0419 (0.1057) | 0.0047 (0.1786) | 0.0125 (0.1460) | 0.095 | 0.1755 |
| Imbalance $\lambda=0.70$, $|Y_{\gamma=0.7}\rangle$ | 36 ($1{,}157{,}484$) | 2.60 | 0.0657 (0.0756) | 0.0098 (0.1286) | 0.0023 (0.1689) | 0.0017 (0.1770) | 0.085 | 0.1792 |
| **Imbalance $\lambda=0.50$, $|Y_{\gamma=0.7}\rangle$** | **24 ($11{,}208$)** | 2.90 (3.14) | 0.6568 (0.0175) | 0.3914 (0.0391) | 0.3060 (0.0493) | 0.2481 (0.0581) | 0.408 | 0.1015 |
| **Imbalance $\lambda=0.50$, $|Y_{\gamma=0.7}\rangle$** | **30 ($113{,}232$)** | 2.90 (3.14) | **0.5053 (0.0228)** | 0.2321 (0.0487) | 0.2001 (0.0536) | 0.1623 (0.0606) | 0.336 | 0.1146 |
| **Imbalance $\lambda=0.50$, $|Y_{\gamma=0.7}\rangle$** | **36 ($1{,}157{,}484$)** | 2.90 (3.14) | **0.4388 (0.0229)** | 0.1746 (0.0485) | 0.1894 (0.0462) | 0.1801 (0.0476) | **0.361** | 0.1137 |
| **Imbalance $\lambda=0.40$, $|Y_{\gamma=0.7}\rangle$** | **30 ($113{,}232$)** | 3.00 (3.14) | **0.6562 (0.0140)** | 0.4089 (0.0298) | 0.4068 (0.0300) | 0.4156 (0.0293) | 0.640 | 0.0625 |
| **Imbalance $\lambda=0.40$, $|Y_{\gamma=0.7}\rangle$** | **36 ($1{,}157{,}484$)** | 3.00 (3.14) | **0.6022 (0.0141)** | 0.3431 (0.0297) | 0.3659 (0.0279) | 0.3989 (0.0255) | **0.650** | 0.0606 |
| $H_{\mathrm{sg}}(g=0.35)$, Fock $|B=\uparrow\rangle$ | 30 ($113{,}232$) | 1.70 (1.72) | 0.3127 (0.0388) | 0.0865 (0.0816) | 0.0214 (0.1281) | 0.0144 (0.1414) | 0.043 | 0.1773 |
| $H_{\mathrm{sg}}(g=0.35)$, Fock $|B=\uparrow\rangle$ | 36 ($1{,}157{,}484$) | 1.70 (1.72) | 0.2469 (0.0389) | 0.0504 (0.0830) | 0.0124 (0.1219) | 0.0065 (0.1400) | 0.024 | 0.1820 |
| **$H_{\mathrm{sg}}(g=0.50)$, Fock $|B=\uparrow\rangle$** | **30 ($113{,}232$)** | 1.40 (1.42) | **0.6005 (0.0170)** | **0.3849 (0.0318)** | **0.2341 (0.0484)** | **0.1701 (0.0591)** | 0.140 | 0.1405 |
| **$H_{\mathrm{sg}}(g=0.50)$, Fock $|B=\uparrow\rangle$** | **36 ($1{,}157{,}484$)** | 1.40 (1.42) | **0.5408 (0.0171)** | **0.3166 (0.0319)** | **0.1771 (0.0481)** | **0.1188 (0.0592)** | 0.096 | 0.1515 |

For $H_{\mathrm{sg}}(g=0.50)$ the revival densities $d_1$–$d_4$ agree between $N=30$ and $N=36$ to $0.0003$, but the revivals decay quickly ($F_4=0.1188$ at $N=36$) and the late amplitude falls from $0.140$ to $0.096$. The coupling is of order one (mean active-site dressing $2g=1.0$, peak $4g=2.0$). We conclude that the kagome oscillations are not stabilized by $H_{\mathrm{sg}}$. The kagome data at $\lambda=0.50$ and $0.40$ show larger late amplitudes, but at strong Rabi imbalance, towards the trivial limit $\lambda\to0$.

---

## 5. Level Statistics and Eigenstate Diagnostics on Small Clusters

To look for signs of integrability under $H_{\mathrm{sg}}(g)$ or $\lambda<1$, we diagonalize fully symmetry-resolved blocks (removing all spatial symmetries and restricting to $E > 10^{-6}$ bulk states to avoid chiral $E=0$ degeneracies) and compute the mean adjacent level-spacing ratio $\langle r\rangle$ (Wigner–Dyson GOE $= 0.5307$, Poisson $= 0.3863$):

**Table 4: Fully symmetry-resolved level statistics $\langle r\rangle$.**

| Cluster & Symmetry Sector | Parameters | Block Dim | $n_{\mathrm{spacings}}$ ($E>0$ bulk) | $\langle r\rangle$ |
|---|---|---:|---:|---:|
| Triangular $6\times 6$ ($N=36$), $T_{36}\rtimes D_6$ ($A_1$, 432 syms) | Pure PXP ($g=0$) | 553 | 176 | 0.4927 |
| Triangular $6\times 6$ ($N=36$), $T_{36}\rtimes D_6$ ($A_1$) | $H_{\mathrm{sg}}(g=0.05)$ | 553 | 176 | **0.5312** |
| Triangular $6\times 6$ ($N=36$), $T_{36}\rtimes D_6$ ($A_1$) | $H_{\mathrm{sg}}(g=0.10)$ | 553 | 176 | **0.5263** |
| Triangular $6\times 6$ ($N=36$), $T_{36}\rtimes D_6$ ($A_1$) | $H_{\mathrm{sg}}(g=0.15)$ | 553 | 176 | **0.5219** |
| Triangular $6\times 6$ ($N=36$), $T_{36}\rtimes D_6$ ($A_1$) | $H_{\mathrm{sg}}(g=0.20)$ | 553 | 176 | **0.5484** |
| Triangular $6\times 6$ ($N=36$), $T_{12}\rtimes D_6$ ($A_1$, 144 syms) | Imbalance $\lambda=0.70$ | 1463 | 477 | **0.5413** |
| Triangular $6\times 6$ ($N=36$), $T_{12}\rtimes D_6$ ($A_1$) | Imbalance $\lambda=0.50$ | 1463 | 477 | **0.5632** |
| Kagome $3\times 3$ ($N=27$), $T_9\rtimes D_6$ ($A_1$, 108 syms) | $H_{\mathrm{sg}}(g=0.35)$ | 423 | 138 | **0.5344** |
| Kagome $3\times 3$ ($N=27$), $T_9\rtimes D_6$ ($A_1$) | $H_{\mathrm{sg}}(g=0.50)$ | 423 | 138 | **0.5415** |
| Kagome $2\times 4$ ($N=24$), $T_8$ ($k_y=\pi/2$) | Imbalance $\lambda=0.50$ | 1391 | 458 | **0.5121** |
| Kagome $2\times 4$ ($N=24$), $T_8$ ($k_y=\pi/2$) | Imbalance $\lambda=0.40$ | 1391 | 458 | **0.5253** |

The perturbed and Rabi-imbalanced Hamiltonians give values near the GOE value, within the fluctuations expected for 138–477 spacings. (On $3\times 3$ pure kagome at $g=0$, an extra $L=3$ finite-size automorphism lowers $T_9\rtimes D_6$ $\langle r\rangle$ to $0.3908$, compared with $0.5344\text{–}0.5415$ at $g=0.35, 0.50$.)

We further diagonalize the complete 979-dimensional $G_{3\mathrm{ph}}$-invariant sector ($T_3 \times C_3$, order 9, containing $100.00\%$ of the $\mathbb{Z}_3$-clock state) on Triangular $N=27$ with **all residual symmetries fully resolved** so that every $E \neq 0$ level inside each sub-block is strictly non-degenerate ($\min \Delta E \ge 3.1\times 10^{-5}$, reproducible across 1-thread and 2-thread runs to $<3\times 10^{-14}$): specifically, resolving the $\mathbb{Z}_3$ cyclic clock shift $T_{(1,1)}$ ($A_0\to A_1\to A_2$) splits $G_{3\mathrm{ph}}$ into $q_{11}=1, 2$ (dim 306 each, already non-degenerate) and $q_{11}=0$ (dim 367), which is further split by $T_{(1,0)}$ ($q_{10}=0,1,2$; dims $127, 120, 120$) for $p6m$-symmetric $H_{\mathrm{sg}}(g)$ or by spatial inversion $I=\pm 1$ for Rabi-imbalanced $H(\lambda)$ ($\lambda<1$). We compute eigenstate overlaps $|\langle E_n|\Psi_{\mathbb{Z}_3}\rangle|^2$, bipartite von Neumann entanglement entropies $S_E(E_n)$ (contiguous 13-site half), and real-time entanglement growth $S_E(t)$:

**Table 5: Triangular $N=27$ symmetry-resolved eigenstate and entanglement diagnostics ($G_{3\mathrm{ph}}$ sector, dim $=979$).**

| Model | $\sum_{\mathrm{top\,16}}|\langle E_n|\Psi_{\mathbb{Z}_3}\rangle|^2$ ($\mathrm{top\,15}$) | Bulk $S_E(E\approx 0)$ | Clock-state levels $S_E^{\min}$ / med | $\Delta E_{\mathrm{TDVP}}$ | Energies of the largest-overlap levels $E_n$ ($q_{11}$) | $S_E(t=0,3,6,9,12,15)$ |
|---|---:|---:|---:|---:|---|---|
| Pure PXP | 0.4607 (0.4472) | 4.245 | 2.681 / 3.811 | 2.000 | $\pm 1.040\,(1,2),\, \pm 3.413\,(0),\, \pm 5.745\,(2,1)$ | $0.00, 2.83, 3.95, 4.10, 4.13, 4.02$ |
| Pure PXP ($|0\rangle$ control) | — | 4.245 | — | — | — | $0.00, 4.05, 4.13, 3.81, 3.79, 3.91$ |
| **$H_{\mathrm{sg}}(g=0.10)$** | **0.6208** (0.5969) | 4.204 | **1.361** / 3.944 | 2.634 | $\pm 1.324\,(1,2),\, \pm 4.086\,(0),\, \pm 6.802\,(2,1)$ | $0.00, 1.35, 2.13, 2.87, 3.12, 3.14$ |
| **$H_{\mathrm{sg}}(g=0.15)$** | **0.7177** (0.6925) | 4.214 | **1.170** / 3.407 | 2.968 | $\pm 1.468, \pm 1.536\,(1,2),\, \pm 4.528\,(0),\, \pm 7.564\,(2,1)$ | **$0.00, 0.91, 1.69, 2.15, 2.55, 2.79$** |
| $H_{\mathrm{sg}}(g=0.15)$ ($|0\rangle$ control) | — | 4.214 | — | — | — | **$0.00, 4.21, 3.97, 3.91, 4.13, 3.70$** |
| **$H_{\mathrm{sg}}(g=0.20)$** | **0.7833** (0.7584) | 4.194 | **1.180** / 2.883 | 3.308 | $\pm 1.668\,(1,2),\, \pm 5.003, \pm 5.004\,(0),\, \pm 8.388\,(2,1)$ | $0.00, 0.68, 1.37, 1.88, 2.21, 2.52$ |
| **Imbalance $\lambda=0.70$** | **0.7530** (0.7352) | 4.186 | **1.516** / 3.478 | 2.000 | $\pm 1.050\,(1,2),\, \pm 3.108, \pm 3.132\,(0),\, \pm 5.226\,(2,1)$ | $0.00, 1.03, 1.63, 2.12, 2.49, 2.83$ |
| **Imbalance $\lambda=0.50$** | **0.9567** (0.9548) | 4.195 | **0.876** / 1.672 | 2.000 | $\pm 1.015\,(1,2),\, \pm 3.052\,(0),\, \pm 5.093\,(2,1),\, \pm 7.147\,(1,2)$ | $0.00, 0.31, 0.58, 0.70, 0.77, 0.87$ |

Within the same Hamiltonian $H_{\mathrm{sg}}(g=0.15)$ at $N=27$, the polarized state $|0\rangle$ reaches $S_E(t=3)=4.210$, near the bulk value, whereas the $\mathbb{Z}_3$-clock state has $S_E(t=3)=0.913$ and $S_E(t=15)=2.795$, still growing. The clock state overlaps mainly with a set of roughly equally spaced eigenstates ($\Delta E \approx 3.02$, compared with $\Delta E_{\mathrm{TDVP}} = 2.968$) whose clock quasimomentum advances by one unit per level, as expected from the dynamical relation $|\Psi_{\mathbb{Z}_3}(t+T/3)\rangle = T_{(1,1)}|\Psi_{\mathbb{Z}_3}(t)\rangle$ of the TDVP orbit. These diagnostics are for one cluster size only.

---

## 6. Scope, Limitations, and What Remains Open

1. **Pure PXP ($g=0$, $\lambda=1$) remains open.** Type-I clique covers do not exist on either lattice (Theorem 1), and the $\mathbb{Z}_3$-clock state minimizes the period-averaged leakage only among product states on a maximum independent set with all other sites down (Theorem 2). All tested states thermalize up to $N=36$; other initial states are not excluded.
2. **Triangular lattice with $H_{\mathrm{sg}}(g)$, $g=0.10$–$0.20$.** The data show slowly decaying oscillations over roughly 5–10 periods. The late-time amplitude is lower at $N=45$ than at $N=36$ (Section 1), so persistence at large size is not established. The lifetime for $N,t\to\infty$ is open.
3. **Kagome lattice.** We found no weak symmetric perturbation that stabilizes oscillations. $H_{\mathrm{sg}}(0.50)$ is an order-one coupling and its late amplitude decreases with $N$.
4. **Rabi imbalance.** The data at $\lambda\lesssim0.5$ approach the limit of decoupled free spins.

---

## 7. Reproduction Instructions

The script `solve_pc012072.py` in this folder computes the tables above and writes `results_data.json` (the 45-site values quoted in Section 1 are not produced by it):

```bash
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 NUMBA_NUM_THREADS=2 \
  python3 solve_pc012072.py
```

Runtime: ~8 minutes on 2 CPU threads, <2 GB RAM.
