# Exact Subspace Universality with Fixed Random Optical Mode Mixers

**Problem ID:** PC-014604  
**Verdict:** `partial` (rigorous lower bounds, positive non-universality probability, generic local submersion at $L \ge 2d$, deterministic open-set $U(d)$-universality at $L = O(d)$ independent of $n$, exact Jacobian Gram / martingale pinching identities, and 45-digit `mpmath` Newton–Kantorovich certificates; **high-probability global surjectivity onto $U(d)$ for Haar-random $V$ at $L = Cd$ remains open**).

---

## 1. Problem Formulation and Exact Reduction

### 1.1 Architecture and Exact Subspace Realization
Fix integers $2 \le d < n$ and $L \ge 1$. For a single fixed unitary mixer $V \in U(n)$ and phase vector $\theta = (\theta_1, \dots, \theta_L) \in \mathbb{T}^{Ln}$ ($\mathbb{T} = \mathbb{R}/2\pi\mathbb{Z}$), define
$$U_V(\theta) := V D(\theta_L) V D(\theta_{L-1}) V \cdots V D(\theta_1) V \in U(n), \qquad D(\theta_l) := \operatorname{diag}\!\bigl(e^{i\theta_{l,1}}, \dots, e^{i\theta_{l,n}}\bigr).$$
(Note that this matches the problem statement and Eq. (S.7.4) of Goel et al. [1], which places fixed mixers both between and at the ends of the $L$ phase planes. By contrast, Álvarez-Vizoso & Barral [2] use $D_M V_{M-1} \cdots D_2 V_1 D_1$ without end mixers, and Girouard & Quesada [5] Eq. (30) use $D_{2N+5} F_N \cdots F_N D_1$.)

Fix ordered subsets $S_{\mathrm{in}}, S_{\mathrm{out}} \subseteq \{1,\dots,n\}$ with $|S_{\mathrm{in}}| = |S_{\mathrm{out}}| = d$. Let $P_{\mathrm{in}}, P_{\mathrm{out}} \in \mathbb{C}^{n\times d}$ be the corresponding coordinate inclusion isometries ($P_{\mathrm{in}}^\dagger P_{\mathrm{in}} = P_{\mathrm{out}}^\dagger P_{\mathrm{out}} = I_d$), and let $Q_{\mathrm{out}} \in \mathbb{C}^{(n-d)\times n}$ be the complement projection isometry ($Q_{\mathrm{out}} Q_{\mathrm{out}}^\dagger = I_{n-d}$, $Q_{\mathrm{out}} P_{\mathrm{out}} = 0$, $P_{\mathrm{out}} P_{\mathrm{out}}^\dagger + Q_{\mathrm{out}}^\dagger Q_{\mathrm{out}} = I_n$). We denote the truncated transfer matrix by $M_V(\theta) := P_{\mathrm{out}}^\dagger U_V(\theta) P_{\mathrm{in}} \in \mathbb{C}^{d\times d}$ and the subspace map by
$$\Psi_V : \mathbb{T}^{Ln} \to \operatorname{St}(d, n), \qquad \Psi_V(\theta) := U_V(\theta) P_{\mathrm{in}},$$
where $\operatorname{St}(d, n) := \{X \in \mathbb{C}^{n\times d} : X^\dagger X = I_d\}$ is the complex Stiefel manifold. A mixer $V$ is *exact $U(d)$-universal at depth $L$* (for $(S_{\mathrm{in}}, S_{\mathrm{out}})$) if for every $T \in U(d)$ there exists $\theta \in \mathbb{T}^{Ln}$ such that $Q_{\mathrm{out}} U_V(\theta) P_{\mathrm{in}} = 0$ and $P_{\mathrm{out}}^\dagger U_V(\theta) P_{\mathrm{in}} = T$.

### 1.2 Lemma 1 (Stiefel Equivalence, Gauge Reduction, and Exact Threshold)
1. **Stiefel equivalence:** For any $U \in U(n)$ and $T \in U(d)$,
   $$P_{\mathrm{out}}^\dagger U P_{\mathrm{in}} = T \iff U P_{\mathrm{in}} = P_{\mathrm{out}} T.$$
   *Proof.* ($\Leftarrow$) Left-multiply by $P_{\mathrm{out}}^\dagger$. ($\Rightarrow$) For every $x \in \mathbb{C}^d$,
   $$\|P_{\mathrm{out}}^\dagger U P_{\mathrm{in}} x\|_2^2 + \|Q_{\mathrm{out}} U P_{\mathrm{in}} x\|_2^2 = \|U P_{\mathrm{in}} x\|_2^2 = \|x\|_2^2 = \|T x\|_2^2 = \|P_{\mathrm{out}}^\dagger U P_{\mathrm{in}} x\|_2^2,$$
   so $Q_{\mathrm{out}} U P_{\mathrm{in}} x = 0$. Hence $U P_{\mathrm{in}} = (P_{\mathrm{out}} P_{\mathrm{out}}^\dagger + Q_{\mathrm{out}}^\dagger Q_{\mathrm{out}}) U P_{\mathrm{in}} = P_{\mathrm{out}} T$. $\square$

2. **Dimension and gauge reduction:** The real dimension of $\operatorname{St}(d, n)$ is
   $$\dim_{\mathbb{R}} \operatorname{St}(d, n) = 2nd - d^2 = d^2 + 2d(n-d),$$
   corresponding to $d^2$ real parameters for the target $T \in U(d)$ plus $2d(n-d)$ real off-block zero-leakage constraints $Q_{\mathrm{out}} U P_{\mathrm{in}} = 0$. (The fiber of the projection $U(n) \to \operatorname{St}(d,n)$ is isomorphic to $U(n-d)$, of dimension $(n-d)^2 = n^2 - (2nd - d^2)$.)
   Shifting $\tilde{\theta}_l := \theta_l - \theta_{l,1}\mathbf{1}_n$ for $l = 2,\dots,L$ and $\tilde{\theta}_1 := \theta_1 + \bigl(\sum_{l=2}^L \theta_{l,1}\bigr)\mathbf{1}_n$ leaves $U_V(\theta)$ unchanged and sets $\tilde{\theta}_{l,1} = 0$ for all $l \ge 2$. Thus $\Psi_V$ factors through a smooth map $\widetilde{\Psi}_V : \mathbb{T}^{L(n-1)+1} \to \operatorname{St}(d, n)$ with the exact same image, leaving $\mathrm{eff}(n, L) := L(n-1)+1$ effective real parameters.

3. **Parameter-counting threshold:** We have $\mathrm{eff}(n, L) \ge \dim_{\mathbb{R}} \operatorname{St}(d, n)$ if and only if
   $$L \ge L^*(n, d) := \left\lceil \frac{2nd - d^2 - 1}{n - 1} \right\rceil = \left\lceil 2d - \frac{(d-1)^2}{n - 1} \right\rceil.$$
   In particular, $L^*(n, d) = 2d$ if and only if $(d-1)^2 < n - 1$, i.e., $n \ge n_{\mathrm{crit}}(d) := (d-1)^2 + 2 = d^2 - 2d + 3$ (for $d=2$, all $n \ge 3$; for $d=3$, $n \ge 6$; for $d=4$, $n \ge 11$).

*Remark.* Goel et al. [1] (Sec. III, Fig. 4, App. S.7) empirically observed success probability approaching $1$ around $L \approx 2d$ and motivated the factor of $2$ by counting $d(n-d)$ complex leakage amplitudes. Lemma 1 makes this exact: there are $2d(n-d) + d^2$ real constraints and $n - 1$ relative phases per plane (plus $1$ global phase), giving $L^* = 2d$ precisely for $n \ge (d-1)^2 + 2$.

---

## 2. Main Analytical Results

### 2.1 Theorem 1 (Measure-Zero Obstructions Below $L^*(n, d)$)
Fix $2 \le d < n$, any $S_{\mathrm{in}}, S_{\mathrm{out}}$ of size $d$, and assume $L < L^*(n, d)$, so $\mathrm{eff}(n, L) = L(n-1)+1 < 2nd - d^2$.

- **(a) Fixed mixer in $\operatorname{St}(d, n)$:** For every fixed $V \in U(n)$, $\Psi_V(\mathbb{T}^{Ln}) = \widetilde{\Psi}_V(\mathbb{T}^{L(n-1)+1})$ has measure zero in $\operatorname{St}(d, n)$.
- **(b) Independent Haar mixers:** For independent Haar-random mixers $(V_1, \dots, V_{L+1}) \in U(n)^{L+1}$ and every fixed $T \in U(d)$, the set of tuples admitting $\theta \in \mathbb{T}^{Ln}$ with $V_{L+1} D(\theta_L) V_L \cdots D(\theta_1) V_1 P_{\mathrm{in}} = P_{\mathrm{out}} T$ has Haar measure zero in $U(n)^{L+1}$.
- **(c) Repeated Haar mixer at $L = 1$:** For $L = 1$ and every fixed $T \in U(d)$ (e.g., $T = I_d$), the set of $V \in U(n)$ admitting $\theta_1 \in \mathbb{T}^n$ with $V D(\theta_1) V P_{\mathrm{in}} = P_{\mathrm{out}} T$ has Haar measure zero in $U(n)$. In particular, Haar-a.e. $V \in U(n)$ is not $U(d)$-universal at $L = 1$.

*Proof.*  
**(a)** Every point of $\mathbb{T}^{L(n-1)+1}$ is a critical point of $\widetilde{\Psi}_V$ because $L(n-1)+1 < \dim_{\mathbb{R}} \operatorname{St}(d, n)$; apply Sard's theorem.  
**(b)** Fix $U_0 \in U(n)$ such that $U_0 P_{\mathrm{in}} = P_{\mathrm{out}} T$ (possible since both are orthonormal $d$-frames in $\mathbb{C}^n$). Given $(V_1, \dots, V_L) \in U(n)^L$ and $\tilde{\theta} \in \mathbb{T}^{L(n-1)+1}$, set $W := D(\tilde{\theta}_L) V_L \cdots D(\tilde{\theta}_1) V_1 \in U(n)$. By Lemma 1, $V_{L+1} W P_{\mathrm{in}} = U_0 P_{\mathrm{in}}$ holds iff $(U_0^\dagger V_{L+1} W) P_{\mathrm{in}} = P_{\mathrm{in}}$, i.e., $U_0^\dagger V_{L+1} W = C$ for some $C$ in the stabilizer subgroup $\operatorname{Stab}_{U(n)}(P_{\mathrm{in}}) \cong U(n-d)$, equivalently $V_{L+1} = U_0 C W^\dagger$. Thus the reachable mixer tuples lie in the image of the smooth map
$$(V_1, \dots, V_L, \tilde{\theta}, C) \longmapsto (V_1, \dots, V_L, U_0 C W^\dagger)$$
from a manifold of real dimension $L n^2 + L(n-1) + 1 + (n-d)^2$ into $U(n)^{L+1}$ of dimension $(L+1)n^2$. Since
$$(L+1)n^2 - \bigl(Ln^2 + L(n-1) + 1 + (n-d)^2\bigr) = (2nd - d^2) - \bigl(L(n-1)+1\bigr) > 0,$$
the image has Haar measure zero by Sard's theorem.  
**(c)** For $L = 1$, $V D(\theta_1) V P_{\mathrm{in}} = P_{\mathrm{out}} T \iff D(\theta_1) V P_{\mathrm{in}} = V^\dagger P_{\mathrm{out}} T$. Let $s_1$ be the first mode in $S_{\mathrm{in}}$. Taking squared moduli in column $1$ at row $r$ eliminates $\theta_1$:
$$f_{r,T}(V) := |V_{r, s_1}|^2 - |(V^\dagger P_{\mathrm{out}} T)_{r, 1}|^2 = 0.$$
The function $f_{r,T} : U(n) \to \mathbb{R}$ is real-analytic on the connected real-analytic manifold $U(n)$. Since $d < n$ and $n \ge 3$, pick $k \notin S_{\mathrm{out}}$ and $r \notin \{s_1, k\}$. Choose a permutation matrix $V_0 \in U(n)$ satisfying $V_0 e_{s_1} = e_r$ and $V_0 e_r = e_k$ (if $s_1 = k$, take the transposition $(s_1\ r)$; if $s_1 \neq k$, take the $3$-cycle $(s_1\ r\ k)$). Then $|(V_0)_{r, s_1}|^2 = 1$, while $(V_0)_{j, r} = \delta_{j, k} = 0$ for all $j \in S_{\mathrm{out}}$, so $(V_0^\dagger P_{\mathrm{out}} T)_{r, 1} = 0$ and $f_{r,T}(V_0) = 1 \neq 0$. Therefore $f_{r,T}^{-1}(0)$ is a proper real-analytic subset of connected $U(n)$, hence has Haar measure zero. $\square$

*Scope caveats.* Part (a) does **not** by itself prohibit a special fixed $V$ from hitting the lower-dimensional submanifold $P_{\mathrm{out}} U(d) \subset \operatorname{St}(d, n)$ (dim $d^2$) when $d^2 \le L(n-1)+1 < 2nd - d^2$; indeed, in Section 3 (Exp G) the DFT mixer $F_6$ at $d = 3, L = 5$ ($\mathrm{eff} = 26 < 27 = \dim_{\mathbb{R}}\operatorname{St}(3,6)$) hits $3/5$ Haar-random $T \in U(3)$ (tolerance $10^{-10}$). Part (c) is proved analytically **only for $L = 1$**; extending measure-zero non-reachability to repeated $V$ with $2 \le L < L^*(n, d)$ requires ruling out a positive-measure set of mixers $V$ whose solutions $\theta$ lie entirely in the critical locus $\{\operatorname{rk}(D_V F) < 2nd - d^2\}$ (not closed here).

---

### 2.2 Theorem 2 (Strictly Positive Non-Universality Probability for All Finite $n, d, L$)
For all integers $2 \le d < n$, $L \ge 1$, and any $S_{\mathrm{in}}, S_{\mathrm{out}}$ of size $d$,
$$\mathbb{P}_{V \sim \operatorname{Haar}(U(n))}\bigl(V \text{ is exact } U(d)\text{-universal at depth } L\bigr) < 1.$$
More concretely, $V$ fails to be $U(d)$-universal whenever:
- $\|V - I_n\|_{\mathrm{op}} < \sqrt{2}/(L+1)$ if $S_{\mathrm{in}} = S_{\mathrm{out}}$ (for the cyclic shift $X_d \in U(d)$, every $\theta \in \mathbb{T}^{Ln}$ obeys $\|M_V(\theta) - X_d\|_{\mathrm{op}} \ge \sqrt{2} - (L+1)\|V - I_n\|_{\mathrm{op}}$ and $\|M_V(\theta) - X_d\|_F \ge \sqrt{d}\,(\sqrt{2} - (L+1)\|V - I_n\|_{\mathrm{op}})$);
- $\|V - I_n\|_{\mathrm{op}} < 1/(L+1)$ if $S_{\mathrm{in}} \neq S_{\mathrm{out}}$ (every $T \in U(d)$ and every $\theta \in \mathbb{T}^{Ln}$ obeys $\|M_V(\theta) - T\|_{\mathrm{op}} \ge 1 - (L+1)\|V - I_n\|_{\mathrm{op}}$).

*Proof.* At $V = I_n$, $U_{I_n}(\theta) = D(\theta_L)\cdots D(\theta_1)$ is diagonal. Telescoping $U_V(\theta) - U_{I_n}(\theta) = \sum_{m=0}^L A_m (V - I_n) B_m$ with unitary $A_m, B_m \in U(n)$ gives
$$\|M_V(\theta) - M_{I_n}(\theta)\|_{\mathrm{op}} \le \|U_V(\theta) - U_{I_n}(\theta)\|_{\mathrm{op}} \le (L+1)\|V - I_n\|_{\mathrm{op}}.$$
If $S_{\mathrm{in}} = S_{\mathrm{out}}$, $M_{I_n}(\theta)$ is diagonal, so for every basis vector $e_j$ ($j = 1,\dots,d$) the unit vector $M_{I_n}(\theta) e_j \in \mathbb{C} e_j$ is orthogonal to $X_d e_j = e_{(j \bmod d) + 1}$ (as $d \ge 2$). Hence $\|(M_{I_n}(\theta) - X_d) e_j\|_2 = \sqrt{2}$, and by the reverse triangle inequality each column satisfies
$$\|(M_V(\theta) - X_d) e_j\|_2 \ge \|(M_{I_n}(\theta) - X_d) e_j\|_2 - \|(M_V(\theta) - M_{I_n}(\theta)) e_j\|_2 \ge \sqrt{2} - (L+1)\|V - I_n\|_{\mathrm{op}}.$$
This gives the operator-norm bound $\|M_V(\theta) - X_d\|_{\mathrm{op}} \ge \|(M_V(\theta) - X_d) e_1\|_2 \ge \sqrt{2} - (L+1)\|V - I_n\|_{\mathrm{op}}$, and when $\sqrt{2} - (L+1)\|V - I_n\|_{\mathrm{op}} \ge 0$ (otherwise the lower bound is trivially nonpositive), squaring and summing over $j = 1,\dots,d$ gives $\|M_V(\theta) - X_d\|_F \ge \sqrt{d}\,\bigl(\sqrt{2} - (L+1)\|V - I_n\|_{\mathrm{op}}\bigr)$. If $S_{\mathrm{in}} \neq S_{\mathrm{out}}$, choose $j$ with $s_j^{\mathrm{in}} \notin S_{\mathrm{out}}$; then $M_{I_n}(\theta) e_j = 0$, so $\|(M_{I_n}(\theta) - T) e_j\|_2 = \|T e_j\|_2 = 1$ for every $T \in U(d)$, giving $\|M_V(\theta) - T\|_{\mathrm{op}} \ge 1 - (L+1)\|V - I_n\|_{\mathrm{op}}$. Since each nonempty open operator-norm ball around $I_n$ has strictly positive Haar measure in the compact group $U(n)$, the universality probability is strictly less than $1$. $\square$

(Notice the same bound applies around any diagonal-times-identity matrix $D_0$ since $D_0 V$ can be absorbed into the phase planes only when $V$ is multiplied on left/right by phase masks, though here $I_n$ already suffices for any fixed $n, d, L$.)

---

### 2.3 Theorem 3 (Generic Full Jacobian Rank / Local Submersion at $L \ge 2d$)
For all integers $2 \le d < n$, all $L \ge 2d$, and $S_{\mathrm{in}} = S_{\mathrm{out}}$, for Haar-almost every $V \in U(n)$ and Lebesgue-almost every $\theta \in \mathbb{T}^{Ln}$, the differential $D_\theta \Psi_V(\theta) : \mathbb{R}^{Ln} \to T_{\Psi_V(\theta)} \operatorname{St}(d, n)$ is surjective (i.e., has full real rank $2nd - d^2$).

*Proof.* Without loss of generality let $S_{\mathrm{in}} = S_{\mathrm{out}} = \{1,\dots,d\}$. First take $L = 2d$. Define the normalized DFT $(F_d)_{jk} = d^{-1/2}\omega^{jk}$ with $\omega = e^{-2\pi i/d}$ ($j, k \in \{0,\dots,d-1\}$), set $\alpha_p := (p+1)^2/d^2$ ($p = 0,\dots,d-1$), $\Lambda := \operatorname{diag}(e^{i\alpha_0},\dots,e^{i\alpha_{d-1}})$, and $A := F_d \Lambda F_d^\dagger \in U(d)$. Consider the real-analytic curve
$$V(t) := e^{itH} V_0, \qquad V_0 := A \oplus I_{n-d}, \qquad H := \begin{pmatrix} 0 & B \\ B^\dagger & 0 \end{pmatrix}, \qquad B := b \mathbf{1}_{n-d}^T, \quad b := (1, 2, \dots, d)^T.$$
For $\beta \in \mathbb{R}$, define phases $\theta(\beta) \in \mathbb{T}^{2dn}$ by setting $\theta_{d+1} = (\beta, 0, \dots, 0)$ (so $D_{d+1}^{\mathrm{top}}(\beta) = \operatorname{diag}(e^{i\beta}, 1, \dots, 1)$ and $D_{d+1}^{\mathrm{anc}} = I_{n-d}$) and $\theta_l = 0$ ($D_l = I_n$) for all $l \in \{1,\dots,2d\} \setminus \{d+1\}$.

**Step 1 (Top $d^2$-dimensional block, all $\beta \in (0, \pi)$).** At $t = 0$, $U_{V(0)}(\theta) = M(\theta) \oplus D_{2d}^{\mathrm{anc}}\cdots D_1^{\mathrm{anc}}$ with $M(\theta) = A D_{2d}^{\mathrm{top}} \cdots D_1^{\mathrm{top}} A \in U(d)$. Denote $M_0 := M(\theta(\beta))$. For each $l = 1,\dots,2d$, let $P_l$ be the product of matrices strictly to the right of $D_l^{\mathrm{top}}$ (so $P_l = A^l$ for $l = 1,\dots,d$, $P_{d+1} = A^{d+1}$, and $P_l = A^{l-d-1} D_{d+1}^{\mathrm{top}}(\beta) A^{d+1}$ for $l = d+2,\dots,2d$). Then $i^{-1} M_0^\dagger \partial_{\theta_{l,k}} M(\theta(\beta)) = P_l^\dagger E_{kk} P_l \in \operatorname{Herm}_d$. Suppose $K \in \operatorname{Herm}_d$ is orthogonal under $\langle K, X\rangle = \operatorname{tr}(KX)$ to all $P_l^\dagger E_{kk} P_l$, i.e.,
$$\operatorname{diag}(P_l K P_l^\dagger) = 0 \qquad \forall\, l \in \{1,\dots,2d\}.$$
Put $\widetilde{K} := D_{d+1}^{\mathrm{top}}(\beta) A^{d+1} K A^{-(d+1)} D_{d+1}^{\mathrm{top}}(\beta)^\dagger \in \operatorname{Herm}_d$ and $\widehat{K} := F_d^\dagger \widetilde{K} F_d \in \operatorname{Herm}_d$.
- For $l = d+1,\dots,2d$, setting $m := l - d - 1 \in \{0,\dots,d-1\}$ gives $P_l K P_l^\dagger = A^m \widetilde{K} A^{-m} = F_d \Lambda^m \widehat{K} \Lambda^{-m} F_d^\dagger$, so for all $j, m \in \{0,\dots,d-1\}$,
  $$0 = \frac{1}{d} \sum_{p,q=0}^{d-1} \omega^{j(p-q)} e^{im(\alpha_p - \alpha_q)} \widehat{K}_{pq}.$$
  Multiplying by $\omega^{-jr}$ and summing over $j = 0,\dots,d-1$ decouples each residue class $r \in \{0,\dots,d-1\}$:
  $$\sum_{p=0}^{d-1} z_{r,p}^m \widehat{K}_{p, (p-r)\bmod d} = 0 \qquad (m = 0,\dots,d-1), \qquad z_{r,p} := e^{i(\alpha_p - \alpha_{(p-r)\bmod d})}.$$
  For each $r \in \{1,\dots,d-1\}$, the integers $\delta_r(p) := d^2(\alpha_p - \alpha_{(p-r)\bmod d})$ satisfy:
  - for $p \in \{r,\dots,d-1\}$: $\delta_r(p) = (p+1)^2 - (p-r+1)^2 = r(2p-r+2)$, strictly positive and strictly increasing in $p$, bounded above by $d^2 - 1$;
  - for $p \in \{0,\dots,r-1\}$: $\delta_r(p) = (p+1)^2 - (p-r+d+1)^2 = -(d-r)(2p+d-r+2)$, strictly negative and strictly decreasing in $p$, bounded below by $-(d^2 - 1)$.  
  Hence all $d$ integers $\{\delta_r(p)\}_{p=0}^{d-1}$ are pairwise distinct and lie in $[-(d^2-1), d^2-1]$, whose diameter $2(d^2-1)$ is strictly less than $2\pi d^2$. Therefore the nodes $\{z_{r,p}\}_{p=0}^{d-1}$ are pairwise distinct on $S^1$, the $d\times d$ Vandermonde matrix $(z_{r,p}^m)_{m,p=0}^{d-1}$ is invertible, and $\widehat{K}_{p, (p-r)\bmod d} = 0$ for all $p$ and all $r \ge 1$. Thus $\widehat{K} = \operatorname{diag}(h_0,\dots,h_{d-1})$ with $h_p \in \mathbb{R}$, and the $r = 0, m = 0$ equation gives $\sum_{p=0}^{d-1} h_p = 0$.
- For $l = 1,\dots,d$, since $A^l$ commutes with $A^{d+1}$, letting $s := l - d - 1 \in \{-d,\dots,-1\}$ and $C := F_d^\dagger D_{d+1}^{\mathrm{top}}(\beta) F_d$ gives $0 = \operatorname{diag}(A^s F_d (C^\dagger \widehat{K} C) F_d^\dagger A^{-s})$. Repeating the exact same DFT decoupling and Vandermonde argument (multiplying the $s$-index equations by $z_{r,p}^d$ preserves invertibility since $|z_{r,p}| = 1$) shows that $C^\dagger \widehat{K} C$ is diagonal.
  Since $D_{d+1}^{\mathrm{top}}(\beta) = I_d + (e^{i\beta}-1) e_0 e_0^T$ and $(F_d^\dagger e_0)_p = d^{-1/2}$, we have $C = I_d - \gamma \mathbf{1}\mathbf{1}^T$ with $\gamma := (1 - e^{i\beta})/d$. Using $\mathbf{1}^T \widehat{K} \mathbf{1} = \sum_u h_u = 0$, every off-diagonal entry ($p \neq q$) satisfies
  $$0 = (C^\dagger \widehat{K} C)_{pq} = -\bar{\gamma} h_q - \gamma h_p = -\frac{1-\cos\beta}{d}(h_p + h_q) + i\frac{\sin\beta}{d}(h_p - h_q).$$
  For every $\beta \in (0, \pi)$, $\sin\beta > 0$ and $1 - \cos\beta > 0$, forcing $h_p = h_q = 0$ for all $p, q$. Thus $K = 0$, so the top-block phase Jacobian maps surjectively onto $T_{M_0} U(d)$ (real rank $d^2$) for all $\beta \in (0, \pi)$.

**Step 2 (Ancilla $2d(n-d)$-dimensional block, small $\beta_0 \in (0, \pi)$).** Define the rescaled map
$$\widehat{G}(t, \theta) := \Bigl(\Pi_{T_{M_0} U(d)}\bigl(P_{\mathrm{out}}^\dagger U_{V(t)}(\theta) P_{\mathrm{in}} - M_0\bigr),\; t^{-1} Q_{\mathrm{out}} U_{V(t)}(\theta) P_{\mathrm{in}}\Bigr) \in T_{M_0} U(d) \times \mathbb{C}^{(n-d)\times d} \cong \mathbb{R}^{2nd - d^2}.$$
Because $Q_{\mathrm{out}} U_{V(0)}(\theta) P_{\mathrm{in}} \equiv 0$, $\widehat{G}$ extends real-analytically across $t = 0$, with second component at $t = 0$ equal to
$$L_{\mathrm{anc}}(\theta) := \left.\frac{\partial}{\partial t}\right|_{t=0} Q_{\mathrm{out}} U_{V(t)}(\theta) P_{\mathrm{in}} = i \sum_{m=0}^{2d} S_m^{\mathrm{anc}} B^\dagger A_m,$$
where $S_m^{\mathrm{anc}} = D_{2d}^{\mathrm{anc}}\cdots D_{m+1}^{\mathrm{anc}}$ ($S_{2d}^{\mathrm{anc}} = I_{n-d}$) and $A_m = A D_m^{\mathrm{top}}\cdots D_1^{\mathrm{top}} A$ ($A_0 = A$). At $\theta = \theta(\beta)$, $\partial_{\theta^{\mathrm{anc}}} (P_{\mathrm{out}}^\dagger U_{V(0)}(\theta) P_{\mathrm{in}}) = 0$, so $D_\theta \widehat{G}(0, \theta(\beta))$ is block lower-triangular. For each ancilla mode $a \in \{d+1,\dots,n\}$ and layer $l \in \{1,\dots,2d\}$, differentiating $L_{\mathrm{anc}}$ with respect to $\theta_{l,a}$ affects only row $a - d$ and gives (since $e_{a-d}^T B^\dagger = b^T$)
$$\frac{\partial (L_{\mathrm{anc}})_{a-d,\cdot}}{\partial \theta_{l,a}}\Big|_{\theta(\beta)} = -\sum_{m=0}^{l-1} b^T A_m \in \mathbb{C}^{1\times d}.$$
Taking successive differences $\partial_{\theta_{1,a}}, \partial_{\theta_{2,a}} - \partial_{\theta_{1,a}}, \dots, \partial_{\theta_{2d,a}} - \partial_{\theta_{2d-1,a}}$ transforms the $a$-th diagonal block (up to sign) into the $2d$ row vectors $v_m := b^T A_m$ ($m = 0,\dots,2d-1$), decoupled identically across all $n - d$ ancilla modes.

Evaluate this $2d \times 2d$ real matrix at $\beta = 0$, where $A_m = A^{m+1} = F_d \Lambda^{m+1} F_d^\dagger$. Setting $w^T := b^T F_d$, we have:
- $w_0 = d^{-1/2}\sum_{j=0}^{d-1}(j+1) = \frac{1}{2}\sqrt{d}(d+1) > 0$;
- for $q \in \{1,\dots,d-1\}$, letting $\zeta = \omega^q \neq 1$ ($\zeta^d = 1$), the identity $(\zeta - 1)\sum_{j=0}^{d-1}(j+1)\zeta^j = d\zeta^d - \sum_{j=0}^{d-1}\zeta^j = d$ gives $w_q = \sqrt{d}/(\omega^q - 1) \neq 0$.

Right-multiplying each $v_m$ by the unitary $F_d$ yields $u_m = (w_0 e^{i(m+1)\alpha_0}, \dots, w_{d-1} e^{i(m+1)\alpha_{d-1}})$. If $c \in \mathbb{C}^d$ satisfies $\operatorname{Re}(u_m c) = 0$ for all $m = 0,\dots,2d-1$, then
$$\sum_{q=0}^{d-1} \Bigl((w_q c_q e^{i\alpha_q}) (e^{i\alpha_q})^m + (\overline{w_q c_q} e^{-i\alpha_q})(e^{-i\alpha_q})^m\Bigr) = 0 \qquad (m = 0,\dots,2d-1).$$
Since $0 < \alpha_0 < \alpha_1 < \dots < \alpha_{d-1} = 1 < \pi$, the $2d$ points $\{e^{i\alpha_q}, e^{-i\alpha_q}\}_{q=0}^{d-1}$ are pairwise distinct on $S^1$. The resulting $2d \times 2d$ Vandermonde matrix is invertible, so $w_q c_q e^{i\alpha_q} = 0$, hence $c_q = 0$ for all $q$ (as $w_q \neq 0$). Thus the $2d\times 2d$ ancilla block has full rank $2d$ at $\beta = 0$.

**Step 3 (Perturbation, padding, and Fubini).** By continuity of the determinant, there exists $\beta_0 \in (0, \pi)$ such that at $\beta = \beta_0$ the ancilla block retains full rank $2d$, while by Step 1 the top block has full rank $d^2$. Hence $D_\theta \widehat{G}(0, \theta(\beta_0))$ has full row rank $d^2 + 2d(n-d) = 2nd - d^2$. By continuity in $t$, there exists $t_0 > 0$ such that $\operatorname{rk}(D_\theta \widehat{G}(t_0, \theta(\beta_0))) = 2nd - d^2$. For fixed $t_0 > 0$, $\widehat{G}(t_0, \theta)$ is an affine linear map applied to $\Psi_{V(t_0)}(\theta)$, so by the chain rule
$$\operatorname{rk}\bigl(D_\theta \Psi_{V(t_0)}(\theta(\beta_0))\bigr) \ge \operatorname{rk}\bigl(D_\theta \widehat{G}(t_0, \theta(\beta_0))\bigr) = 2nd - d^2,$$
and equality holds because $\dim_{\mathbb{R}} T_{\Psi_{V(t_0)}(\theta(\beta_0))} \operatorname{St}(d, n) = 2nd - d^2$. For $L > 2d$, append $L - 2d$ zero masks $D_l = I_n$ and restrict to the first $2d$ planes to obtain the same full-rank minor.

Finally, view $J(V, \theta) \in \mathbb{R}^{2nd \times Ln}$ as the real Jacobian of $\Psi_V(\theta)$ into the ambient space $\mathbb{C}^{n\times d} \cong \mathbb{R}^{2nd}$. Since $\Psi_V(\theta) \in \operatorname{St}(d, n)$, the symmetric positive-semidefinite operator $J(V, \theta) J(V, \theta)^T$ annihilates the $d^2$-dimensional normal space $N_{\Psi_V(\theta)} \operatorname{St}(d, n)$ and leaves the $(2nd - d^2)$-dimensional tangent space $T_{\Psi_V(\theta)} \operatorname{St}(d, n)$ invariant. Thus the coefficient $c_{d^2}(V, \theta)$ of $\lambda^{d^2}$ in the characteristic polynomial $\det(\lambda I_{2nd} - J(V, \theta) J(V, \theta)^T)$ equals $(-1)^{2nd-d^2}\det\bigl(J(V,\theta)J(V,\theta)^T|_{T_{\Psi_V(\theta)}\operatorname{St}(d,n)}\bigr)$, which is globally real-analytic on the connected manifold $U(n) \times \mathbb{T}^{Ln}$, vanishes iff $\operatorname{rk}(D_\theta \Psi_V(\theta)) < 2nd - d^2$, and is nonzero at $(V(t_0), \theta(\beta_0))$. Hence its zero set has product Haar–Lebesgue measure zero. By Fubini's theorem, for Haar-a.e. $V \in U(n)$, $D_\theta \Psi_V(\theta)$ is surjective for Lebesgue-a.e. $\theta \in \mathbb{T}^{Ln}$. $\square$

*(Remark: Theorem 3 proves generic local submersion onto $\operatorname{St}(d, n)$ for $S_{\mathrm{in}} = S_{\mathrm{out}}$ and $L \ge 2d$. For disjoint $S_{\mathrm{in}}, S_{\mathrm{out}}$, full rank $\min(2nd-d^2, L(n-1)+1)$ is verified numerically in Section 3 across all tested Haar draws, including at $L = L^*(n, d) < 2d$.)*

---

### 2.4 Theorem 4 (Open-Set Exact $U(d)$-Universality at Depth $L = O(d)$ Independent of $n$)
There exists a nonempty open set $\mathcal{U}_{n,d} \subset U(n)$ (with respect to the standard operator-norm topology) such that every mixer $V \in \mathcal{U}_{n,d}$ is exact $U(d)$-universal at depth:
1. **Even $d \ge 2$, any $n > d$, $S_{\mathrm{in}} = S_{\mathrm{out}}$:** $L = 126d + 89$.
2. **Odd $d \ge 3$, $S_{\mathrm{in}} = S_{\mathrm{out}}$:**
   - if $n = d + 1$: $V = F_{d+1}$ itself is exact $U(d)$-universal at $L = 2d + 7$, and an open neighborhood $\mathcal{U}_{d+1,d} \ni F_{d+1}$ is exact $U(d)$-universal at $L = 10d + 19$;
   - if $n \ge d + 2$: $L = 126d + 215$.
3. **General $S_{\mathrm{in}} \neq S_{\mathrm{out}}$:** let $m := |S_{\mathrm{in}} \cup S_{\mathrm{out}}| \in \{d+1,\dots,2d\}$.
   - if $m < n$ and there exists an even $d' \in \{m, m+1\}$ with $d' < n$ (note $d' \le 2d$ since $2d$ is even): $L = 126d' + 89 \le 252d + 89$;
   - if $n$ is even and $m \in \{n-1, n\}$ (so $n \le 2d$): an open neighborhood of $F_n$ is exact $U(d)$-universal at $L = 10n + 9 \le 20d + 9$ (and $F_n$ itself at $L = 2n + 5 \le 4d + 5$).
   *(Only the finite-size edge case where $n$ is odd and $n = |S_{\mathrm{in}} \cup S_{\mathrm{out}}| \le 2d - 1$ is not covered by Theorem 4.)*

*Proof.*  
**Part 1 (Even $d \ge 2$, $n > d$, $S_{\mathrm{in}} = S_{\mathrm{out}} = \{1,\dots,d\}$).** Let $F_d$ be the normalized DFT on $\mathbb{C}^d$ (satisfying $F_d^2 = \Pi$ and $F_d^4 = I_d$, $F_d^3 = F_d^\dagger$, where $\Pi_{00}=1$ and $\Pi_{j,d-j}=1$ for $j\ge 1$). For a mask list $m = (m_1, \dots, m_r)$ of vectors in $\mathbb{T}^d$, denote its partial products (left-to-right action) by $A_0 = F_d$ and $A_j = F_d D(m_j) A_{j-1}$ ($j = 1,\dots,r$), so the word implements $A_r = F_d D(m_r) F_d \cdots F_d D(m_1) F_d$. Note that concatenating $w_1, [0], w_2$ multiplies their unitaries: $w_2 \cdot w_1$ (since $F_d I_d F_d$ joins the trailing $F_d$ of $w_1$ and leading $F_d$ of $w_2$ without doubling!).

Consider the one-parameter mixer family $V(t) = e^{itH} V_0$ with $V_0 = F_d \oplus I_{n-d}$ and $H = \begin{pmatrix} 0 & B \\ B^\dagger & 0 \end{pmatrix}$, $B = e_1 \mathbf{1}_{n-d}^T$. For any target $T \in U(d)$, we construct a top-block mask word $\mathcal{B}_T$ of length $s := 14d + 9$ as the concatenation of four blocks:
1. **Rank-$d^2$ prefix $W_0$ (length $8d + 3$):** Using $F_d D(\alpha) F_d^3 = F_d \Lambda F_d^\dagger = A$ (with $\alpha_p = (p+1)^2/d^2$), encode the Theorem 3 top-block word at $\beta = \pi/2$ as $W_0 = [0, 0, \alpha] + \sum_{l=0}^{2d-1} \bigl([m^{(l)}] + [0, 0, \alpha]\bigr)$ where $m^{(d)} = (\pi/2, 0, \dots, 0)$ and $m^{(l)} = 0$ otherwise. Length: $3 + 4(2d) = 8d + 3$. By Theorem 3 Step 1, $W_0$ has full Jacobian rank $d^2$ into $T_{W_0} U(d)$.
2. **Join mask `[0]` (length $1$):** produces $F_d \cdot I_d \cdot F_d$ composition boundary between $W_0$ and the next word.
3. **Target completion word $\mathcal{W}_T$ (length $k := 2d + 5$):** By Girouard & Quesada [5], Eq. (30) (with $K$ from Eq. (7), $\Pi = F_d^2$ from Eq. (23), $H$ from Eq. (17), $G$ from Eq. (27), $E$ from Eq. (29)), for any even $d \ge 2$ every unitary $U \in U(d)$ admits a factorization $U = K^T \Pi [D_{2d+5} F_d D_{2d+4} F_d \cdots F_d D_1] \Pi K$ using $2d + 5$ diagonal phase masks and $2d + 4$ DFT matrices $F_d$. (Check of mask count in Eq. (30): $3$ masks before the product, $4$ masks per factor for $N/2$ factors merging $HC^{(2k)}$, and $2$ masks after merging $\Theta^{(1)}G$, total $2d+5$; $K$ is a permutation matrix and $\Pi$ is a symmetric involution, so $(\Pi K)^{-1} = K^T \Pi$.) Applying Eq. (30) to $U = K^T \Pi \bigl(F_d^\dagger T W_0^\dagger F_d^\dagger\bigr) \Pi K$ yields $D_{2d+5} F_d \cdots F_d D_1 = F_d^\dagger T W_0^\dagger F_d^\dagger$, hence wrapping by $F_d$ on both sides gives $F_d D_{2d+5} F_d \cdots F_d D_1 F_d = T W_0^\dagger$. (Independently, for $d = 2$, Euler $Z$-$X$-$Z$ factorization of $F_2 (T W_0^\dagger) F_2 \in U(2)$ with $F_2 = H_{\mathrm{Had}}$ and $R_x = F_2 R_z F_2$ gives $F_2 D_3 F_2 D_2 F_2 D_1 F_2 = F_2 (D_3 F_2 D_2 F_2 D_1) F_2 = T W_0^\dagger$ with $3$ masks, padded by $6$ zero masks since $F_2^2 = I_2$.) Concatenating blocks 1–3 yields a word implementing $(T W_0^\dagger) W_0 = T$ of length $(8d+3)+1+(2d+5) = 10d+9$.
4. **Cyclic-shift orbit block $\mathcal{X}$ (length $4d$):** Let $\lambda_{0,j} := -2\pi j/d$ ($j = 0,\dots,d-1$). Then $(F_d D(\lambda_0) F_d^3)_{ab} = (F_d D(\lambda_0) F_d^\dagger)_{ab} = \frac{1}{d}\sum_{j=0}^{d-1} \omega^{(a-b+1)j} = \delta_{a, (b-1)\bmod d}$, which is the cyclic shift $X_d$ mapping row $b$ to row $(b-1)\bmod d$. Appending $d$ copies of $[0, 0, 0, \lambda_0]$ multiplies on the left by $X_d^d = I_d$, so the word $\mathcal{B}_T$ still terminates at $T$, has length $s = (10d+9) + 4d = 14d + 9$, and visits all $d$ shifted targets $X_d^r T$ ($r = 0, \dots, d-1$) among its partial products $A_0, \dots, A_s$.

Next define the inverse word of length $3s + 4$:
$$\mathcal{B}_T^{\mathrm{inv}} := \bigl[0, 0, 0, -m_s,\; 0, 0, -m_{s-1},\; \dots,\; 0, 0, -m_1,\; 0, 0, 0\bigr].$$
Starting from $A_s$: `[0,0,0]` sends $A_s \mapsto F_d^3 A_s = F_d^\dagger A_s = D(m_s) A_{s-1}$; `[-m_s]` sends this to $F_d A_{s-1}$; each `[0,0,-m_j]` sends $F_d A_j \mapsto F_d^3 A_j = D(m_j) A_{j-1} \mapsto F_d A_{j-1}$; finally `[0,0,0]` sends $F_d A_0 = F_d^2 \mapsto F_d^5 = F_d = A_0$.

Now form the $5$-block palindromic word
$$\mathcal{M}_T := \mathcal{B}_T + \mathcal{B}_T^{\mathrm{inv}} + \mathcal{B}_T + \mathcal{B}_T^{\mathrm{inv}} + \mathcal{B}_T,$$
of total length $L = 3s + 2(3s+4) = 9s + 8 = 126d + 89$. It ends at $A_L = T$. Group the indices $m \in \{0,\dots,L\}$ into equivalence classes by equality of partial-product matrices $A_m$ (let $s_g$ be the size of class $g$). Because $\mathcal{B}_T$ appears $3$ times and $\mathcal{B}_T^{\mathrm{inv}}$ appears $2$ times:
- every class containing any $A_j$ ($0 \le j \le s$) — in particular, $A_L = T$ and every $X_d^r T$ ($r = 0,\dots,d-1$) — has multiplicity $s_g \ge 3$;
- every remaining class (intermediate states visited only inside $\mathcal{B}_T^{\mathrm{inv}}$) has multiplicity $s_g \ge 2$.

Set the ancilla phases identically across ancilla modes to $\theta_{l,a} = \phi_l$ ($a = d+1,\dots,n$), and define the cumulative phases $\psi_m := \sum_{l=m+1}^L \phi_l$ for $m = 0,\dots,L-1$, with $\psi_L := 0$. (The map $(\phi_1,\dots,\phi_L) \mapsto (\psi_0,\dots,\psi_{L-1})$ is an invertible linear isomorphism on $\mathbb{R}^L$.) Assign to the $s_g$ indices of each equivalence class $g$ the distinct phases $2\pi p / s_g$ ($p = 0,\dots,s_g-1$), then subtract the value assigned to index $m = L$ from all $\psi_m$ so that $\psi_L = 0$. Since $s_g \ge 2$, $\sum_{p=0}^{s_g-1} e^{2\pi i p/s_g} = 0$ for every class, hence
$$\sum_{m=0}^L e^{i\psi_m} A_m = 0 \qquad \text{identically.}$$

Now examine the rescaled map $\widehat{G}_T(t, \theta) := \bigl(\Pi_{T_T U(d)}(P_{\mathrm{out}}^\dagger U_{V(t)}(\theta) P_{\mathrm{in}} - T),\, t^{-1} Q_{\mathrm{out}} U_{V(t)}(\theta) P_{\mathrm{in}}\bigr) \in T_T U(d) \times \mathbb{C}^{(n-d)\times d} \cong \mathbb{R}^{2nd-d^2}$ at $(t, \theta) = (0, \theta_T)$.
1. **Exact zero:** $P_{\mathrm{out}}^\dagger U_{V(0)}(\theta_T) P_{\mathrm{in}} = A_L = T$, and $\left.\partial_t\right|_{t=0} Q_{\mathrm{out}} U_{V(t)}(\theta_T) P_{\mathrm{in}} = i B^\dagger \sum_{m=0}^L e^{i\psi_m} A_m = 0$. Thus $\widehat{G}_T(0, \theta_T) = 0$.
2. **Block lower-triangular full rank $2nd - d^2$:**
   - Top $(1,1)$ block: holding all masks after the prefix $W_0$ fixed multiplies $W_0$ on the left by a fixed unitary $R \in U(d)$ (an isometry of $T_{W_0} U(d) \to T_T U(d)$), so the top block has rank $d^2$.
   - Upper-right $(1,2)$ block: $\partial_{\theta^{\mathrm{anc}}} (P_{\mathrm{out}}^\dagger U_{V(0)}(\theta) P_{\mathrm{in}}) = 0$.
   - Ancilla $(2,2)$ block: varying each $\psi_m^{(a)}$ ($m = 0,\dots,L-1$, holding $\psi_L^{(a)} = 0$ fixed) independently for each ancilla $a \in \{d+1,\dots,n\}$ yields row $a - d$ derivatives $-e^{i\psi_m} e_1^T A_m \in \mathbb{C}^{1\times d}$ (since $B = e_1 \mathbf{1}_{n-d}^T$). For each $r \in \{0,\dots,d-1\}$, the class containing $X_d^r T$ has size $s_g \ge 3$; even after excluding index $m = L$ (if it lies in that class), at least $s_g - 1 \ge 2$ indices remain, including two whose phases differ by $2\pi/s_g \in (0, \pi)$ (since $s_g \ge 3$). Their unit complex exponentials are $\mathbb{R}$-linearly independent, so they span all of $\mathbb{C} \cdot (e_1^T X_d^r T) = \mathbb{C} \cdot (\text{row } (r+1) \text{ of } T)$. Because $T \in U(d)$ is invertible, its $d$ rows form a $\mathbb{C}$-basis of $\mathbb{C}^{1\times d}$, so the real span has dimension $2d$ per ancilla mode, giving total $(2,2)$ rank $2d(n-d)$.

Hence $D_\theta \widehat{G}_T(0, \theta_T)$ has full row rank $d^2 + 2d(n-d) = 2nd - d^2$.

**IFT and compactness (quantifier order):**
1. For each $T \in U(d)$, apply the implicit function theorem (IFT) to $(t, T', \theta) \mapsto \widehat{G}_T(t, \theta) - (\Pi_{T_T U(d)}(T' - T), 0)$ at $(0, T, \theta_T)$ (restricting $\theta$ to a $(2nd-d^2)$-dimensional affine slice where $D_\theta \widehat{G}_T$ is square invertible). This yields $\delta_T > 0$, an open neighborhood $W_T \subset U(d)$ of $T$, and a smooth solution map $\theta_T(t, T')$ for $|t| < \delta_T$ and $T' \in W_T$. Shrinking $\delta_T$ and $W_T$ if needed, ensure both $T'$ and $M_{V(t)}(\theta_T(t,T'))$ lie in the open neighborhood of $T$ in $U(d)$ where the orthogonal projection $\Pi_{T_T U(d)} : U(d) \to T_T U(d)$ is a diffeomorphism (hence injective!). For $0 < |t| < \delta_T$, vanishing of the second component gives $Q_{\mathrm{out}} U_{V(t)}(\theta_T(t,T')) P_{\mathrm{in}} = 0$, hence $M_{V(t)}(\theta_T(t,T')) \in U(d)$, and injectivity of $\Pi_{T_T U(d)}$ then forces $M_{V(t)}(\theta_T(t,T')) = T'$; moreover $D_\theta \widehat{G}_T$ stays full rank $2nd - d^2$ (shrinking $\delta_T, W_T$ if needed).
2. By compactness of $U(d)$, extract a finite subcover $W_{T_1}, \dots, W_{T_M}$ of $U(d)$, and set $t_* := \frac{1}{2}\min_{1\le j\le M} \delta_{T_j} > 0$ and $V_* := V(t_*) \in U(n)$.
3. At this single fixed mixer $V_*$, every target $T' \in U(d)$ lies in some $W_{T_j}$, so $\theta_*(T') := \theta_{T_j}(t_*, T')$ satisfies $\Psi_{V_*}(\theta_*(T')) = P_{\mathrm{out}} T'$ with full Jacobian rank $\operatorname{rk}(D_\theta \Psi_{V_*}(\theta_*(T'))) = 2nd - d^2$.
4. For each $T' \in U(d)$, apply the IFT to $(V, T'', \theta) \mapsto Q_{P_{\mathrm{out}} T'}^T \operatorname{vec}(\Psi_V(\theta) - P_{\mathrm{out}} T'')$ at $(V_*, T', \theta_*(T'))$, where $Q_Y$ is an orthonormal basis of $T_Y \operatorname{St}(d,n)$ (with $Y := P_{\mathrm{out}} T'$). Since the orthogonal projection $\Pi_{T_Y \operatorname{St}(d,n)}|_{\operatorname{St}(d,n)}$ has differential $\mathrm{id}_{T_Y \operatorname{St}(d,n)}$ at $Y$, by the inverse function theorem it is a diffeomorphism (hence injective) on some open neighborhood $\mathcal{W}_Y \subset \operatorname{St}(d,n)$ of $Y$. Shrinking $\mathcal{U}_{T'} \subset U(n)$ (around $V_*$) and $N_{T'} \subset U(d)$ (around $T'$) so that both $\Psi_V(\theta)$ and $P_{\mathrm{out}} T''$ lie in $\mathcal{W}_Y$, vanishing of $Q_Y^T \operatorname{vec}(\Psi_V(\theta) - P_{\mathrm{out}} T'')$ forces $\Psi_V(\theta) = P_{\mathrm{out}} T''$ identically for every $V \in \mathcal{U}_{T'}$ and every $T'' \in N_{T'}$.
5. By compactness of $U(d)$, take a finite subcover $N_{T'_1},\dots,N_{T'_R}$ and define the nonempty open neighborhood $\mathcal{U}_{n,d} := \bigcap_{r=1}^R \mathcal{U}_{T'_r} \ni V_*$ in $U(n)$. Every $V \in \mathcal{U}_{n,d}$ is exact $U(d)$-universal at depth $L = 126d + 89$.

**Part 2 (Odd $d \ge 3$, $S_{\mathrm{in}} = S_{\mathrm{out}}$).**
- If $n = d + 1$ (even), applying [5] Eq. (30) to $K^T \Pi \bigl(F_{d+1}^\dagger (T\oplus 1) F_{d+1}^\dagger\bigr) \Pi K$ realizes every $T \oplus 1 \in U(d+1)$ with $V = F_{d+1}$ at $L = 2(d+1)+5 = 2d+7$. Prepending the rank-$(d+1)^2$ prefix $W_0$ (length $8(d+1)+3 = 8d+11$) plus join `[0]` and applying Eq. (30) to $(T\oplus 1) W_0^\dagger$ gives length $10d+19$, where $\theta \mapsto U_{F_{d+1}}(\theta) \in U(d+1)$ hits $T\oplus 1$ with full rank $(d+1)^2$; composing with the submersion $U(d+1) \to \operatorname{St}(d, d+1)$ gives full rank $d^2 + 2d$ at every $T \in U(d)$, so IFT + compactness yields an open neighborhood of $F_{d+1}$ at $L = 10d+19$.
- If $n \ge d + 2$, apply Part 1 to the even dimension $d' = d + 1 < n$ with target $T \oplus 1 \in U(d+1)$, giving $L = 126(d+1)+89 = 126d+215$.

**Part 3 (General $S_{\mathrm{in}} \neq S_{\mathrm{out}}$).** Let $m = |S_{\mathrm{in}} \cup S_{\mathrm{out}}| \le 2d$.
- If there is an even $d' \in \{m, m+1\}$ with $d' < n$ (always $d' \le 2d$ since $2d$ is even), choose $S \supseteq S_{\mathrm{in}} \cup S_{\mathrm{out}}$ of size $d'$, fix a permutation matrix $P_\pi \in U(d')$ sending $S_{\mathrm{in}}$ to $S_{\mathrm{out}}$, and apply Part 1 on $S$ to $\widetilde{T}(T) := P_\pi(T \oplus I_{d'-d}) \in U(d')$ at depth $L = 126d'+89 \le 252d+89$. At $V_*$, $\theta \mapsto \Psi_{V_*}^{\mathrm{full}}(\theta) \in \operatorname{St}(d', n)$ is surjective onto $T_{P_S \widetilde{T}} \operatorname{St}(d', n)$; restricting to the $d$ columns indexed by $S_{\mathrm{in}}$ is a submersion onto $T_{P_{\mathrm{out}} T} \operatorname{St}(d, n)$, so IFT + compactness yields an open neighborhood of $V_*$ in $U(n)$ exact $U(d)$-universal for $(S_{\mathrm{in}}, S_{\mathrm{out}})$.
- If $n$ is even and $m \in \{n-1, n\}$ (so $n \le 2d$), apply the $F_n$ construction of Part 2 directly to $\widetilde{T}(T) = P_\pi(T \oplus I_{n-d}) \in U(n)$: $F_n$ reaches all $T$ at $L = 2n+5 \le 4d+5$, and an open neighborhood of $F_n$ is exact $U(d)$-universal at $L = 10n+9 \le 20d+9$. $\square$

*Scope caveat.* Theorem 4 establishes an open set of universal mixers at $L = O(d)$ independent of $n$, ruling out any universal $n$-dependent depth lower bound. However, $\mathcal{U}_{n,d}$ sits near the block-diagonal matrix $F_d \oplus I_{n-d}$ (or $F_n$) and has exponentially small Haar measure; it does **not** establish high probability for Haar-random $V$.

---

### 2.5 Theorem 5 (Exact Jacobian Gram Identity, Martingale Pinching Expectation, and Conditional Second-Moment Bound)
Let $X = \Psi_V(\theta) \in \operatorname{St}(d, n)$, and denote the suffix unitaries by $S_l := V D(\theta_L) V \cdots V D(\theta_{l+1}) V \in U(n)$ ($l = 1,\dots,L$, with $S_L = V$). Let $J(\theta)$ be the real Jacobian of $\Psi_V(\theta)$ with respect to the real inner product $\langle Z, W\rangle_{\mathbb{R}} = \operatorname{Re}\operatorname{tr}(Z^\dagger W)$.

1. **Exact Jacobian Gram identity:** For every $Z \in \mathbb{C}^{n\times d}$, defining the Hermitian matrix $H_Z := \frac{i}{2}(Z X^\dagger - X Z^\dagger) \in \operatorname{Herm}_n$,
   $$\langle Z, J(\theta) J(\theta)^T Z \rangle_{\mathbb{R}} = \sum_{l=1}^L \bigl\|\operatorname{diag}(S_l^\dagger H_Z S_l)\bigr\|_2^2 = \sum_{l=1}^L \bigl\|\mathcal{P}_{S_l}(H_Z)\bigr\|_F^2,$$
   where $\mathcal{P}_S(H) := S \operatorname{diag}(S^\dagger H S) S^\dagger$ is the dephasing (pinching) map in basis $S$. Moreover, for every tangent vector $Z = XK + B \in T_X \operatorname{St}(d, n)$ ($K^\dagger = -K$, $X^\dagger B = 0$), $\operatorname{rank}(H_Z) \le 2d$ and
   $$\|H_Z\|_F^2 = \|K\|_F^2 + \tfrac{1}{2}\|B\|_F^2 \in \bigl[\tfrac{1}{2}\|Z\|_F^2,\, \|Z\|_F^2\bigr].$$
2. **Haar pinching mean:** For Haar-random $S \in U(n)$ and any $H \in \operatorname{Herm}_n$,
   $$\mathbb{E}_S[\mathcal{P}_S(H)] = \frac{1}{n+1}\bigl(H + (\operatorname{tr} H) I_n\bigr), \qquad \mathbb{E}_S\bigl[\|\operatorname{diag}(S^\dagger H S)\|_2^2\bigr] = \frac{1}{n+1}\bigl(\|H\|_F^2 + (\operatorname{tr} H)^2\bigr).$$
   In particular, for the global-phase tangent vector $Z = iX$ ($H_Z = -XX^\dagger$, $\|Z\|_F^2 = d$), $\mathbb{E}[\langle Z, JJ^T Z\rangle] = \frac{L}{n+1}(d+1)\|Z\|_F^2$ (scale $\sqrt{d+1}$), while for a pure leakage vector $Z = B$ ($\operatorname{tr} H_Z = 0$, $\|H_Z\|_F^2 = \frac{1}{2}\|Z\|_F^2$), $\mathbb{E}[\langle Z, JJ^T Z\rangle] = \frac{L}{2(n+1)}\|Z\|_F^2$ (scale $1/\sqrt{2}$).
3. **Exact martingale conditional expectation (for any fixed $V \in U(n)$):** Let $\mathcal{F}_l := \sigma(\theta_{l+1},\dots,\theta_L)$, draw $\theta_l \sim \operatorname{Unif}(\mathbb{T}^n)$ independently of $\mathcal{F}_l$, put $M := S_l^\dagger H S_l$, and define the symmetric PSD overlap matrix $(G_V)_{pq} := \sum_{k=1}^n |V_{pk}|^2 |V_{qk}|^2 = \bigl(|V|^2 (|V|^2)^T\bigr)_{pq}$ (where $|V|^2$ has entries $|V_{pk}|^2$). Then $S_{l-1} = S_l D(\theta_l) V$ obeys identically
   $$\mathbb{E}_{\theta_l}\bigl[\mathcal{P}_{S_{l-1}}(H) \mid \mathcal{F}_l\bigr] = S_l\bigl(\operatorname{diag}(G_V \operatorname{diag}(M)) + G_V^{\mathrm{off}} \circ M^{\mathrm{off}}\bigr) S_l^\dagger,$$
   where $A^{\mathrm{off}} := A - \operatorname{diag}(A)$ and $\circ$ is the Hadamard product.
   - For Haar-random $V \in U(n)$, Weingarten integration gives $\mathbb{E}_V[(G_V)_{pq}] = \frac{1+\delta_{pq}}{n+1}$.
   - For the DFT $V = F_n$, $(G_{F_n})_{pq} = 1/n$ identically, so $\mathbb{E}_{\theta_l}[\mathcal{P}_{S_{l-1}}(H) \mid \mathcal{F}_l] = \frac{1}{n}\bigl(H + (\operatorname{tr} H) I_n - \mathcal{P}_{S_l}(H)\bigr)$.
4. **Exact conditional second-moment bound for traceless $H$:** For any fixed $V \in U(n)$ with $\sigma_2(|V|^2) \le C_V/\sqrt{n}$ and $\max_{p\neq q} (n+1)(G_V)_{pq} \le 1 + \varepsilon_V$, and any traceless $H \in \operatorname{Herm}_n$ ($\operatorname{tr} H = 0$),
   $$\mathbb{E}_{\theta_l}\bigl[\|\mathcal{P}_{S_{l-1}}(H)\|_F^2 \mid \mathcal{F}_l\bigr] = \operatorname{diag}(M)^T G_V \operatorname{diag}(M) + \sum_{p\neq q} (G_V)_{pq} |M_{pq}|^2 \le \frac{\max(C_V^2,\, 1+\varepsilon_V)}{n}\|H\|_F^2.$$

*Proof.*  
**(1)** Differentiating $X = S_l D(\theta_l) S_l^\dagger X$ gives $\partial_{\theta_{l,k}} X = i S_l e_k e_k^T S_l^\dagger X$, so
$$\langle Z, \partial_{\theta_{l,k}} X\rangle_{\mathbb{R}} = \operatorname{Re}\bigl(i (S_l^\dagger X Z^\dagger S_l)_{kk}\bigr) = -\bigl(S_l^\dagger H_Z S_l\bigr)_{kk}.$$
Squaring and summing over $k, l$ gives the Gram identity (using $\|\mathcal{P}_S(H)\|_F = \|\operatorname{diag}(S^\dagger H S)\|_2$). For $Z = XK + B$, $H_Z = i X K X^\dagger + \frac{i}{2}(B X^\dagger - X B^\dagger)$; the three terms are mutually Frobenius-orthogonal (as $X^\dagger B = 0, X^\dagger X = I_d$), yielding $\|H_Z\|_F^2 = \|K\|_F^2 + \frac{1}{2}\|B\|_F^2$, and $\operatorname{rank}(H_Z) \le \dim(\operatorname{col}(X) + \operatorname{col}(B)) \le 2d$.  
**(2)** For $s \sim \operatorname{Unif}(S^{2n-1}) \subset \mathbb{C}^n$, unitary invariance implies $\mathbb{E}[(s^\dagger H s) s s^\dagger] = \frac{1}{n(n+1)}(H + (\operatorname{tr} H) I_n)$ (verified by testing $H = I_n$ and traceless rank-$1$ $H$). Summing over the $n$ columns $s_k$ of $S$ yields $\mathbb{E}_S[\mathcal{P}_S(H)]$; taking inner product with $H$ yields the norm formula.  
**(3)** Write $\phi_p = e^{i\theta_{l,p}}$ and expand $S_l^\dagger \mathcal{P}_{S_{l-1}}(H) S_l = \sum_{k=1}^n \sum_{p,q,a,b} \bar{\phi}_p \phi_q \phi_a \bar{\phi}_b \overline{V_{pk}} V_{qk} V_{ak} \overline{V_{bk}} M_{pq} e_a e_b^\dagger$. Under $\mathbb{E}_{\theta_l}$, only $(p=q, a=b)$ and $(p=a\neq q=b)$ survive, yielding $\operatorname{diag}(G_V \operatorname{diag}(M)) + G_V^{\mathrm{off}} \circ M^{\mathrm{off}}$ identically. For Haar $V$, $\mathbb{E}[|V_{p1}|^2 |V_{q1}|^2] = \frac{1+\delta_{pq}}{n(n+1)}$; multiplying by $n$ gives $\frac{1+\delta_{pq}}{n+1}$. Substituting $(G_{F_n})_{pq} = 1/n$ gives $\frac{\operatorname{tr} M}{n} I_n + \frac{1}{n}(M - \operatorname{diag}(M))$.  
**(4)** Taking $\langle M, \cdot\rangle$ of part (3) gives the exact equality since $\|\mathcal{P}_{S_{l-1}}(H)\|_F^2 = \langle H, \mathcal{P}_{S_{l-1}}(H)\rangle$. Because $|V|^2$ is doubly stochastic, $\sigma_1(|V|^2) = 1$ with left and right singular vectors $\mathbf{1}/\sqrt{n}$. Since $\operatorname{tr} H = 0 \implies \mathbf{1}^T \operatorname{diag}(M) = 0$, we obtain $\operatorname{diag}(M)^T G_V \operatorname{diag}(M) = \|(|V|^2)^T \operatorname{diag}(M)\|_2^2 \le \sigma_2(|V|^2)^2 \|\operatorname{diag}(M)\|_2^2 \le \frac{C_V^2}{n}\|\operatorname{diag}(M)\|_2^2$, while $\sum_{p\neq q} (G_V)_{pq} |M_{pq}|^2 \le \frac{1+\varepsilon_V}{n+1} \|M^{\mathrm{off}}\|_F^2 \le \frac{1+\varepsilon_V}{n}\|M^{\mathrm{off}}\|_F^2$. Summing and using $\|\operatorname{diag}(M)\|_2^2 + \|M^{\mathrm{off}}\|_F^2 = \|M\|_F^2 = \|H\|_F^2$ completes the proof. $\square$

---

## 3. Computational Evidence and High-Precision Certificates

All scripts run with single-threaded BLAS (`OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1`) in under 3 minutes total and save full raw outputs to [verify_theorems_results.json](file://verify_theorems_results.json) and [numerical_experiments_results.json](file://numerical_experiments_results.json).

### 3.1 Verification of Theorems 1–5 ([verify_theorems.py](file://verify_theorems.py))
- **Theorem 1:** Verified $L^*(n_{\mathrm{crit}}(d), d) = 2d$ for all $d = 2,\dots,11$ ($n_{\mathrm{crit}} = 3, 6, 11, 18, 27, 38, 51, 66, 83, 102$). For $L = 1$, sampled Haar mixers showed modulus mismatch $\max |\,|V_{r,s_1}| - |(V^\dagger P_{\mathrm{out}} T)_{r,1}|\,| = 0.116, 0.515, 0.361$ at $n = 3, 6, 12$.
- **Theorem 2:** On random perturbations near $I_n$, certified Frobenius lower bounds $\sqrt{d}(\sqrt{2}-(L+1)\|V-I_n\|_{\mathrm{op}})$ matched observed 200-trial minima: `(d=2,n=4,L=4)`: `lb=1.293` vs `obs=1.907` (`op_dist=0.1000`); `(2,8,5)`: `1.293` vs `1.979` (`0.0833`); `(3,6,6)`: `1.584` vs `2.351` (`0.0714`).
- **Theorem 3:** Analytical witness checked for $d = 2,\dots,7$ at $L = 2d$ (all full rank: `top_rk = d^2`, `anc_rk = 2d` at both $\beta = 0$ and $\beta = 0.05$, embedded `V(t)` at $n = d+2, t = 10^{-3}$ achieved full rank `2nd - d^2 = 12, 21, 32, 45, 60, 77`, and pure-$F_d$ prefix $W_0$ of length $8d+3$ achieved rank $d^2$). All 24 generic Haar rank tests (both $S_{\mathrm{in}} = S_{\mathrm{out}}$ and disjoint when $n \ge 2d$) equaled $\min(2nd - d^2, L(n-1)+1)$ exactly.
- **Theorem 4 (5-block palindrome `B, Binv, B, Binv, B`):**

| $d$ | $n$ | $s$ | $L=126d+89$ | `top_err_t0` | `cancel_norm` | `found_X` | `min_mult` | `top_rk` (`smin`) | `leak_rk` (`smin`) | Live $t=10^{-3}$ res (`max_dth`) |
|---:|---:|---:|---:|---:|---:|---:|---:|---|---|---|
| 2 | 4 | 37 | 341 | `4.24e-14` | `5.86e-13` | 2/2 | 4 | 4/4 (8.42) | 4/4 (8.32) | `4.23e-14` (`2.17e-5`) |
| 2 | 6 | 37 | 341 | `4.21e-14` | `5.99e-13` | 2/2 | 4 | 4/4 (9.93) | 4/4 (7.84) | `4.14e-14` (`3.67e-5`) |
| 4 | 6 | 65 | 593 | `1.63e-13` | `2.90e-12` | 4/4 | 2 | 16/16 (5.19) | 8/8 (4.74) | — |
| 6 | 8 | 93 | 845 | `1.47e-12` | `3.68e-11` | 6/6 | 2 | 36/36 (3.60) | 12/12 (4.01) | — |

  For `d=2, n=4`, error scaling in $t$ was `t=1e-5 -> top=2.35e-7, leak=1.00e-10`; `t=1e-4 -> top=2.35e-5, leak=1.00e-7`; `t=1e-3 -> top=2.35e-3, leak=9.98e-5` (and for `d=2, n=6`: `t=1e-5 -> 4.36e-7, 2.03e-10`; `t=1e-4 -> 4.36e-5, 2.03e-7`; `t=1e-3 -> 4.35e-3, 2.02e-4`) — exact $O(t^2)$ top error and $O(t^3)$ leakage error because $H$ is off-diagonal, so $H^2$ is block-diagonal and $H^3$ is off-diagonal. Odd $d=3, n=4$ with $V = F_4$ at $L = 13$ converged to `1.20e-15`. *(Note: in `verify_theorems.py`, the target-completion factor of length $2d+5$ inside $\mathcal{B}_T$ was found via LM for numerical testing, while the theorem invokes [5] Eq. (30); all identities $F^2=\Pi, K^TK=I, \Pi^2=I, |H|=|E|=|G|=1, X^2=I$ and the mask/DFT counts $(2N+5, 2N+4)$ of [5] Eq. (30) were independently verified numerically for $N = 2, 4, 6$.)*
- **Theorem 5:** Exact Gram identity relative errors were `9.05e-16` `(2,6,4)`, `2.58e-16` `(3,8,6)`, `2.56e-15` `(4,12,8)` with $\|H_Z\|_F^2 \in [0.585, 0.646] \subset [1/2, 1]$ and $\operatorname{rk}(H_Z) = 2d$. Conditional expectation matched 30,000 Monte Carlo draws with relative error `0.0140` (`Haar_U6`) and `0.0104` (`DFT_F6`). Scaling of $G_V$ for Haar $V$ (`E = (n+1)G_V - (11^T + I)`):

| $n$ | trials | mean $\sigma_2(|V|^2)\sqrt{n}$ | mean $\|E\|_{\mathrm{op}}$ | mean $\max_{p\neq q}|E_{pq}|$ | mean $(n+1)(G_V)_{pp}$ | mean $(n+1)(G_V)_{p\neq q}$ |
|---:|---:|---:|---:|---:|---:|---:|
| 8 | 20 | 1.597 | 1.955 | 0.660 | 2.066 | 0.991 |
| 16 | 20 | 1.697 | 2.068 | 0.699 | 1.989 | 1.001 |
| 32 | 20 | 1.839 | 2.496 | 0.665 | 2.010 | 1.000 |
| 64 | 20 | 1.916 | 2.732 | 0.557 | 2.001 | 1.000 |
| 128 | 10 | 1.965 | 2.893 | 0.440 | 2.003 | 1.000 |

  Consistent with the Weingarten mean $\frac{1+\delta_{pq}}{n+1}$ and random-matrix edge behavior ($\sigma_2(|V|^2)\sqrt{n} \to 2$, $\|E\|_{\mathrm{op}} \to 3$, off-diagonal max decaying with $n$).

### 3.2 Threshold Sweep, Small-$n$ Failures, and DFT Comparison ([numerical_experiments.py](file://numerical_experiments.py))
- **Exp A (exact threshold sweep, $S_{\mathrm{in}} = S_{\mathrm{out}}$, 12 LM restarts, tol $10^{-10}$):** Across all 21 $(d, n)$ pairs tested — $d=2$, $n\in\{3,4,6,8,12,16,24,32\}$ (5 Haar $V \times 3$ targets); $d=3$, $n\in\{4,5,6,8,12,18,24\}$ (4 $V \times 3$ targets); $d=4$, $n\in\{6,9,10,11,14,18\}$ (3 $V \times 2$ targets) — **every** $L = L^*(n,d) - 1$ yielded **0% success**, and **every** $L = L^*(n,d)$ and $L^*(n,d) + 1$ yielded **100% success** (worst residual $\le 9.5\times 10^{-13}$), including sub-$2d$ thresholds `(d=3, n=4,5, L=5)` and `(d=4, n=6,9,10, L=7)`. Disjoint `S_in, S_out` (`(2,8), (2,16), (3,10), (3,16)`, 6 pairs each) similarly gave `0/6` at $L^*-1$ and `6/6` at $L^*$ and $L^*+1$ (worst residual $\le 7.6\times 10^{-13}$).
  - Median $\sigma_{\min}(J)$ drops noticeably at the exact threshold $L=2d$ (where excess $\mathrm{eff} - \dim_{\mathrm{St}} = (d-1)^2$ stays $O(1)$): for $d=2, L=4$, `smin_med` drops from `0.187` ($n=3$) to `0.00285` ($n=32$); at $L=5$ (excess $n$), it decays much more gently from `0.367` ($n=3$) to `0.0313` ($n=32$).
- **Exp B & F (small-$n$ non-universality evidence at $L = 2d$):** Testing $T = I_2$ at $d = 2$ (80 restarts for $n=3$, 40 restarts for $n \ge 4$): `n=3, L=4` failed `3/40` (`err = 0.553, 0.056, 0.424`); `n=4, L=4` failed `1/40` (`err = 0.714`); `n=5,6,8, L=4` failed `0/25`; all $L=5$ failed `0`. In Exp F (independent 20-draw sweep with 200-restart follow-up), instance `n=3, iv=19` persisted at `err_40 = 0.2851 -> err_200 = 0.2851` (`smin_200 = 1.32e-5`, `max|V| = 0.950`, `min|V| = 0.150`), showing persistent empirical obstruction near strongly non-flat mixers at tight excess parameter count — though not an analytical certificate comparable to [2] Eq. (6).
- **Exp G (DFT mixer $F_n$ on Haar-random $T$, 5 targets, 15 restarts):** For $d = 2$ ($n = 4, 6, 8, 12$), `L=3` gave `0/5` (`max_err = 0.059..0.229`), while `L=4` and `L=5` gave `5/5` (`max_err <= 8.6e-13`). For $d = 3$ ($n = 8, 12$), `L=5` gave `0/5`, while `L=6, 7` gave `5/5`. At `(d=3, n=6, L=5)` ($L^* = 6$, $\mathrm{eff} = 26 < 27$), $F_6$ hit `3/5` Haar targets (`max_err = 6.2e-3`), illustrating the caveat after Theorem 1(a): a codimension-$1$ image in $\operatorname{St}(3, 6)$ (measure zero in $\operatorname{St}(3,6)$) can still intersect the $9$-dimensional submanifold $P_{\mathrm{out}} U(3)$ for a special symmetric mixer like $F_6$.

### 3.3 High-Precision `mpmath` Newton–Kantorovich Certificates (Exp C)
For $g(\theta) := Q_Y^T \operatorname{vec}(\Psi_V(\theta) - Y) \in \mathbb{R}^{2nd-d^2}$ (where $Q_Y$ is an orthonormal basis of $T_Y \operatorname{St}(d, n)$), restricting $g$ to the affine subspace $\theta = \theta_0 + Q_0 \alpha$ with $Q_0 := J_g(\theta_0)^T (J_g(\theta_0) J_g(\theta_0)^T)^{-1/2}$ ($\|Q_0\|_{\mathrm{op}} = 1$) gives a square map $f(\alpha) = g(\theta_0 + Q_0 \alpha)$ with $Df(0) = G^{1/2}$ ($G = J_g J_g^T$). From an approximate inverse $G_{\mathrm{inv}}$ with $R = I - G G_{\mathrm{inv}}$ and $\|R\|_F < 1$, we have $\|G^{-1}\|_{\mathrm{op}} \le \|G_{\mathrm{inv}}\|_F / (1 - \|R\|_F)$, so $\sigma_{\min}(J_g) \ge \sigma_{\mathrm{lb}} := \bigl(\|G_{\mathrm{inv}}\|_F / (1 - \|R\|_F)\bigr)^{-1/2}$. Using exact operator-norm bounds $\|D\Psi_V\|_{\mathrm{op}} \le \sqrt{Ld}$ and $\|D^2 g\|_{\mathrm{op}} \le \|D^2 \Psi_V\|_{\mathrm{op}} \le L\sqrt{d} =: \beta$ (derived by expanding $\partial_{\theta_{l_1}}\partial_{\theta_{l_2}} \Psi_V$ and applying Cauchy–Schwarz across layers), the Newton–Kantorovich parameter is $h := \beta \eta_{\mathrm{ub}} / \sigma_{\mathrm{lb}}$ with $\eta_{\mathrm{ub}} := \|g(\theta_0)\|_2 / \sigma_{\mathrm{lb}}$. When $h < 1/2$, there exists a unique zero $\theta^*$ of $g$ within radius $r^* := 2\eta_{\mathrm{ub}}$; if $\|\Psi_V(\theta_0) - Y\|_F + \sqrt{Ld}\, r^* < 2$, then $\Psi_V(\theta^*) = Y$ identically (by injectivity of $\Pi_{T_Y \operatorname{St}(d,n)}$ on $\|X - Y\|_{\mathrm{op}} < 2$).

| $(d, n, L)$ | $\dim_{\mathrm{St}}$ | `V_unit_err` / `T_unit_err` | `G_inv_R_F` | `res_F_mp` | $\sigma_{\mathrm{lb}}$ | $\beta = L\sqrt{d}$ | $h$ | $r^*$ | max $\|X-Y\|_F$ in ball |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| (2, 4, 4) | 12 | `2.7e-47` / `3.1e-47` | `7.34e-48` | `3.27e-46` | 0.0777 | 5.657 | `2.53e-43` | `6.96e-45` | `2.00e-44` |
| (2, 8, 4) | 28 | `8.8e-47` / `2.9e-48` | `1.61e-46` | `5.61e-46` | 0.0193 | 5.657 | `8.43e-42` | `5.74e-44` | `1.63e-43` |
| (2, 12, 4) | 44 | `8.8e-47` / `8.8e-47` | `1.24e-46` | `5.82e-46` | 0.0171 | 5.657 | `1.10e-41` | `6.62e-44` | `1.88e-43` |
| (2, 12, 5) | 44 | `3.4e-47` / `2.7e-47` | `2.13e-47` | `7.32e-46` | 0.0437 | 7.071 | `2.59e-42` | `3.20e-44` | `1.02e-43` |
| (3, 5, 5) | 21 | `8.8e-47` / `4.0e-47` | `1.27e-46` | `7.49e-46` | 0.0241 | 8.660 | `1.09e-41` | `6.07e-44` | `2.36e-43` |
| (3, 6, 6) | 27 | `3.1e-47` / `3.8e-47` | `1.98e-47` | `5.95e-46` | 0.0728 | 10.392 | `1.10e-42` | `1.55e-44` | `6.62e-44` |
| (3, 8, 6) | 39 | `3.2e-47` / `4.5e-47` | `4.50e-47` | `9.17e-46` | 0.0407 | 10.392 | `5.18e-42` | `4.05e-44` | `1.73e-43` |
| (3, 8, 7) | 39 | `3.1e-47` / `1.2e-47` | `7.16e-48` | `9.39e-46` | 0.1073 | 12.124 | `9.45e-43` | `1.67e-44` | `7.76e-44` |
| (4, 10, 7) | 64 | `8.8e-47` / `8.8e-47` | `9.63e-46` | `9.90e-46` | 0.0112 | 14.000 | `1.07e-40` | `1.71e-43` | `9.08e-43` |

*(Arithmetic caveat: these certificates use 45-digit `mpmath` floating-point arithmetic, not rigorous interval arithmetic, certifying exact zeros for the polar-projected unitaries $(V_{\mathrm{mp}}, T_{\mathrm{mp}})$ with $>40$ orders of magnitude margin below $h < 1/2$.)*

### 3.4 Random-Phase Jacobian Spectrum (Exp D) and Pinching Iteration (Exp E)
**Exp D** (median singular values of $J(\theta)$ scaled by $\sqrt{n/L}$ at uniform random $\theta$):
- At $L = 16d$, $\sigma_{\min}\sqrt{n/L}$ stays essentially flat across both $d$ and $n$:
  - $d=2$: `0.465` ($n=8$), `0.446` ($n=12$), `0.454` ($n=16$), `0.449` ($n=24$), `0.448` ($n=32$), `0.447` ($n=48$); `smax_scaled`: `1.627 -> 1.717` (vs Theorem 5(2) limit $\sqrt{3} = 1.732$).
  - $d=3$: `0.473` ($n=8$), `0.469` ($n=12$), `0.463` ($n=16$), `0.455` ($n=24$), `0.455` ($n=32$); `smax_scaled`: `1.884 -> 1.970` (vs $\sqrt{4} = 2.000$).
  - $d=4$: `0.492` ($n=8$), `0.468` ($n=12$), `0.473` ($n=16$), `0.466` ($n=24$); `smax_scaled`: `2.111 -> 2.189` (vs $\sqrt{5} = 2.236$).
- At $L = 2d+1$, $\sigma_{\min}\sqrt{n/L}$ stays well separated from $0$ (`0.074..0.111` for $d=2$, `0.057..0.096` for $d=3$, `0.049..0.131` for $d=4$ up to $n=48$).
- At $L = 2d$, $\sigma_{\min}\sqrt{n/L}$ decays toward $0$ as $n$ grows (`0.023 -> 0.0048` for $d=2$, `0.052 -> 0.0089` for $d=3$, `0.090 -> 0.0107` for $d=4$ as $n$ goes $8 \to 48$), reflecting the aspect ratio $\dim_{\mathrm{St}} / (L(n-1)+1) \to 1$.

**Exp E** tests the explicit Jacobian-free pinching iteration motivated by Theorem 5: given $E = Y - X$, form $A = X^\dagger E$, $K = \frac{1}{2}(A - A^\dagger)$, $B = E - XA$, $H = -i(XKX^\dagger + BX^\dagger - XB^\dagger)$ (so $iHX = E$ on $T_X \operatorname{St}(d, n)$), $H_0 = H - \frac{\operatorname{tr} H}{n} I_n$, and update
$$u_l = \gamma \left(\frac{n+1}{L}\operatorname{diag}(S_l^\dagger H_0 S_l) + \frac{\operatorname{tr} H}{nL}\mathbf{1}\right) \qquad (\gamma = 0.8,\; 35 \text{ iterations}).$$

| Mixer | $d$ | $n$ | $C = L/d$ | $L$ | `err0` | `err1` | `err_end` (35 it) | `u0_inf` | `dth_inf` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Haar | 2 | 16 | 8 | 16 | 2.07 | 1.39 | `5.26e-05` | 0.340 | 0.775 |
| Haar | 2 | 16 | 16 | 32 | 1.80 | 1.03 | `8.54e-08` | 0.171 | 0.333 |
| Haar | 2 | 16 | 32 | 64 | 2.11 | 1.42 | `2.70e-10` | 0.075 | 0.197 |
| Haar | 2 | 32 | 16 | 32 | 1.93 | 1.06 | `2.81e-07` | 0.224 | 0.362 |
| Haar | 2 | 64 | 16 | 32 | 1.94 | 1.07 | `2.58e-07` | 0.213 | 0.405 |
| Haar | 2 | 128 | 16 | 32 | 1.98 | 1.09 | `3.80e-07` | 0.262 | 0.456 |
| DFT | 2 | 64 | 16 | 32 | 2.00 | 1.16 | `1.33e-07` | 0.252 | 0.465 |
| DFT | 2 | 128 | 16 | 32 | 2.04 | 1.19 | `2.20e-07` | 0.243 | 0.445 |
| DFT | 2 | 256 | 16 | 32 | 1.97 | 1.08 | `2.03e-07` | 0.280 | 0.521 |
| Haar | 3 | 24 | 16 | 48 | 2.54 | 1.62 | `1.66e-07` | 0.149 | 0.339 |
| Haar | 4 | 24 | 16 | 64 | 2.88 | 1.85 | `1.72e-07` | 0.117 | 0.278 |
| Haar | 6 | 24 | 16 | 96 | 3.51 | 2.28 | `7.00e-08` | 0.086 | 0.199 |
| Haar | 8 | 32 | 16 | 128 | 3.89 | 2.35 | `1.01e-07` | 0.088 | 0.174 |
| Haar | 8 | 32 | 24 | 192 | 3.89 | 2.35 | `1.41e-09` | 0.059 | 0.128 |
| Haar | 10 | 40 | 20 | 200 | 4.44 | 2.75 | `6.86e-09` | 0.066 | 0.148 |

Every single run converges from a random phase initialization with $O(1)$ max phase shift `dth_inf`, even up to $n = 256$ (DFT) and $(d, n, L) = (10, 40, 200)$ (Haar), strongly suggesting that $L = Cd$ with a moderate universal constant $C$ suffices with high probability.

---

## 4. Limiting Cases and Exact Remaining Gap

- **$d = n$ (full-space universality):** Lemma 1 gives $L^*(n, n) = n + 1$. Álvarez-Vizoso & Barral [2] prove that $M = 5$ fails in an open neighborhood of $F_4$ (Eqs. (6)–(7)) and that $M = 7$ is universal for $F_4$, and note that independent Haar mixers fail a.e. at $M = N + 1$ (consistent with Theorem 1(b)).
- **$n \gg d$ (asymptotic subspace regime):** $L^*(n, d) = 2d$ for all $n \ge (d-1)^2 + 2$. Theorem 3 proves generic full rank $2nd-d^2$ at all $L \ge 2d$, Theorem 4 proves an open set of universal mixers at $L = 126d+89$ (even $d$) / $126d+215$ (odd $d$) independent of $n$, and Exp D–E show dimension-free Jacobian conditioning and pinching convergence at $L = 16d$.
- **$L = 1$:** Haar-a.e. $V$ fails to reach any fixed $T \in U(d)$ (Theorem 1(c)).
- **$V = I_n$:** Fails for all $L$ and all $d \ge 2$ (Theorem 2).
- **$V = F_n$:** Reaches all $U(d)$ for even $n \le 2d$ at $L = 2n+5$ (Theorem 4(3)), and empirically reaches Haar $T \in U(d)$ at $L = 2d$ for $d=2,3$ and even $3/5$ at $d=3, n=6, L=5$ (Exp G).

**What remains open (`still_open`):** Proving that for a single Haar-random mixer $V \sim \operatorname{Haar}(U(n))$,
$$\lim_{n \to \infty} \mathbb{P}_{V \sim \operatorname{Haar}(U(n))}\bigl(V \text{ is exact } U(d)\text{-universal at depth } L = Cd\bigr) = 1$$
for some absolute constant $C$ (and, even more sharply, at $L = 2d$ or $2d + 1$). Two natural proof obstacles emerged:
1. A fixed-point / Newton–Kantorovich proof along Theorem 5's pinching iteration requires controlling $\sup_{\theta \in B(\theta^{(0)}, r)} \|\bar{\mathcal{T}}_\theta(H) - H\|_F$ uniformly over the *entire* ball $B(\theta^{(0)}, r)$ (not only at $\theta^{(0)}$) and over all rank-$\le 2d$ Hermitian $H$, where $\ell_2$-ball perturbations lose $\sqrt{d}$ or $\log n$ factors in naive operator-norm bounds and $\delta$-nets carry entropy $\sim Ln\log L$.
2. A repeated-$V$ measure-zero proof for $2 \le L < L^*(n, d)$ (extending Theorem 1(c)) requires ruling out positive-measure families of mixers $V$ hitting $P_{\mathrm{out}} T$ solely on the critical locus $\{\operatorname{rk}(D_V F) < 2nd - d^2\}$.

---

## 5. Reproduction Commands

From ``:
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  <path> submission/PC-014604/verify_theorems.py

OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  <path> submission/PC-014604/numerical_experiments.py
```
Outputs are written to `submission/PC-014604/verify_theorems_results.json` and `submission/PC-014604/numerical_experiments_results.json` (runtime $\sim 2\text{ min}$ for `numerical_experiments.py`, $< 15\text{ s}$ for `verify_theorems.py`).

---

## 6. References (All Verified Directly)

Full text opened and inspected:
1. S. Goel, S. Leedumrongwatthanakun, N. Herrera Valencia, W. McCutcheon, A. Tavakoli, C. Conti, et al., *"Inverse-design of high-dimensional quantum optical circuits in a complex medium,"* Nature Physics **20**, 232–239 (2024), [arXiv:2204.00578v2](https://arxiv.org/abs/2204.00578) (Sec. III, IV, App. S.7 Eq. (S.7.4), end of App. S.7 explicitly leaving random-unitary universality open).
2. J. Álvarez-Vizoso and D. Barral, *"Universality of Layered Programmable Decompositions by Fourier Absorption,"* [arXiv:2510.19397v3](https://arxiv.org/abs/2510.19397) (v3 revised 3 Nov 2026; Introduction, Eqs. (5)–(7), End Matter: $M=5$ open-neighborhood obstruction $\sum_j \|\widetilde{V}_j - F_4\|_F < 1/4$, $M=7$ universality for $F_4$, and independent Haar mixers failing a.e. at $M = N+1$).
3. M. Markowitz, M.-A. Miri, A. Ovchinnikov, and K. Zelaya, *"Universality of Photonic Interlacing Architectures for Learning Discrete Linear Unitaries,"* [arXiv:2506.08454v2](https://arxiv.org/abs/2506.08454) (finite-depth full-$U(N)$ universality via $1$-parameter tunable lattice Hamiltonian propagators).
4. K. Zelaya, M. Markowitz, and M.-A. Miri, *"The Goldilocks Principle of Learning Unitaries by Interlacing Fixed Operators with Programmable Phase Shifters on a Photonic Chip,"* Scientific Reports **14**, 10950 (2024), [arXiv:2403.10469](https://arxiv.org/abs/2403.10469) (density criterion and numerical full-$U(N)$ synthesis near $M = N+1$).
5. V. Girouard and N. Quesada, *"Near-optimal decomposition of unitary matrices using phase masks and the discrete Fourier transform,"* J. Opt. Soc. Am. B **43**(3), A66–A73 (2026), [arXiv:2508.20010v2](https://arxiv.org/abs/2508.20010) (Eqs. (7), (17), (23), (26)–(30): constructive $2N+5$-mask, $2N+4$-DFT factorization of even-$N$ unitaries using only $F_N$, plus remark on embedding odd dimensions into $N+1$).

Abstracts only inspected (checked for novelty; none solves `still_open`):
6. P. A. Ameen Yasir and P. van Loock, *"Compactifying linear optical unitaries using multiport beamsplitters,"* Phys. Rev. A **113**, 013528 (2026), [arXiv:2505.11371v3](https://arxiv.org/abs/2505.11371).
7. M. Sureka, I. Ozer, W. He, M. R. Grace, C. Cui, and S. Guha, *"Programmable pixel-mode linear interferometers using multi-plane light conversion,"* [arXiv:2603.15836v2](https://arxiv.org/abs/2603.15836) (2026).
8. P. V. Parellada, *"Riemannian optimization for linear optical problems,"* [arXiv:2609.07890v2](https://arxiv.org/abs/2609.07890) (2026).
9. I. V. Kondratyev, K. N. Urusova, A. S. Argenchiev, S. A. Zhuravitskii, N. N. Skryabin, et al., *"Universal Broadband Linear Optical Transformations by an Interlaced Structured Integrated Photonic Processor,"* [arXiv:2609.08552](https://arxiv.org/abs/2609.08552) (2026).
