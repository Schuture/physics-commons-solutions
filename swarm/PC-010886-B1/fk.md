# FK estimates for the susceptibility proof

**Proved.** Everything in this file is for finite zero-field ferromagnetic Ising graphs $F$, with arbitrary nonnegative edge strengths and no assumption about criticality. Write $\phi_F$ for the free FK measure with cluster weight two. Denote its cluster at $i$ by $C_i$, and write $i\leftrightarrow P$ for $C_i\cap P\ne\varnothing$. The notation $G_F$ denotes a spin correlation. Define
\[
 m_F(y\mid P)=\langle\sigma_y\mid \sigma_P=+\rangle,\qquad
 T_F(i,j;P)=\langle \sigma_i\sigma_j\mid\sigma_P=+\rangle-G_F(i,j).
\]
Conditioning on $+$ means fixing every spin of that set to $+1$. Sites absent from a graph have zero rows and no connections. Put $b=\max_i\sum_a G_F(i,a)$.

To recall the basic facts, expand each edge factor as
$e^{-K_e}(1+(e^{2K_e}-1)1_{\sigma_i=\sigma_j})$. The resulting weight of a set of open edges is proportional to the product of the selected $e^{2K_e}-1$ times $2^{\#\text{components}}$. Conditionally, cluster signs are independent and fair. Thus $\phi_F(i\leftrightarrow a)=G_F(i,a)$. Given $C_i=C$, the exterior has free law $\phi_{F-C}$ by factorization on the vacant cut. Fixing $P$ plus wires all its vertices into one, since exactly the clusters touching $P$ lose their independent signs. The open probability of an edge given the rest has odds $e^{2K_e}-1$ when its ends already connect, half of that otherwise. These odds increase under extra connections, wiring and increased couplings. A coupled random-scan single-edge heat bath therefore gives stochastic comparison. On graphs with isolated zero couplings simply discard the absent edges. In particular,
\[
\begin{split}
 \phi_F(i\leftrightarrow P)&\le m_F(i\mid P),\\
 \phi_F(i\leftrightarrow P,\ j\leftrightarrow P,\ C_i\ne C_j)
 &\le T_F(i,j;P)\le m_F(i\mid P)m_F(j\mid P).
\end{split} \tag{K1}
\]
For the lower bound first merge the clusters touching $P$ in the unmodified sample and then use the comparison. For the upper bound use signed-field domination of the truncated covariance [Ding–Song–Sun (DSS), Corollary 1.3](https://arxiv.org/pdf/2107.09243), letting fields tend to infinity. For two hitting events required to occur in distinct clusters, expose the first cluster and use deletion monotonicity for the second. In particular for two sets $P,S$,
\[
 \phi_F(i\leftrightarrow P,\ j\leftrightarrow S,\ C_i\ne C_j)
  =\mathbb E_F[1_{\{i\leftrightarrow P\}}\phi_{F-C_i}(j\leftrightarrow S)]
  \le \phi_F(i\leftrightarrow P)\phi_F(j\leftrightarrow S).
 \tag{K2}
\]

## K1. Three points with one set, and summation

We use [Li, Mei and Xia (LMX), Theorem 1.4, (1.3)](https://arxiv.org/pdf/2612.27027v2),
\[
 \phi_F(i\leftrightarrow a,\,i\leftrightarrow P)
 \le 2\sqrt{G_F(i,a)\,\phi_F(i\leftrightarrow P)\,\phi_F(a\leftrightarrow P)} .
 \tag{K3}
\]
Here is a proof following their cluster exploration. For a singleton target start growing its cluster, wiring the reached part, testing only edges incident to that part. Put $U,V$ equal to the indicators of reaching $i,a$ from it. At any stage the conditional covariance of these indicators is at most $g=G_F(i,a)$, even if one untested edge incident to the reached set has variable strength. Indeed the joint event implies connection of $i,a$. Give the wired part sign plus. The difference between the conditional pair and the product of the two means is a truncated spin covariance. Apply DSS and then Griffiths on the complement. If one mark is already reached the covariance is zero.

Write $x,y$ for the conditional probabilities of $U,V$. For any $\lambda\in(0,1]$ with $x\le\lambda$ the conditional joint probability is at most $\lambda y+gx/\lambda$. This is immediate at equality by the covariance bound and at a terminal state. For the induction with $x<\lambda$, vary the probability of the next edge being open, keeping its two conditional laws. All probabilities are affine in this mixing parameter, which is realized by varying the edge strength. At the closed end $x$ is no larger, by the comparison of the two conditional laws. At the greatest parameter with $x\le\lambda$, either there is equality or one can apply induction at the open end. Interpolation proves the assertion. At the initial stage $xy\le g$ and $xg\le y$ by Griffiths. Take $\lambda=\sqrt{gx/y}$, with zero cases immediate. This proves (K3) for a vertex. For a set, order its vertices, explore the entire cluster of the next remaining vertex and delete that cluster, repeating until the set is exhausted. For each step use the singleton result with the remaining pair bounded by $g$. Sum the bounds in expectation and apply Cauchy–Schwarz. The sums of the two expected conditional hit probabilities are the two hit probabilities in (K3), since a mark can be removed just once.

In the applications $J$ can be *any* vertex-deleted subgraph of $F$. For a set $I$ of allowed endpoints put $q_i=1_{i\in I}\phi_J(i\leftrightarrow S)$. For nonnegative numbers $w_i$,
\[
 \sum_{i,a\in I} w_i\phi_J(i\leftrightarrow a,\,i\leftrightarrow S)
 \ \le\ 2\left(b\sum_{i\in I}w_i^2\right)^{1/2}\sum_{u\in I} q_u . \tag{K4}
\]
Apply (K3) and Cauchy–Schwarz on **both** endpoints with factors $w_i\sqrt{G_F(i,a)}$ and $\sqrt{q_i q_a}$. This puts the first power of the remaining hit sum on the right, which is important when a second cluster is integrated. Restrictions on the two marks other than membership of $I$ can be dropped in an upper bound.

## K2. A cut which retains the deleted graph

Suppose $C$ contains $i$, excludes $y$ and lies on the opposite side from $y$ of a separating vertex set $S$ disjoint from $C\cup\{y\}$. Cover $S$ by patches $P_j$ disjoint from $C\cup\{y\}$. Then
\[
 G_F(i,y)\le\sum_j \phi_F(i\leftrightarrow P_j)\,m_{F-C}(y\mid P_j).
 \tag{K5}
\]
Compare the laws given spin $+$ and $-$ at $i$ by using the same independent FK sample and changing just its cluster sign at $i$. The conditional expectation of the spin at $y$ given the spins on $S$ is a function of those spins alone in the component on its side of the separator. Its values are unchanged when computed on $F-C$. The expectation difference in this coupling is $2G_F(i,y)$. Partition $S$ into pieces subordinate to the cover and change the assignments piece by piece. A piece changes only if the independent cluster visits it. For fixed other assignments its range is bounded by the difference between its all-plus and all-minus values, by spin monotonicity (couple single-spin updates, whose probabilities increase in each neighbour). By [DSS Theorem 1.1, (1.3)](https://arxiv.org/pdf/2107.09243) with the other pins held common, this difference is at most twice the mean obtained on $F-C$ by pinning just that piece plus. The piece is contained in $P_j$. Sum and divide by two. This argument adapts [Goel, disordered paper §6.2, (6.5)](https://hexagonmath.org/pdf/2612.03280v1). The set $C$ is deterministic for the comparison and may be chosen by a different, first FK sample.

## K3. Free hitting near an intact cube

Suppose $P=Q_s(z)$ is a cube of a three-dimensional lattice in $J$, $y$ is outside, and uniformly for $u\in P$,
\[
 G_J(y,u)\asymp h=G_J(y,z),\qquad
 m_J(y\mid P)\le C h/\sqrt{A},\qquad
 |P|^{-2}\sum_{u,v\in P}G_J(u,v)\le C A.
\]
In our use, the first two estimates will follow from a theorem on a larger **intact** critical cube. Then
\[
 m_J(y\mid P)\le C'\phi_J(y\leftrightarrow P). \tag{K6}
\]
For the fraction of $P$ in the cluster of $y$, the mean is at least $ch$. Its second moment is at most $C h\sqrt A$, by (K3) for $u,v$ with singleton target $y$ and by Cauchy–Schwarz on the average of $\sqrt{G_J(u,v)}$. Now apply Cauchy–Schwarz to the fraction times the hit indicator. The case $h=0$ is immediate.

**Computer-assisted (certified, finite examples only).** The [integer and rational checks](tests/fk.py) and [output](tests/fk.txt) include deletion in both orders, the two-cluster bounds, (K3)–(K5), and the second moment step. The largest squared ratio for (K3) in the tested ladder exceeds one, so dropping its factor two entirely would be invalid. This conclusion concerns the inequality for general graphs.

