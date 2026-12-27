# 17. A compensated resolvent expansion

**Proved.** Continue the proof of (16.2). We first work on an open set of $\zeta$ with $|\operatorname{Re}\zeta|<1$ and $h=\operatorname{Im}\zeta$ large, say $h_0<h<2h_0$, $h_0$ a sufficiently large fixed constant. Write
$$
          z=E_*+\Gamma\zeta,\qquad \eta=h\Gamma,\qquad
          \delta=\eta/\kappa^2=h\kappa^{d+4}.
$$
Constants below used to choose $h_0$ stay bounded as $h_0$ increases, for all sufficiently small $\kappa$ depending on $h_0$. Frequency variables on the low support are $q=\kappa u$ with $|u|\le3$.

## 17.1 A deterministic multiplier chosen for exact cancellations

Introduce a bounded scalar correction $\Sigma(q)=\Gamma S(q/\kappa)$ supported on $|q|\le3\kappa$. Define a diagonal resolvent $R=r(D+p)$ by
$$
        r(q)=(|q|^2-m^2 z-\mu(q,z)-\Sigma(q))^{-1}.
$$
We choose $\Sigma$ to solve
$$
     \Sigma(q)=t^2 \chi(q/\kappa)^2
           \int \chi(q'/\kappa)^2\,\mathcal H(q,q';z)\, r(q')
                                     \frac{dq'}{(2\pi)^d}.
 \tag{17.1}
$$
This is an auxiliary choice of the free multiplier in the expansion. We prove below that the discarded terms are small at the claimed scale.

Upon setting $q'=\kappa v$ and dividing by $\Gamma$, the right side becomes
$$
 \chi(u)^2\int
 \frac{\chi(v)^2\mathcal H(\kappa u,\kappa v;z)}
      {|v|^2-m^2 z/\kappa^2-\mu(\kappa v,z)/\kappa^2-(\Gamma/\kappa^2)S(v)}
 \,\frac{dv}{(2\pi)^d}.
 \tag{17.2}
$$
On a fixed ball $\|S\|_\infty\le C_0$ with $h$ sufficiently large relative to $C_0$, the denominator has imaginary part $\le-c\delta$. In fact $\operatorname{Im}\mu=O(\kappa^2\eta)$ by the symmetry and analytic bounds, also in fixed scaled derivatives. For $S=0$ the real part and its first two derivatives are $O(\kappa^2)$ perturbations of those of $|v|^2-1$, by (16.7) and (16.11). Thus in the annulus $1/2\le |v|\le 3/2$ the real part for $S=0$ can be used as the radial variable, with bounded inverse derivative. Elsewhere on the support it is separated from zero. For general bounded $S$ the change in real part is $O(\delta C_0/h)$. Consequently the absolute values of the denominators are bounded below by a fixed multiple of $\delta$ plus the absolute real part for $S=0$. In particular the integral of the squared inverse is at most $C/\delta$, also along every fixed radial direction with radial measure $dr$ on $[0,3]$.

At $S=0$ the complex integral in (17.2) has a bound independent of $h_0,\kappa$, including every fixed number of derivatives in $u$. To see this, use the real radial variable just described near the sphere, denoted $s$. The numerator including the Jacobian is uniformly smooth. The denominator becomes $s-i\delta\,a(s)$ with $a$ bounded above and below by positive constants and of uniformly bounded derivative. Replacing $a(s)$ by $a(0)$ costs at most $C\delta\int_{-1}^1 |s|/(s^2+\delta^2)\,ds=o(1)$ locally. Subtract the numerator at zero on a symmetric subinterval. The remainder is absolutely integrable with a uniform bound, and the constant part has bounded integral with limit $i\pi$ times that numerator. Away from the zero ordinary bounds suffice. The integral of absolute values without this subtraction is allowed to grow logarithmically.

The map (17.2) is Lipschitz on that ball in sup norm with constant $C/h$ by the squared inverse bound and Cauchy–Schwarz. The difference estimate also holds for derivatives of the **output** in $u$, with constants depending on the order, since they act only on the numerator and exterior cutoff. Choose $C_0$ greater than twice the bound at zero, then $h_0$ large. We obtain a solution by contraction, smooth to every fixed order with uniform bounds. Applying the radial proof again with this $S$, using its derivative bounds for the new radial variable, proves
$$
 S(u)\longrightarrow \chi(u)^2(b_*+i c_*),\qquad
 \Gamma r(p)\longrightarrow-\frac{1}{m^2\zeta+i c_*}.
 \tag{17.3}
$$
Indeed the real parts of the scaled denominators still converge in $C^2$ to $|v|^2-1$ and the scaled negative imaginary parts divided by $\delta$ stay positive with bounded derivatives. The numerator converges by (16.9). For the second assertion expand the scalar denominator at $E_0$ in (16.11) and use $\partial_z\mu=O(\kappa^2)$. All these estimates use only a fixed large $h_0$ before sending $\kappa$ to zero.

## 17.2 Recurrence and the bounds to be proved

Let $W$ be the centered operator in (16.8). Use $\Sigma$ also for its multiplier at $D+p$. Define vectors in the stationary space by
$$
     v_{-1}=0,\quad v_0=1,\qquad
            v_{j+1}=R W v_j - R\Sigma v_{j-1}.
 \tag{17.4}
$$
We will prove the following estimates for any fixed $A_1>0$ and $1\le j\le A_1|\log\kappa|$, writing $\mathscr L=1+|\log\kappa|$:
$$
 \begin{split}
       \|v_j\|^2 &\le \mathscr L^{C}(C_1/h)^j,\\
       |\langle1,v_j\rangle| &\le \kappa^{c_1}\mathscr L^C(C_1/h)^{j/2}
 \end{split}
 \tag{17.5}
$$
for some $c_1>0$. The base $C_1$ can be fixed independently of large $h_0$ and $A_1$, allowing the smallness threshold for $\kappa$ to depend on both.

To see why this suffices put $P_N=r(p)\sum_{j=0}^N v_j$. Telescoping (17.4) gives
$$
       (A-U)P_N
       =1+r(p)\big[-W v_N+\Sigma(v_N+v_{N-1})\big].
 \tag{17.6}
$$
Choose $h_0>4 C_1$ also meeting the bounds in Section 17.1, then $A_1$ large and $N=\lfloor A_1|\log\kappa|\rfloor$. The right side is $1+o(1)$ in norm because $|r(p)|\le C/\eta$, $\|W\|\le Ct$, $\|\Sigma\|\le C\Gamma$, and $t/\Gamma=\kappa^{-d-2}$. The inverse of $A-U$ costs at most $C/\eta$ and (17.5) makes $\sum_{j=1}^N|\langle1,v_j\rangle|=o(1)$. This proves (16.2) for the indicated open set using (16.5)–(16.6) and (17.3). The inverse is always the exact one for the retained operator, even though the approximate solution is a finite sum.

## 17.3 Formula for the terms of the recurrence

We give details for expressing scalar products by graphs. They are needed because the positions are correlated, the random kernel need not be local, and the probability space has a cell phase.

Consider first the word with only the first term of (17.4) used, in $\langle1,v_j\rangle$ or $\langle v_j,v_j\rangle$. Read the product from the input on the right toward the output on the left. It has $l=j$ or $l=2j$ centered insertions $W$ or $W^*$ respectively, with $l-1$ intervening edges. In the norm the last $j$ insertions are adjoints. Use $q_0=q_l=p$ and write $q_i$ for the momentum on the edge from insertion $i$ to $i+1$. The following rules give the scalar product.

1. Include $t^l$ and a factor $\chi(q_i/\kappa)^2$ on every internal edge. The exterior factors $\chi(p/\kappa)$ equal one. In the mean include $r(q_i)$ on each edge and one extra $r(p)$ at the output. In the norm use $r(q_i)$ on edges $i<j$, $\overline{r(q_i)}$ on $i>j$, and $|r(q_j)|^2$ on the central edge.
2. Sum over partitions of the $l$ insertions into blocks of size at least two. For a block $B'$ choose a representative $i_*$, and include
$$
 \sum_{\substack{a_i\in\mathbb Z^d,\ i\in B'\\a_{i_*}=0}}
 e^{i\sum_{i\in B'}(q_{i-1}-q_i)\cdot a_i}
  \operatorname{cum}_{i\in B'}
       \big(b_{a_i}(q_i,q_{i-1})\big).
 \tag{17.7}
$$
For an adjoint insertion evaluate the kernel at $\bar z$ instead of $z$, since the reversed physical kernel is its adjoint and the retained words are closed under reversal. The factor (17.7) has modulus at most $(C|B'|)^{C|B'|}$ by (16.10).
3. Identify each block to one vertex, keeping the ordered path of internal edges, with fixed incoming and outgoing $p$. At each vertex impose
$$
                   \sum_{i\in B'}(q_{i-1}-q_i)=0 .
 \tag{17.8}
$$
One constraint is redundant. Integrate with $dq/(2\pi)^d$ for each free edge and solve for the momenta on any spanning tree. For $V_0$ vertices there are $l-V_0$ free momenta. Self-loops are free.

Here is a derivation. In the physical lift the intervening kernels are smooth compactly supported Fourier multipliers, hence Schwartz in space, at each fixed $\kappa,z$ in the expansion. For the matrix element with constant input and output use the physical plane $e^{ip\cdot y}$, integrate output over one anchor cell and average the labels. A multiplier at the final plane may first be removed using its adjoint on the constant vector. Split the output coordinates of the insertions into cells with indices $j_i$, the last one $j_l=0$. Fourier inversion on the intervening edges gives the factors of rule 1 and the phase and label expression
$$
 \sum_{j_1,\ldots,j_{l-1}}
 e^{i\sum_{i=1}^l(q_{i-1}-q_i)\cdot j_i}
       \mathbb E_\xi\prod_{i=1}^l b_{j_i}(q_i,q_{i-1}).
 \tag{17.9}
$$
The cell phases in this formula come from restoring the origins subtracted in (16.7). This expression is used under the smooth edge integrals. One justification is first to sum finite sets of output cells. At fixed $l,\kappa,z$, the moments of the kernels and boundedness of $V$ give absolute convergence in spatial variables for the original composition. In the Fourier formula all amplitude derivatives of any fixed order are uniformly bounded in the anchor indices, using the internal displacement moments for each variable. Integration by parts on the edge momenta gives arbitrary power decay in all neighboring differences $j_{i+1}-j_i$. This works also term by term after the finite moment-to-cumulant expansion.

Each block cumulant is translation invariant in all its anchor indices together by integer stationarity. Choose $l$ as representative for its own block. Sum relative indices in every block to get (17.7), with smooth series by the estimates after (16.10). For each remaining common block translation the exponential sum imposes (17.8) modulo $2\pi\mathbb Z^d$, with the delta normalized for $dq/(2\pi)^d$. This is the Fourier series identity for the comb, obtained by periodizing a smooth test. More explicitly use the net momenta at all vertices except the last, together with the non-tree edge momenta as coordinates. This is a linear change of determinant of absolute value one, as is seen by solving successively at tree leaves. The common translations then give ordinary independent Fourier combs in the net variables. Relative summation and this identity are justified by the smooth convergence just noted or by the absolute convergence after edge integration. The graph is connected because it is a quotient of a path. On the support every momentum has norm at most $3\kappa$, and $6l\kappa<2\pi$ for the orders in (17.5) when $\kappa$ is small. Thus only zero net momenta occur. This proves the rules. Representatives can be changed inside a block because of (17.8).

## 17.4 Exact exclusions

Expand (17.4) by tiling each side of the word by single insertions $RW$ and double insertions $-R\Sigma$. In a word of single insertions, a block consisting of just two **consecutive** positions on the same side gives precisely the scalar replacement $\Sigma$ for $W R W$ under the momentum integral. Indeed (17.8) makes its outgoing momentum equal to its incoming momentum $q$. The intervening edge is free. Using the second of those positions as anchor gives (16.7), with both adjacent exterior cutoff factors supplying $\chi(q/\kappa)^2$, the internal cutoff squared at $q'$, and the intervening multiplier $r(q')$. This is (17.1). On the adjoint side use the conjugate identity, also following by taking the adjoint of that deterministic mean operator. The replacement applies next to the endpoints as well, with the exterior momentum fixed there.

Equivalently, each choice of double insertions expands back to minus these isolated two-element blocks with the remaining momenta unchanged. Several such blocks can be collapsed successively. This includes the case where all positions were doubled: a path partitioned entirely into successive isolated pairs has every between-pair momentum equal to $p$ and one free internal edge per pair. Therefore a partition containing $s$ such blocks has weight multiplied by $\sum_{u=0}^s(-1)^u\binom{s}{u}$. Its net contribution vanishes unless $s=0$. A pair straddling the middle of a norm word is **not** excluded. The rule also leaves all larger cumulant blocks intact. We will estimate precisely these surviving partitions.

**Numerical.** [The enumeration test](../scripts/check_resolvent.py) compares the recurrence with the reduced cumulant sum independently on a correlated non-Gaussian cyclic model. It uses both the means and the squared norms. The [results](../data/check_resolvent.txt) also test the scaled multiplier estimates on a radial model.
