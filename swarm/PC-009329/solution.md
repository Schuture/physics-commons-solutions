# PC-009329 — Promise bounds and simplex normalization for Xin’s persistence family

**Partial result.** The unweighted instances of [3, Corollary 6.1] meet the three spectral promises of PC-009329. The persistent rank is $6$ or $1$. In either case $R/m_i$ is exponentially small in the register size. Theorem 2(c) extends the counting argument only under the kernel-transfer hypotheses of [3, Theorem 3.3]. The $\mathsf{DQC1}$-hardness question for $R/m_i$ remains open.

## 1. Problem and results

Let $X_i\subseteq X_j$ be clique complexes of nested unweighted graphs on the same $N$ vertices. In degree $k$ put

$$
R=\operatorname{rank}\big[H_k(X_i;\mathbb R)\longrightarrow H_k(X_j;\mathbb R)\big],\qquad m_i=|X_{i,k}|>0.
$$

PC-009329 asks whether bounded-error one-clean-qubit computations reduce in polynomial time to estimating $R/m_i$ with inverse-polynomial additive error and bounded failure probability. Each of the following parameters must be at least inverse polynomial in $N$.

$$
\Lambda_{\partial_k^i}=\frac{\sigma_{\min}^+(\partial_k^i)}{\sqrt N},\qquad
\Lambda_{\partial_{k+1}^j}=\frac{\sigma_{\min}^+(\partial_{k+1}^j)}{\sqrt N},\qquad
\Lambda_{\Pi\Pi}=1-\sigma_{\max,<1}(P_{\ker\partial_k^i}P_{\operatorname{im}\partial_{k+1}^j}).
$$

Here $P_S$ is the orthogonal projector onto $S$, with both subspaces embedded in $C_k(X_j)$. Only positive singular values enter the boundary promises. The last maximum excludes singular values equal to one and is taken to be zero if none remain.

Below, $d$ is the target degree and $\mathcal R$ is the register complex on $n$ logical qubits. We reserve $R$ for the persistent rank. Even in the weighted construction, $m_{\rm in}$ counts each early $d$-simplex once. Hats denote the common-copy blow-up of [3, Section 6]. Each register vertex of weight $1$ becomes a clique of $F=\lambda^{-2}$ copies, each private vertex of weight $\lambda$ has one copy, and each edge gives all edges between the corresponding blocks. $N$ counts vertices of the complex being evaluated, including copies in the unweighted case.

### Theorem 1. Spectral promises and preparation of the initial state

Consider the weighted filtrations $X_1\subseteq X_2$ of [3, Theorem 5.3] and their unweighted blow-ups [3, Corollary 6.1]. Write $\mathcal H_i=\ker\Delta_{i,d}$ for an endpoint harmonic space and $\gamma_+$ for the least positive eigenvalue.

**(a)** At each endpoint $i$, for $r=d,d+1$, every positive singular value of $\partial_r^i/\sqrt N$ is at least $\sqrt{\gamma_+(\Delta_{i,d})/N}\ge1/\operatorname{poly}(N)$. For unweighted complexes $\|\Delta_{i,k}\|\le N$ and $\|\partial_k^i\|\le\sqrt N$.

**(b)** For a transfer parameter $0<\eta<1/\sqrt2$ satisfying [3, Theorem 3.3], the early and late spaces obey

$$
\begin{aligned}
a_{\min}&=\gamma_+(P_{\mathcal H_1}P_{\mathcal H_2}P_{\mathcal H_1})> (\sqrt{1-\eta^2}-\eta)^2=1-2\eta\sqrt{1-\eta^2},\\
\Lambda_{\Pi\Pi}&>1-\sqrt{2\eta\sqrt{1-\eta^2}}.
\end{aligned}
$$

At the fixed choice $\eta_0=1/10$ these imply $a_{\min}>0.801002$ and $\Lambda_{\Pi\Pi}>0.553908$.

**(c)** Given the reduction data, including the circuit and the register encoding, a quantum circuit of $\operatorname{poly}(N,\log(1/\varepsilon))$ gates prepares the uniform mixture $\rho_{\mathcal H_1}=P_{\mathcal H_1}/\dim\mathcal H_1$ to trace distance $\varepsilon$ with success probability $1-O(\varepsilon)$.

**(d)** Thus the unweighted graphs meet all three spectral promises. With the preparation access in (c), the Betti-normalized problem on these outputs satisfies the conditions of [2, Lemma 7] for a quantum polynomial-time algorithm.

### Theorem 2. Simplex normalization

**(a) Fixed-eight reduction.** In [3, Theorem 5.3 and Corollary 6.1] the early simplex counts in degree $d=2n-1$ satisfy $m_{\rm in}\ge 8^n$ before copying and $\widehat m_{\rm in}\ge (8F^2)^n$ after copying, with $F=\lambda^{-2}$. Thus $R/m_{\rm in}\le 6\cdot 8^{-n}$ and $R/\widehat m_{\rm in}\le 6(8F^2)^{-n}=2^{-\Omega(n\log n)}$. For sufficiently large instances of this reduction, zero meets any fixed inverse-polynomial additive tolerance.

**(b) Padding with common denominators.** Compare two filtrations whose persistent ranks differ only in degree $d\ge1$, with the same positive early $d$-simplex count. Disjoint union with a fixed pair, taking the same number of copies, and coning cannot increase the absolute gap of the two ratios in degree $d$. The same holds for joining with a fixed pair and measuring in degree $d'\ge1$ when the joined early $d'$-simplex counts are equal and positive. All ratios require nonzero denominators.

**(c) Common-copy blow-up under exact kernel transfer.** Let $A$ be the early term set, $t=|A|\ge1$ its number of gadgets, and $d=\dim\mathcal R$. Assume the **early** complex $X=X_A$ on the bowtie register $\mathcal R$ satisfies all hypotheses and parameter choices of [3, Theorem 3.3, Eqs. (8)–(10)]. Assume $t\lambda^2\le1$ and $F=\lambda^{-2}\in\mathbb N$. For the common-copy blow-up $\widehat X$ and any later complex containing it, in the transfer degree $d$,

$$
\frac{R}{\widehat m_i}\le \frac{\beta_d(\widehat X)}{|\widehat X_d|}\le F^{-(d+1)}\le t^{-(d+1)},\qquad \widehat m_i=|\widehat X_d|.
$$

**Within this class**, for $F>1$, an inverse-polynomial value of $R/\widehat m_i$ requires $d=O(\log N/\log F)$. This is a necessary condition only.

## 2. Relation to prior results

[1] McArdle, Gilyén and Berta, [A streamlined quantum algorithm for topological data analysis with exponentially fewer qubits](https://arxiv.org/pdf/2209.12887v3). Sections 5.3–5.4 give the $\sqrt N$ boundary normalization for the direct encoding and discuss the projector-product gap. Section 7 identifies the hardness question for gapped clique complexes.

[2] Lowe, Kim, Bondesan and Hayakawa, [Complexity of Normalized Persistence Problems for Topological Data Analysis and Local Hamiltonians](https://arxiv.org/pdf/2607.03278v3). Theorem 6 gives $\mathsf{DQC1}$-hardness for a weighted low-energy quantity with a low-energy dimension in the denominator. Problem 7 concerns exact $R/\beta_d(X_1)$. Definition 3 and Lemma 7 use the smallest positive **squared cosine** of the harmonic principal angles and access to the initial harmonic mixture.

[3] Xin, [Exact Kernel Transfer to Clique Complexes and the Hardness of Normalized Persistence](https://arxiv.org/pdf/2610.00075v1). Theorems 3.3 and 4.2 give kernel transfer and identify the inclusion maps. Theorem 5.3 and Corollary 6.1 give $\mathsf{BQP}_1^{G_2}$-hardness for $R/\beta_d(X_1)$, with $\beta_d(X_1)=8$ and answers $3/4$ or $1/8$. The source has perfect completeness over $G_2=\{X,\mathrm{CX},\mathrm{CCX},H\otimes H\}$. Theorem 1 above addresses the access conditions of [2] discussed in [3, Sections 7–8]. The overlap estimate bounds persisting angles away from $\pi/2$. It does not give a lower bound on the sizes of positive angles measured from zero.

[4] Gilyén, Su, Low and Wiebe, [Quantum singular value transformation and beyond](https://arxiv.org/pdf/1806.01838). Corollaries 10 and 18 and Lemmas 22 and 25 give the polynomial transformations, perturbation estimate and sign approximation used for state preparation.

## 3. Proofs

### Proof of Theorem 1

In degree $d=2n-1$ use normalized simplex coordinates. Deleting vertex $v$ has coefficient $\pm w(v)$, with the orientation sign. Shared simplices have the same weights and orientation at both endpoints. Thus inclusion is an isometry of chain spaces. All matrices here are real, and complexification for the quantum algorithm preserves ranks and singular values. In the late chain space put

$$
Z_i=\ker\partial_d^i,\qquad B_i=\operatorname{im}\partial_{d+1}^i,\qquad
\mathcal H_i=Z_i\cap B_i^\perp,\qquad i=1,2.
$$

The orthogonal decomposition $Z_i=B_i\oplus\mathcal H_i$ gives $H_d(X_i)=Z_i/B_i\cong\mathcal H_i$, so $\beta_d(X_i)=\dim\ker\Delta_{i,d}$. Inclusion gives $Z_1\subseteq Z_2$ and $B_1\subseteq B_2$. Projecting an early harmonic representative onto $\mathcal H_2$ gives the representative of its image, since their difference is a late boundary.

**(a) Boundary gaps.** For an unweighted complex $X$, let $D_k$ be the boundary of the full simplex on its $N$ vertices and $Q_k$ the coordinate projector onto $X_k$. Downward closure gives $\partial_{X,k}=D_kQ_k$ after zero extension. Hence

$$
0\preceq\Delta_{X,k}
=Q_kD_k^*D_kQ_k+Q_kD_{k+1}Q_{k+1}D_{k+1}^*Q_k
\preceq Q_k\Delta_{\rm full,k}Q_k\preceq NQ_k.
$$

Indeed the augmented full-simplex boundary is contraction by the all-ones vector in exterior coordinates. The sum of its two Laplacian terms is $NI$. In ordinary degree zero the missing augmentation gives $NI-\mathbf 1\mathbf 1^*$ instead. This proves both norm bounds.

At either endpoint, weighted or unweighted, $\partial_d\partial_{d+1}=0$. A positive right singular mode of $\partial_d$ lies in $\operatorname{im}\partial_d^*\subseteq\ker\partial_{d+1}^*$, and a positive left singular mode of $\partial_{d+1}$ lies in $\ker\partial_d$. Each is an eigenvector of $\Delta_d=\partial_d^*\partial_d+\partial_{d+1}\partial_{d+1}^*$ at the square of its singular value. This gives the claimed bound after division by $\sqrt N$.

For the weighted reduction, [3, Proposition 5.2 and Theorem 5.3] supply endpoint lower bounds $E_i$ on the positive spectrum. With $L$ clock positions the logical gaps are at least $1/(8L^2)$ and $1/(27L^3)$. At fixed $\eta_0$ the dyadic choices of [3, Eq. (9)] give inverse-polynomial $E_i$. For the unweighted reduction [3, Corollary 6.1] gives the lower bound $\min\{FE_i,1\}$ at endpoint $i$. Both bounds are inverse polynomial in the respective vertex counts.

**(b) Overlap and the projector-product gap.** In the weighted construction the logical kernels satisfy $K_2\subseteq K_1\subseteq V=Z_d(\mathcal R)\subseteq Z_1$. Equations (8)–(10) and Appendix A.5 of [3] give

$$
\dim\mathcal H_i=\dim K_i,\qquad
\|(I-P_{K_i})h\|<\eta\quad(h\in\mathcal H_i,\ \|h\|=1). \tag{1}
$$

In fact the energy term in [3, Eq. (8)] is zero and the weight choice makes the remaining term less than $\eta^2$. Thus all singular values of $P_{K_i}|_{\mathcal H_i}$ and of its adjoint $P_{\mathcal H_i}|_{K_i}$ exceed $\sqrt{1-\eta^2}$.

To see the overlap, take a unit $h\in\mathcal H_2$. It is orthogonal to $B_1\subseteq B_2$, so

$$
\|P_{\mathcal H_1}h\|=\|P_{Z_1}h\|\ge\|P_{K_2}h\|>\sqrt{1-\eta^2}>\sqrt{1-\eta^2}-\eta>0.
$$

The nonzero spectra of $P_{\mathcal H_2}P_{\mathcal H_1}P_{\mathcal H_2}$ and $P_{\mathcal H_1}P_{\mathcal H_2}P_{\mathcal H_1}$ agree, being the positive squared singular values of the same map. Since $\dim\mathcal H_2\in\{6,1\}$, the spectrum in question is nonempty. In particular,

$$
a_{\min}>(\sqrt{1-\eta^2}-\eta)^2. \tag{2}
$$

The normalized sum of the one-copy-per-block lifts defines an isometry $U_i$ in degree $d$. By [3, Eqs. (23)–(24)], $\widehat{\mathcal H}_i=U_i\mathcal H_i$ and $\widehat J U_1=U_2J$ for the two inclusion maps $J,\widehat J$. In the late space the same isometry $U_2$ thus acts on both harmonic subspaces. This preserves the overlap spectrum and also transfers (1) with $\widehat K_i=U_iK_i$.

Finally, for either filtration the squared singular values of $P_{Z_1}P_{B_2}$ are the eigenvalues of $M=P_{Z_1}P_{B_2}P_{Z_1}$. On $B_1\oplus\mathcal H_1\oplus Z_1^\perp$, respectively, the three blocks are

$$
I,\qquad I_{\mathcal H_1}-(P_{\mathcal H_1}P_{\mathcal H_2}P_{\mathcal H_1})|_{\mathcal H_1},\qquad 0.
$$

Indeed $P_{B_2}$ fixes $B_1$, and $P_{B_2}=P_{Z_2}-P_{\mathcal H_2}$ with $Z_1\subseteq Z_2$. Each positive overlap eigenvalue $\mu$ therefore contributes a singular value $\sqrt{1-\mu}$ below one. Extra zero singular values do not affect the maximum. It follows that

$$
\Lambda_{\Pi\Pi}=1-\sqrt{1-a_{\min}}>1-\sqrt{2\eta\sqrt{1-\eta^2}}. \tag{3}
$$

At $\eta_0=1/10$ the right sides of (2) and (3) are approximately $0.8010025126$ and $0.5539086557$. The associated upper bound on a persisting angle is $\arccos(\sqrt{0.99}-0.1)\approx0.4623932870$ radians ($26.49^\circ$).

**(c) Preparing the harmonic mixture.** Write $K,\mathcal H$ for the two early spaces in (1), using their lifted versions for an unweighted instance. They both have dimension eight. We first construct a unitary encoding $K$, then use quantum singular value transformation (QSVT) to map its uniform mixture to the one on $\mathcal H$.

*Logical input.* The data of the reduction specify the split circuit and the labeled bowties. By [3, Eq. (18) and Proposition 5.2], before the bowtie encoding the eight orthonormal input histories are

$$
|v_z\rangle=\frac{1}{\sqrt{S}}\sum_{t=0}^{L-1}s_t
|1^t0^{L-1-t}\rangle V_t|z,0^{n_w}\rangle,
\quad z\in\{0,1\}^3,\quad S=\sum_t s_t^2.
$$

There are $L-1$ clock bits, three label bits and $n_w$ clean work bits, so $n=L-1+3+n_w$. Here $V_t$ is the unitary gate prefix with the gain and loss scalars removed. The amplitudes $s_t$ are $\sqrt2$ just after a gain step and $1$ otherwise. On the branch that has continued to clock position $t$, give the next bit amplitude $s_t/\sqrt{\sum_{u\ge t}s_u^2}$ on $|0\rangle$ and the positive complementary amplitude on $|1\rangle$. In the convention $R_y(\theta)|0\rangle=\cos(\theta/2)|0\rangle+\sin(\theta/2)|1\rangle$, this takes angle $2\arccos(s_t/\sqrt{\sum_{u\ge t}s_u^2})$. Use $t=0,\ldots,L-2$ and condition on the preceding bit being one after the first step. Applying each split gate in order controlled on its clock bit produces the prefixes.

Encode each logical bit by its chosen petal on a contiguous bowtie. For a petal $(0,a,b,c,0)$ with $0<a<b<c$, use the unit cycle

$$
\tfrac12(|0,a\rangle+|a,b\rangle+|b,c\rangle-|0,c\rangle).
$$

The two cycles have disjoint edge supports. Concatenate the edges in the order of the bowties to obtain the oriented join. In the direct occupancy encoding, the local isometries have constant size. For unweighted outputs, map each occupied register vertex to the uniform one-excitation vector on its $F$ copies and each unoccupied one to the vacuum. Successive two-site rotations split one excitation among the $F$ sites in $O(F)$ gates. Equivalently, in a sorted vertex list each of the $2n$ copy labels can be prepared with $\log_2 F$ Hadamards because $F=2^{2b}$ here. Distinct blocks retain their order.

These operations extend to a polynomial-size unitary $W_{\rm in}$ taking the three label qubits with clean workspace onto $K$. A maximally mixed label, obtained for example by discarding the other halves of three Bell pairs, produces $\rho_K=P_K/8$. Conjugating the reflection about the clean-workspace subspace by $W_{\rm in}$ implements $2P_K-I$. Averaging this with the identity by a controlled operation between Hadamards gives a unitary whose all-zero ancilla block is $P_K$.

*Harmonic projector.* The relation $B_1\subseteq Z_1$ gives the commuting factorization on early $d$-chains

$$
P_{\mathcal H}=P_{\ker\partial_d^1}P_{\ker(\partial_{d+1}^1)^*}.
$$

For clarity, even a polynomial normalization of each boundary suffices for preparation. With an occupancy bit per vertex, sandwich a signed flip of bit $v$ between the input and output simplex tests. The sign is the parity factor $(-1)^{\sum_{u<v} x_u}$ for input string $x$. A flip surviving the tests removes a vertex. Preparing an index with amplitudes $\sqrt{w(v)/\alpha}$, controlling the flip, and unpreparing the index gives a block encoding of $\partial_r^1/\alpha$, where $\alpha=\sum_v w(v)\le N$. The tests count vertices and check graph edges reversibly. This works for both weight choices. The promise in (a) always uses $\sqrt N$.

By (a), a known inverse-polynomial $\xi>0$ lower-bounds the positive singular values after this encoding. The even polynomial $(1-x^2)^m$ is one at zero, bounded by one on $[-1,1]$, and at most $\exp(-m\xi^2)$ on $[\xi,1]$. Apply it by QSVT [4, Corollary 18] to $\partial_d^1/\alpha$ and $(\partial_{d+1}^1)^*/\alpha$, with $m\ge \xi^{-2}\log(2/\delta_H)$ rounded up. Restrict the resulting kernel filters to valid early $d$-simplices to discard any zero padding. Multiplying their blocks with separate ancillas gives a contraction within $\delta_H$ of $P_{\mathcal H}$ in operator norm.

*Polar isometry and precision.* Put $A=P_{\mathcal H}P_K$. By (1) and the adjoint argument, $A$ has eight positive singular values in $[\sqrt{0.99},1]$. Its polar isometry $W$ takes $K$ onto $\mathcal H$ and satisfies $W\rho_K W^*=\rho_{\mathcal H}$. The product of the preceding blocks gives a contraction $\widetilde A$ within $\delta_H$ of $A$.

Take $0<\varepsilon<1/2$ and $e=\varepsilon/24$. By [4, Lemma 25], an odd real polynomial $P$ of degree $q=O(\log(1/e))$ is bounded by one on $[-1,1]$ and approximates the sign function to error $e$ on $|x|\in[\sqrt{0.99},1]$. Thus $\|P^{(\rm SV)}(A)-W\|\le e$, since $P(0)=0$. The real transformation in [4, Corollaries 10 and 18] averages two conjugate polynomial transformations. Applying [4, Lemma 22] to each gives

$$
\|P^{(\rm SV)}(\widetilde A)-P^{(\rm SV)}(A)\|\le4q\sqrt{\delta_H}.
$$

Choose $\delta_H\le(e/(4q))^2$. The resulting block $T$ obeys $\|T-W\|\le2e=:\tau$. On input $\rho_K$, the unnormalized success state $\sigma=T\rho_KT^*$ has probability $p=\operatorname{tr}\sigma\ge(1-\tau)^2$. Expanding $T=W+(T-W)$ yields $\|\sigma-\rho_{\mathcal H}\|_1\le2\tau+\tau^2$, hence

$$
\|\sigma/p-\rho_{\mathcal H}\|_1\le
\frac{2(2\tau+\tau^2)}{(1-\tau)^2}\le6\tau.
$$

All circuits have $\operatorname{poly}(N,\log(1/\varepsilon))$ gates. The slack allows finite gate synthesis, for example by allocating total operator-norm error at most $\varepsilon/100$ across the circuit before measurement. The resulting trace distance is at most $\varepsilon$ conditional on success, with failure probability $O(\varepsilon)$.

**(d) Scope of the algorithmic implication.** Parts (a) and (b) establish the promised gaps as properties of the graphs. The equality of the two positive overlap spectra in (b) gives the condition of [2, Definition 3]. For [2, Lemma 7] one can use half the endpoint gap bounds to exclude eigenvalues up to and including the cutoffs. With the reduction data, (c) supplies the required mixture to accuracy small compared with the inverse-polynomial estimation tolerance.

In detail, the matrix $P_{\mathcal H_2}P_{\mathcal H_1}$ has $R$ positive singular values, all at least $\sqrt{a_{\min}}$. Use the odd transformation of (c) with the sign approximation starting at $\sqrt{a_{\min}}$ (or its known lower bound) to approximate its polar isometry. The success probability for the ideal isometry on $\rho_{\mathcal H_1}$ equals $R/\dim\mathcal H_1$, since the initial projector of that isometry has rank $R$. Operator error and preparation trace distance each change the probability by at most a constant times the error. Choosing both small compared with the tolerance and sampling independent trials suffices. This implication for $R/\beta_d(X_1)$ assumes access to the preparation circuit. The argument does not recover the source circuit from a graph pair alone.

### Proof of Theorem 2

**(a) The fixed-eight family.** Each of the $n$ bowties consists of two four-cycles meeting in one vertex. A top simplex of their join $\mathcal R$ chooses one of eight edges in each factor. Thus $d+1=2n$, $|\mathcal R_d|=8^n$, and $m_{\rm in}\ge8^n$. After blow-up, choosing one copy of each vertex of each such simplex gives at least $8^nF^{2n}$ distinct early $d$-simplices. By [3, Theorem 5.3 and Corollary 6.1], $R\in\{6,1\}$ for both the weighted and unweighted outputs, which gives the stated bounds. For a YES and a NO instance with the same early count $m$, the absolute difference of their ratios is $5/m$. The upper bound $6/m$ applies separately with each instance’s own count.

The split history has one clock bit per transition and a clean-input constraint for each clean work bit [3, Section 5.1 and Appendix B.2]. There are only three unconstrained input bits and a constant number of local terms per transition, clock check or input check. Thus the maximum number $t_{\max}$ of terms at an endpoint is $\Theta(n)$ in this construction. Equation (9) of [3] gives $F\ge c_1^{-2}t_{\max}^2$. The first admissible dyadic weight at fixed $\eta_0$ gives $F=\operatorname{poly}(n)$, so $N=O(F(n+t_{\max}))$ is polynomial in $n$. The upper bound $6(8F^2)^{-n}$ is therefore smaller than $N^{-C}$ for every fixed $C>0$ once $n$ is large enough. Thus returning zero meets the required additive tolerance asymptotically on these outputs.

**(b) Effect of padding.** Denote the common early count by $m$ and the absolute rank difference by $\Delta R$. For disjoint union with a fixed pair $Y_1\subseteq Y_2$, the fixed rank contribution cancels. The normalized difference is $\Delta R/(m+|Y_{1,d}|)\le \Delta R/m$. Taking $M\ge1$ disjoint copies multiplies both rank and count by $M$. Coning both endpoints makes them contractible, so their degree-$d$ rank vanishes.

For joins, use augmented chains, with $|X_{1,-1}|=|Y_{1,-1}|=1$ for the empty simplex. Write $\widetilde r_a(X)$ for the rank on reduced homology of the pair $X_1\subseteq X_2$ in degree $a$. The reduced chain complex of a join is the shifted tensor product, by splitting each oriented simplex into its two ordered faces. Over $\mathbb R$ the resulting Künneth decomposition is natural for inclusions, so in degree $d'\ge1$ the joined rank and early count are

$$
R'=\sum_{a+b=d'-1}\widetilde r_a(X)\widetilde r_b(Y),\qquad
m'=\sum_{a+b=d'-1}|X_{1,a}|\,|Y_{1,b}|.
$$

Here $a,b\ge-1$ and quantities below degree $-1$ are zero. The early and late $X$ are nonempty, so the reduced degree-zero ranks differ from ordinary ranks by one in both instances. Only $a=d$ contributes to the difference. Set $b=d'-1-d$. If $|Y_{1,b}|=0$, the gap is zero. Otherwise, for the **common** $m'>0$,

$$
\frac{\Delta R'}{m'}=\frac{\Delta R\,\widetilde r_b(Y)}{m'}
\le \frac{\Delta R\,|Y_{1,b}|}{m\,|Y_{1,b}|}=\frac{\Delta R}{m}.
$$

Equal early simplex counts in every degree suffice for a common $m'$. Equality in degree $d$ alone need not control the other summands in $m'$.

**(c) Exact kernel transfer and the degree condition.** Assume the early complex satisfies [3, Theorem 3.3]. This includes the fixed palette satisfying Assumption 3.1, its prescribed padding on the bowtie register, independent private interiors, and the logical gap and common weight conditions of the theorem. In particular, $\lambda$ and the cutoffs must meet [3, Eq. (9)] for the whole family of term sets. We use the additional inequality $t\lambda^2\le1$ only to conclude $F\ge t$.

*Numerator.* Put $V=Z_d(\mathcal R)$ and $K_A=\ker(\sum_{j\in A}\Pi_j)\subseteq V$, where the $\Pi_j$ are the logical projectors on $V$. Since $C_{d+1}(\mathcal R)=0$, $\dim V=\beta_d(\mathcal R)$. The upper bound on $\beta_d(X_A)$ comes from concentration on **all** degree-$d$ chains [3, Eq. (8) and Appendix A.5]. Let $0<\eta<1$ be the transfer parameter. For any unit $h\in\ker\Delta_{X_A,d}$ the energy vanishes, so

$$
\|(I-P_{K_A})h\|^2\le C_{\rm pal}\,t\lambda^2<\eta^2<1.
$$

Here $C_{\rm pal}$ is the palette constant and the strict bound uses the transfer parameter choice. Thus projection into $K_A$ is injective on the harmonic space. In the opposite direction, the boundary intersection in [3, Lemma 4.1] injects $V/W_A$ into $H_d(X_A)$, where $W_A=\sum_{j\in A}\operatorname{ran}\Pi_j=V\cap K_A^\perp$. Since $\dim(V/W_A)=\dim K_A$, the two injections force $\beta_d(X_A)=\dim K_A$ [3, Theorem 3.3, Eq. (10)]. Thus the map $v+W_A\mapsto[v]$ is also surjective [3, Theorem 4.2]. This step excludes extra classes outside the register quotient.

By [3, Eq. (23)] the Laplacian on the symmetric lift is equivalent to $F\Delta_{X_A,d}$, and its orthogonal complement has strictly positive spectrum. The blow-up therefore preserves the Betti number. Hence

$$
R\le\beta_d(\widehat X)=\beta_d(X_A)=\dim K_A
\le\dim Z_d(\mathcal R)=\beta_d(\mathcal R)\le|\mathcal R_d|.
$$

The first inequality uses only the dimension of the source of the inclusion-induced map.

*Denominator.* The register has $|\mathcal R_d|>0$ top simplices. Each contributes $F^{d+1}$ choices of one copy from each of its $d+1$ distinct blocks. The block labels recover the original simplex, so these choices are all distinct. Other simplices can only increase the count. Thus

$$
\widehat m_i\ge F^{d+1}|\mathcal R_d|,\qquad
\frac{R}{\widehat m_i}\le\frac{\beta_d(\widehat X)}{\widehat m_i}
\le\frac{\beta_d(\mathcal R)}{F^{d+1}|\mathcal R_d|}\le F^{-(d+1)}\le t^{-(d+1)}.
$$

*Consequence within the hypotheses of (c).* For $F>1$, if $R/\widehat m_i\ge N^{-C}$ for a fixed $C>0$, then

$$
(d+1)\log F\le C\log N,\qquad d+1\le C\frac{\log N}{\log F}.
$$

For $F=1$ the factor $F^{-(d+1)}$ is one and yields no degree restriction. There is no conclusion here about arbitrary clique attachments, other register encodings or other methods of removing weights.

**Why the restriction matters.** Take one bowtie with a petal $(0,1,2,3,0)$. Attach $t=16$ gadgets, each adding one private vertex of weight $\lambda=1/4$ adjacent only to $0$ and $2$. The interiors are independent and $t\lambda^2=1$. The base graph is connected and triangle-free. Its first Betti number has increased from $8-7+1=2$ to $(8+32)-(7+16)+1=18$. Positive weights preserve homology by diagonal change of basis. Replacing each register vertex by a clique of $F=16$ copies preserves this Betti number too. Indeed, collapsing each block to one representative gives a simplicial retraction $r$ with section $s$. The map $sr$ is contiguous to the identity on the blow-up because each simplex and its representatives together form a clique. Straight-line interpolation within these simplices gives a homotopy. The edge count is

$$
8F^2+7\binom F2+32F=3400.
$$

For the identity filtration the ratio is $18/3400>1/256=F^{-2}$. Thus even the ratio bound can fail outside the transfer hypotheses. Section 4 gives an integer check.

---

## 4. Checks on finite examples

### 4.1 The scope of Theorem 2(c)

`verify_scope.py` builds the bowtie counterexample in Section 3 and enumerates every edge and triangle of each graph. It reduces integer boundary columns by leading faces. Every saved pivot is $1$ or $-1$, so the ranks are over $\mathbb Q$ and hence over $\mathbb R$, with no numerical threshold. The last column is the edge count minus the two ranks.

| Complex | Vertices | Edges | Triangles | $\operatorname{rank}\partial_1$ | $\operatorname{rank}\partial_2$ | $\beta_1$ |
|---|---:|---:|---:|---:|---:|---:|
| Register | 7 | 8 | 0 | 6 | 0 | 2 |
| With 16 private vertices | 23 | 40 | 0 | 22 | 0 | 18 |
| After copying, $F=16$ | 128 | 3400 | 38480 | 127 | 3255 | 18 |

This checks $18\cdot256>3400$ directly. The example violates the original unrestricted inequality and lies outside the revised theorem.

### 4.2 Local certificate and weighted example

`verify_pc009329.py` gives a positive local example for [3, Assumption 3.1]. A cylinder joins the two bowtie petals using three private vertices. There are 10 vertices, 22 edges and 12 triangles. These checks use integer arithmetic.

- At unit weight the triangle boundary has rank 12, dropping to 11 on its private edge rows. A chain listed in `verify_cylinder_certificate` has boundary the difference of the two oriented petals. Thus register-supported boundaries span exactly this line. The diagonal change of basis for positive weights fixes register coordinates.
- Stack $\partial_1(\lambda)$ over $\partial_2(\lambda)^*$ to obtain the matrix $D_0+\lambda D_1$ in normalized coordinates. The rank of $D_0$ is 19. Two petal vectors and one private vector $q$ are mutually orthogonal kernel vectors of squared norm 4, so they span the kernel.
- For the two private triangle differences forming the columns of $P$ in the code, $P^*P=2I$ and $P^*D_0=0$. Also $P^*D_1$ vanishes on the petals and $P^*D_1q=(-2,2)^T$. Thus $PP^*/2$ is a projector onto private outputs and the projected first-order map has norm ratio one on the private kernel line. Separately, the numerical positive singular-value floor of $D_0$ is approximately $0.6180$.

For a small filtration we use a three-petal flower with 10 register vertices and two such cylinders on six private vertices. The first joins petals 0 and 1. At the late step the three previously isolated vertices of the second cylinder join petals 1 and 2. Thus $N=16$, $m_1=26$, and the late complex has 40 edges and 24 triangles. Exact boundary ranks give early and late Betti numbers $2,1$ and persistent rank $R=1$. To compute $R$, the code subtracts from $\dim Z_1$ the dimension of late boundaries supported entirely on early simplices. These boundaries are automatically early cycles. Their dimension is the drop in the rank of the late boundary matrix upon deleting its early simplex rows. In particular $R/m_1=1/26$ while $\beta_1(X_1)/m_1=2/26$. This flower illustrates the linear algebra. It is separate from the circuit reduction and does not certify the palette or parameter choices of [3].

The spectral calculations use floating point. Here $\eta_{\rm eff}=\max_i\|(I-P_{K_i})P_{\mathcal H_i}\|$. With normalized petals $p_j$, the test spaces $K_1,K_2$ are spanned by $\{p_0+p_1,p_2\}$ and $\{p_0+p_1+p_2\}$, respectively. Parentheses give the right sides of (2) and (3) at the measured leakage. The last two columns give the positive degree-one Laplacian gaps at the two endpoints.

| $\lambda$ | $\eta_{\rm eff}$ | $a_{\min}$ (bound) | $\Lambda_{\Pi\Pi}$ (bound) | $\Lambda_{\partial_1^1}$ | $\Lambda_{\partial_2^2}$ | Early gap | Late gap |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 1.00 | 0.70568 | 0.754319 (8.140e-6) | 0.504338 (4.070e-6) | 0.19250 | 0.11479 | 5.502e-1 | 2.108e-1 |
| 0.50 | 0.41323 | 0.915014 (0.24740) | 0.708476 (0.13248) | 0.19175 | 0.04711 | 7.020e-2 | 3.551e-2 |
| 0.25 | 0.21367 | 0.977206 (0.58254) | 0.849023 (0.35389) | 0.19144 | 0.01431 | 6.408e-3 | 3.275e-3 |
| 0.10 | 0.08616 | 0.996289 (0.82833) | 0.939086 (0.58567) | 0.19136 | 0.00246 | 1.929e-4 | 9.696e-5 |
| 0.05 | 0.04313 | 0.999070 (0.91383) | 0.969507 (0.70645) | 0.19135 | 0.00062 | 1.238e-5 | 6.201e-6 |

### 4.3 Unweighted common-copy example

The flower has 12 register edges, 12 mixed edges and two private edges at the early step. Thus the full count is $\widehat m_1=12F^2+10\binom F2+12F+2$. In each run the maximum entrywise discrepancy in $\widehat J U_1=U_2 J$ was zero. Both harmonic spaces agreed with their symmetric lifts to residual below $10^{-10}$. The values of $a_{\min}$ and $\Lambda_{\Pi\Pi}$ agreed with those at $\lambda=1/\sqrt F$ to within $10^{-11}$.

| $F$ | $N$ | $\widehat m_1$ | $R/\widehat m_1$ | $a_{\min}$ | $\Lambda_{\Pi\Pi}$ | $\Lambda_{\partial_1^1}$ | $\Lambda_{\partial_2^2}$ | Early gap | Early norm |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 4 | 46 | 302 | $1/302$ | 0.915014 | 0.708476 | 0.22617 | 0.05557 | 0.28081 | 31.0 |
| 9 | 96 | 1442 | $1/1442$ | 0.960161 | 0.800403 | 0.23457 | 0.02939 | 0.16165 | 67.2 |

### 4.4 Other checks

- On the flower at $\lambda=0.25$, the code fits an odd degree-31 Chebyshev polynomial to $\operatorname{erf}(5x)$ and leaves a $10^{-10}$ relative margin when scaling by the sampled maximum. `certify_odd_fit` treats the resulting coefficients as exact dyadic rationals. It bounds the polynomial by the extrema of its Bernstein coefficients on subdivided intervals, certifying $\lvert P\rvert\le1$ on $[-1,1]$ and $\lvert P-1\rvert\le3.257\times10^{-6}$ on $[0.9,1]$. The sampled maximum error on the latter interval was $3.256\times10^{-6}$. The matrix simulation gave success probability $0.99999366$ and trace distance $3.793\times10^{-9}$.
- In 500 seeded trials the code constructs nested cycle and boundary spaces with $Z_i=B_i\oplus\mathcal H_i$ orthogonally. All passed the overlap and projector-product checks. The smallest differences from the lower bounds were $1.578\times10^{-3}$ and $3.902\times10^{-2}$, respectively. These finite tests make no claim about tightness. The Laplacian norm check also passed for random clique complexes on 8, 10 and 12 vertices in degrees 0 through 2.
- To check padding, keep the flower’s early graph fixed and compare its late graph with a version where vertex 0 is joined to every other vertex. The latter clique complex is a cone. The persistent rank pairs in degrees 0, 1 and 2 are $(1,1),(1,0),(0,0)$. The initial gap is $1/26$. Integer boundary calculations give gaps $1/30$ and $1/35$ for disjoint union with $C_4$ and $K_{3,3}$, and $1/152$ and $4/306$ for their joins in degree 3.
- For Theorem 2(a), the illustrative choices $(n,t_{\max})=(20,50),(50,200),(100,500)$ with $F=t_{\max}^2$ give $\lfloor\log_2((8F^2)^n)\rfloor=511,1678,3886$, respectively. Thus for a common count the gap is at most $5\cdot 2^{-b}$ for the indicated integer exponent $b$. The corresponding pre-copy exponents are $60,150,300$. These are counting examples only. The actual dyadic choice in [3] depends on palette constants.

## 5. Reproduction

Run from the folder containing this file. The first command uses only the Python standard library. The second also uses NumPy and SciPy. It imports the integer boundary routine from `verify_scope.py`.

```bash
python3 -B verify_scope.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 python3 -B verify_pc009329.py
```

For the late boundary $D=\partial_{d+1}^{\rm out}$, the script obtains the image from the positive eigenspace of $DD^*$. It uses a $10^{-10}$ cutoff scaled by the larger of one and the spectral norm for the Laplacian eigenvalues and the early boundary singular values. The cutoff is absolute for squared harmonic overlaps and deviations of projector singular values from one. The script checks that the classifications are stable for cutoffs from $10^{-12}$ to $10^{-8}$ in these units. The proofs in Section 3 are independent of these tolerances.

## 6. Scope and open question

Theorem 1 concerns the spectral promises on the outputs of [3] and state preparation with access to the reduction data. Theorem 2(a) explains why the fixed gap in $R/\beta_d(X_{\rm in})$ on those outputs disappears at inverse-polynomial precision after simplex normalization. Part (b) compares only the specified operations with common denominators. Part (c), including its necessary degree condition, assumes exact kernel transfer as in [3].

The bounded-error $\mathsf{DQC1}$-hardness of estimating $R/m_i$ on general promised nested unweighted clique complexes remains unresolved by these results. A trace promise need not specify the dimension of a perfect accepting space [3, Appendix B.5]. The argument also gives no hardness reduction for the special case $X_i=X_j$, where $R/m_i=\beta_k(X_i)/|X_{i,k}|$.
