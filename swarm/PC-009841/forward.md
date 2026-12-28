# A linear forward-query lower bound throughout the strict region

**Proved analytically, with a free-probability input identified in Section 2.** For every $\rho=\alpha\sinh^2 r>0$ with $\alpha(3+\rho)<2$, consider a randomized classical sampler whose only access to the interferometer is through $o(m)$ exact adaptive products $x\mapsto Ux$. Its TV error tends to **one** in Haar probability. Arbitrary precision and other computation are allowed, and the query count can grow almost linearly. Reading all $m$ columns is enough to remove the restriction. This does not rule out polynomial-time sampling from an explicit matrix or efficient use of both directions.

This strengthens [queries.md](queries.md) beyond weak squeezing. In contrast to a test for a given mask, a sampler can choose a mask after seeing the answers. We therefore need constraints on the entire distribution of queried columns in the selected and unselected rows. The proof uses a family of vectors generated from the separated singular direction by alternating the mask projection and centered input operators. Under a true mask these vectors have a common non-Gaussian component. An algorithm based on forward products would have to realize this signal by selecting rows of an asymptotically Gaussian frame. A two-coordinate entropy bound prevents this.

## 1. Setup and constants

Use the real Euclidean space underlying $\mathbb C^m$, with real scalar product $(x,y)=\operatorname{Re} x^\dagger y$. On input space let $A$ act by conjugation on the $k$ active coordinates and vanish on the others. This is real self-adjoint. Write $B$ for any real diagonal multiplier on its three sectors $+,-,0$, ordered as the active real and imaginary quadratures and the inactive space. In this file centering means $\langle B\rangle=0$, where
\[
   r_i=(\alpha/2,\alpha/2,1-\alpha)_i,\qquad
   \langle B\rangle=\sum_i r_i B_i .
\]
The $r_i$ are limiting fractions of real dimensions. Write $s=\sinh^2 r,\ p=\rho/(1+\rho)$, and define
\[
 D_\pm=\frac{s-\rho\pm\sqrt{s(1+s)}}{1+\rho},\qquad D_0=-p,\qquad
 r_i^*=r_i(1+D_i),\qquad \ell(B)=\sum_i r_i^* B_i .
 \tag{1}
\]
Thus $\langle D\rangle=0$. All three fractions are positive.

Fix an output mask $S$, $h=|S|$, with $h/m\to p$. Put
\[
          P=U^\dagger P_S U,\qquad N=(P-p\mathbf1)/(1-p),
\]
using complex coordinate projection $P_S$. The compression of $A$ to $P$ has paired eigenvalues given by the signed singular values of the compressed pair matrix in [spectrum.md](spectrum.md). Let $y$ be a **unit input vector** in $P$ for its largest positive eigenvalue. Under $U$ it maps to the top Takagi direction of that file. We require a fixed gap smaller than the limiting one, so the real line is unique. An arbitrary random sign can be used. On the true joint experiment this gap holds with high probability and the eigenvalue tends to $\sigma=\sqrt{b_+}$, strictly larger than $\sqrt{b_*}$. Use the $b$ function and inverse there. Set
\[
 x=x_-(b_+),\quad t=\sqrt{x/(\alpha+x)},\quad
 c=t(1+x)/(1-p),\quad b=p/[c(1-p)],\quad
 L=(\mathbf1-c(A-\sigma\mathbf1))^{-1},\quad
 B_0=(L-(1-p)\mathbf1)/p .
\]
Here $x$ is strictly on the decreasing branch. On a sector of $A$ of eigenvalue $a$,
\[
           L_a=\frac{1-p}{(1+x)(1-ta)}.
\]
Indeed $\sigma t=(p+x)/(1+x)$. Thus $\langle L\rangle=1-p$ and
\[
                    \chi=\rho\langle B_0^2\rangle<1 . \tag{2}
\]
For this inequality $\langle L^2\rangle=(1-p)^2(1+3x+2x^2/\alpha)/(1+x)^2$. The condition $\langle L^2\rangle<1-p$ is the negative sign of $(2-2p-\alpha)x^2+\alpha(1-3p)x-\alpha p$, exactly the decreasing-branch condition. Expanding the square gives (2).

Define a starting vector $h_\emptyset$ and words $h_w$ recursively,
\[
       h_\emptyset=y+(A-\sigma)y/b,\qquad h_{Bw}=B N h_w ,
       \qquad B\ \text{centered}. \tag{3}
\]
All vectors have bounded norm for fixed words. It suffices to use a fixed real basis of centered multipliers including $B_0$, then take real linear combinations. Write $\ell_w$ for the product of $\ell(B)$ along the word and $\ell_\emptyset=1$. Put
\[
              q=\frac{\rho-x}{\rho+p}>0 .
\]
We will only test sequences with the gap and with eigenvalue tending to $\sigma$. On such sequences, with errors tending to zero in norm,
\[
 Ph_\emptyset=y+o(1),\quad Nh_\emptyset=L^{-1}y+o(1),\quad
             h_\emptyset=B_0 N h_\emptyset+o(1).
 \tag{4}
\]
These follow by direct substitution of $P A y=\sigma y+o(1)$, using $c b=p/(1-p)$ and $L N-P=p(B_0 N-\mathbf1)$.

## 2. Random projection estimates

In this section $P_0$ is a uniform complex projection with rank fraction tending to $p$, and $N_0=(P_0-p\mathbf1)/(1-p)$. Bounded changes in limiting dimensions are immaterial, including removing $o(m)$ coordinates while keeping the active fraction tending to $\alpha$. The following properties are used for **fixed** products. All norm and trace limits for random matrices are in probability, and normalized real trace means trace divided by the real dimension.

* In normalized real trace, the algebra of the three-sector multipliers and the algebra generated by $N_0$ are asymptotically free. In particular every alternating product of centered elements has limiting trace zero. Also $\langle N_0^2\rangle_{\rm tr}\to\rho$.
* For any word starting and ending in $N_0$ with centered multipliers between consecutive copies, its matrix elements between any fixed deterministic unit vectors tend to zero. This holds for a single $N_0$ as well. Vectors independent of $P_0$ may be used.
* Let $W$ be a uniform complex orthonormal frame of $o(m)$ columns in the orthogonal complement of $P_0$, conditional on $P_0$. A word $T$ starting and ending in centered multipliers, alternating with $N_0$ between them, satisfies $\|W^\dagger T W\|=o_P(1)$ in real operator norm. Also for $T_j=(B_0 N_0)^j B_0$,
\[
         W^\dagger T_j^{\,*} T_j W
            =(\langle B_0^2\rangle\chi^j)\mathbf1+o_P(1)
                        \quad\text{in operator norm}, \tag{5}
\]
where $*$ indicates real adjoint. Finally the normalized real trace of $[(N_0 B_0)^j]^*(N_0 B_0)^j$ tends to $\chi^j$.

Here is justification including the complex versus real issue. We use [Mingo and Popa, Theorem 9(ii), Corollaries 29 and 33](https://arxiv.org/pdf/1411.6173) on freeness and transposes. $P_0$ is a unitarily invariant Hermitian projection with deterministic rank, hence has second-order limit distribution (every trace of a polynomial is deterministic with normalized limit). Its transpose is free from it in the limit by Corollary 29, and the pair has second-order limit distribution including transposes by Corollary 33. The pair is jointly invariant under real orthogonal conjugation. Conjugate both by the same independent Haar orthogonal matrix. By Theorem 9(ii) the pair is then free in first order from the fixed complex active-coordinate projection, which has deterministic traces including transposes. This gives joint freeness of the three complex matrix variables. Only the first-order trace conclusion is used.

Expand a real centered multiplier as a centered complex-linear diagonal matrix constant on active and inactive coordinates, plus a multiple of active-coordinate conjugation. In a cyclic alternating trace, move conjugations to the right. Odd parity has real trace zero since an antilinear map anticommutes with multiplication by $i$. For even parity the projection variables in the complex trace are $N_0$ and its transpose. At each conjugating factor split the active projection into a centered part and a scalar. Whenever the scalar removes a separating diagonal factor, the neighboring projection variables are of opposite types, because the conjugation switched them. All resulting cyclic products of centered factors have zero limiting normalized trace by joint freeness. Normalized real trace of a complex-linear term is the real part of its normalized complex trace. The noncyclic alternating rule follows by cycling and centering adjacent factors from the same algebra inductively. For a scalar times a single centered variable use its zero trace. This proves the first property. The trace statements on squared products follow by successively replacing adjacent equal middle factors by their second moment plus a centered part. The centered term gives zero in the alternating trace.

For the second property the expectation of the word commutes with $O(k)$ on active coordinates, all inactive unitaries and global conjugation. Hence it is scalar on each of the three real sectors (the two equivalent active copies are separated by conjugation). The scalar on each tends to zero by inserting its sector projection in the normalized trace and applying the first property. Matrix elements concentrate by Haar concentration since fixed products of bounded factors have bounded Lipschitz constants. The trace statements also hold in probability by the same concentration.

For the last property take the frame and the projection from disjoint columns of one Haar unitary. The expectation of a compressed word is complex scalar by frame right invariance, and real by conjugation symmetry. This scalar is its expected real trace against $(1-P_0)$ divided by the dimension of that complement. For the alternating word this tends to zero since both boundary factors are centered multipliers. For the square in (5), the trace against $N_0$ vanishes by the same middle-factor calculation, leaving exactly the stated scalar. Each fixed real bilinear entry concentrates with tails $\exp(-\Omega(m))$ for fixed error, by Haar concentration. Constant-mesh nets on both unit spheres of the frame coefficient space have size $\exp(o(m))$ by volume comparison, yielding operator norm convergence. All of this is uniform for bounded fixed degrees and converging dimension fractions.

We also use the high-probability bounded inverse
\[
            \|(\mathbf1-B_0 N_0)^{-1}\|=O(1) . \tag{6}
\]
Indeed by the Haar edge in spectrum.md, the compression of $A$ to $P_0$ has top eigenvalue bounded below $\sigma$ by a fixed gap with high probability. If $u-B_0N_0 u=e$, then $L N_0 u=P_0 u-p e$. Applying $P_0 L^{-1}$ shows
$c P_0(A-\sigma)P_0 u=-p P_0 L^{-1}e$, giving $\|P_0u\|\le C\|e\|$. Then $\|N_0u\|\le C'\|e\|$ and the defining equation bounds $\|u\|$. The transpose order $1-N_0 B_0$ has the same bound by real adjoint. We will use **finite** geometric expansions with these bounded inverses for the remainders. Operator-norm convergence of an infinite power series is not assumed.


## 3. The target word statistics

Under the true experiment, for each fixed real linear combination $h'$ of (3) let $a$ denote the identical linear combination of the $\ell_w$. The empirical complex laws of $\sqrt m (U h')_i$ on the two sets of rows have the following asymptotic descriptions:
\[
\begin{array}{ll}
 S^c: & \mathcal N_{\mathbb C}\left(\|(1-P)h'\|^2/(1-p)\right),\\[2mm]
 S: &\displaystyle
 \frac1p\mathcal N_{\mathbb C}\left(\frac{\|P h'\|^2-(1-p)q a^2}{p}\right)
 -\frac{1-p}{p}\mathcal N_{\mathbb C}\left(\frac{\|P h'\|^2-q a^2}{p}\right).
\end{array} \tag{7}
\]
Here $\mathcal N_{\mathbb C}(v)$ denotes the centered circular normal of mean squared modulus $v$, including a point mass at zero if $v=0$. The displayed expressions mean weak approximation in probability, using the actual norms of the words, with vanishing negative rounding of a variance replaced by zero. The second row is written as a signed combination. We will only use the formula for the characteristic function. The appearance of the **same** functional $a$ for every word is important.

To prove this, first analyze the input subspace $P$ under the true tilt. The construction in Section 3 of spectrum.md gives
\[
 P=P_0+\frac{(1-P_0)u u^\dagger(1-P_0)}{\|(1-P_0)u\|^2}
\]
with $P_0$ independent Haar of rank $h-1$. The unit vector $u$ has the tilted sphere law with density proportional to $|u^\dagger A u|^n$ at total $n$. Choose its phase so that $u^\dagger A u$ is nonnegative real. By the beta calculations there its squared lengths on the three sectors tend to $r_i^*$ in (1), with active real and imaginary components orthogonal as real coordinate lists. Thus $u^\dagger B u\to\ell(B)$ for any fixed multiplier.

Conditional on $P$, before phase choice the law of $u$ is the coherent-state sphere density of the projected pair state at total $n$. In particular $|u^\dagger y|^2\to q$, and on any bounded subspace-dependent vector orthogonal to $y$ the squared overlap tends to zero. Indeed its mean in a unit direction is one plus the expected occupation divided together by $n+h$, by the sphere resolution with one extra particle. In the bulk all mean occupations are $o(m)$ uniformly by the fixed top gap and Section 4 of spectrum.md: each prior geometric-type count has a bounded mean, reweighted by a factor at most $O(\sqrt m)$ there. The top overlap follows from the first two sphere moments and concentration of the top number.

Moreover our phase convention makes $u^\dagger y$ real up to $o_P(1)$. One direct verification is to use Section 1 of [feedback.md](feedback.md). In a Takagi basis of the compression write $A_1=y^\dagger u$. The product $A_1^2 u^\dagger A u$ equals $d_1|A_1|^4+A_1^2 H$ in that calculation, converging to the positive real constant $\sigma(q^2+qx/(\rho+p))$. This conclusion is phase independent. Choose the sign of $y$ for now so $u^\dagger y\to\sqrt q$. All squared and empirical circular statistics below are unaffected by a sign choice, as can also be seen by using both signs in the estimates. In particular the top sign is the only use of the auxiliary $u$ in defining the words. Up to sign they are functions of the plane alone.

We show that
\[
                     u^\dagger h_w=\sqrt q\,\ell_w+o_P(1).
 \tag{8}
\]
Put $z=Nh_\emptyset$. By (4),
\[
 z=(1-N_0 B_0)^{-1}\big[(1-N_0)u\,a_0\big]+o_P(1),
 \qquad
 a_0=\frac{1-p}{\|(1-P_0)u\|^2}\,
                  u^\dagger(1-N_0)h_\emptyset .
\]
Here and below complex scalar multiplication of a starting vector is **inside** subsequent real-linear maps. The equation follows by substituting $h_\emptyset=B_0 z+o_P(1)$ into $z=N h_\emptyset$ and keeping $N-N_0$ explicitly. The scalar is bounded with high probability by sphere concentration of the denominator at $1-p$.

For any fixed word tests, expand the inverse through $J-1$ terms with the remainder $(1-N_0 B_0)^{-1}(N_0 B_0)^J$. When applied to $(1-N_0)u$ or $(1-N_0)i u$ the remainder vanishes in probability in the iterated limit $m\to\infty$ then $J\to\infty$. To see this, the normalized real trace of the squared product before the inverse is bounded in the limit by $C\chi^J$ by Section 2 and bounded norm of $1-N_0$. The same bound up to a constant holds for expected squared norms at any deterministic unit vector, by the invariances used there: each scalar block of the expected positive operator is bounded by its normalized trace divided by the corresponding limiting dimension fraction. Traces converge also in expectation at each fixed $J$ by boundedness. Use independence of $u$, (6) and Markov. This argument covers a bounded random complex coefficient by splitting its two real components.

For the finite expansion, by the second property in Section 2, all matrix elements between $u,i u$ with a nonempty alternating string of $N_0$ and centered multipliers that starts and ends in $N_0$ vanish in probability. Deterministic multipliers on the extreme left and right can also be included by absorbing them into the vectors, which are independent of $P_0$. In particular $u^\dagger z=a_0+o_P(1)$, so $a_0=\sqrt q+o_P(1)$ since $Pu=u$ implies $u^\dagger z=u^\dagger h_\emptyset$.

Now evaluate $u^\dagger B_j N B_{j-1}N\cdots N B_1 z$ for any fixed centered $B_i$. In each $N$ use
\[
               N=N_0+\frac{1-p}{\|(1-P_0)u\|^2}
                               (1-N_0)u u^\dagger(1-N_0).
\]
The second summand splits the matrix element into shorter elements between $u,i u$, with endpoint factors $1-N_0$. In every resulting element all terms containing $N_0$ vanish by the preceding alternating-string rule. This is because consecutive projection variables are always separated by a centered multiplier, including at the join with the expansion for $z$. The terms surviving use the rank-one summand at each split, drop both endpoint $N_0$ factors, and keep just the constant from the expansion for $z$. Starting with real $\sqrt q$ the successive scalars are asymptotically real since $u^\dagger B_i u\to\ell(B_i)$. Thus their product gives (8), including $\ell(B_0)=1$ by (4). This also proves $\sqrt q\,y^\dagger h_w=\sqrt q\,\ell_w+o_P(1)$ by the negligible overlap on the directions perpendicular to $y$. For that application fix either plane-dependent top sign before drawing the conditional $u$ and use absolute errors, which are insensitive to the sign.

Finally the outside frame is uniform, giving the first row of (7). For the inside frame apply exactly the symbol substitution in Section 5 of spectrum.md to the vector $P h'$ in place of the top direction. For clarity, on a coherent measurement symbol at unit vector $v$ the image of $P h'$ has distribution
\[
               (u^\dagger h')v+
       \sqrt{\|P h'\|^2-|u^\dagger h'|^2}\,\xi
\]
with $\xi$ uniform orthogonal to $v$ and $u$ drawn with the conditional sphere law on the plane (before phase fixing). Only the modulus of its scalar coefficient matters for absolute moments. That modulus squared tends to $q a^2$ by (8). This conditional statement holds in the required mean over planes by boundedness, and holds for either plane-dependent sign. The substituted site moments of $\sqrt h\,v_i$ are those of $p^{-1}\mathcal N_{\mathbb C}(p)-(1-p)p^{-1}\mathcal N_{\mathbb C}(0)$; they factor for distinct fixed sites as proved there. Adding the orthogonal Gaussian noise and scaling by $\sqrt{m/h}$ gives the second row. The second-moment proof for empirical moments uses the same two-site calculation, and unbalanced moments vanish by independent output row phases, also giving circular symmetry in the empirical limit. The Gaussian combinations have determinate moments and tight variances. Equivalently pass to subsequences with converging norm parameters in the compact bounded ranges. This proves (7) under the joint experiment. All arguments apply along every sequence of typical totals and click counts.


## 4. What forward access implies for the same words

Fix the private coins of an algorithm, or include them in its transcript. Orthogonalize as in queries.md. After obtaining the output, enlarge the input query space so that it is a direct sum of a complexified real active subspace and an inactive complex subspace. Include the active real and imaginary parts of all query columns and their inactive components. This costs at most a constant multiple of the original number of queries and can be done by Gram–Schmidt from the known columns, adding new forward queries. The extended space is invariant under every $B$. Use input frame $X$ on it and output frame $Y=UX$, with $d=o(m)$ columns. We may assume at least one column. The whole action on the remaining spaces is still Haar conditional on the transcript, including the proposed mask. Use on the input complement coordinates respecting the real active structure. On the query coefficient space let $B_X=X^\dagger B X$ as a real-linear operator. It acts on three orthogonal real sectors, with the same scalar values as $B$, since the extended space reduces those sector projections.

Two uniform facts about $Y$ will be used. The empirical coordinates of $\sqrt m Yv$ converge weakly to standard circular normals for **every** unit $v$ in the coefficient space, uniformly in bounded Lipschitz tests with fixed bound and Lipschitz constant. The same holds for any two orthogonal complex unit directions, with independent circular normal limit. Here and below these uniform approximations hold with probability tending to one. In the original adaptive order the output columns are a Haar frame by the conditional Haar rule; the final frame can be changed by a right unitary without affecting the assertions, and a random number of columns can be padded to a fixed $o(m)$ upper bound. For fixed directions the assertions follow by Gaussian sphere normalization or the fixed-row representation in cycles.md. Empirical averages of a fixed bounded Lipschitz test have bounded Lipschitz constant on the group by Cauchy–Schwarz over the rows, hence exponential concentration. Use fixed-mesh nets of size $\exp(o(m))$ on the directions and compact approximation of the tests on balls, with the tails bounded by the second moments. The approximations include convergence of second moments even on truncating subsets of rows in the sense of uniform integrability: the full empirical second moments equal the Gaussian limits, and one can first subtract the continuous bounded truncation of the second moment.

Consequently for every $S$ of the required size
\[
           M=Y^\dagger P_S Y,\qquad \eta\mathbf1\le M\le(1-\eta)\mathbf1
\]
for a fixed $\eta>0$ with probability tending to one. Indeed each of $S,S^c$ has positive fraction, and only a smaller fraction of coordinates in any direction can have scaled modulus near zero by the uniform Gaussian law. Let $J=[M(1-M)]^{1/2}$ and $N_X=(M-p)/(1-p)$. Conditional on the transcript, in the input splitting $X\oplus X^\perp$,
\[
       P=\begin{pmatrix}
           M&J W^\dagger\\ W J&P_0+W(1-M)W^\dagger
         \end{pmatrix}. \tag{9}
\]
Here $P_0$ is a uniform complex projection of rank $h-d$ on the remaining $m-d$ dimensions and $W$ a uniform $d$-frame in its complement. This follows by the projection identity $P^2=P$ and invariance under the complement isometry. Explicitly $W$ is the normalized lower block of $P X$ after right multiplication by $J^{-1}$, and the remaining eigenvalues of the lower diagonal block off $W$ are zero or one. This proves (9) with exactly the Haar law in Section 2, independently of the numerical values in $M$.

Write the components of $h_w$ in (9) as $\theta_w,u_w$. On any candidate sequences with the required top gap and eigenvalue limit, with errors tending to zero in probability in the sense explained below,
\[
             W^\dagger u_w=o(1),\qquad
             \theta_{Bw}=B_X N_X\theta_w+o(1). \tag{10}
\]
Here the first identity is the important one. We prove it uniformly for bounded words built on (4). Let $B_{0,\perp}$ be the restriction of $B_0$ to $X^\perp$. Project the last equality of (4) to that space. With $N_0$ as in Section 2 there, we get
\[
      u_\emptyset=(1-B_{0,\perp} N_0)^{-1} B_{0,\perp} W f_0+o(1),
       \qquad
      f_0=\frac{J\theta_\emptyset+(1-M) W^\dagger u_\emptyset}{1-p}.
\]
The coefficient is uniformly bounded. Use (6) and a finite expansion through $j-1$ of the inverse. The operator norm of the remainder applied to $B_{0,\perp}W$ is at most $C(\sqrt{\langle B_0^2\rangle\chi^j}+o_P(1))$ by (5). Each retained term is an alternating word starting and ending in centered multipliers applied to $W f_0$, so its compression back to $W$ vanishes in norm by Section 2. This proves $W^\dagger u_\emptyset=o(1)$ after increasing $j$.

More generally each $u_w$ is approximated to arbitrarily small fixed error with high probability by a finite sum of such words times $W$ applied to bounded coefficient vectors. Indeed for the next letter the exact lower component is
\[
       B_\perp N_0 u_w+
       B_\perp W\,\frac{J\theta_w+(1-M)W^\dagger u_w}{1-p},
\]
which preserves this approximation property by bounded norms. This proves the first conclusion for every fixed word and the second follows from the upper component in (9). The assertions hold outside events of vanishing probability **without** conditioning on success of the algorithm in obtaining the outlier. More formally, one can take a sequence of events of probability tending to one on which the countably many fixed-word Haar estimates hold with errors tending to zero, by a diagonal selection. Along any sequence in those events satisfying the required eigenvalue and size limits the deterministic norm arguments above apply.

For any fixed real linear combination $h'$ with corresponding coefficient vector $\theta$, (10) and (9) imply
\[
      Y^\dagger P_S U h'=M\theta+o(1),\qquad
      Y^\dagger P_{S^c} U h'=(1-M)\theta+o(1).
 \tag{11}
\]
The projections onto the spans of $P_S Y$ and $P_{S^c}Y$ in the two blocks are therefore $P_S Y\theta+o(1)$ and $P_{S^c}Y\theta+o(1)$ in norm. The residuals are uniform in the respective orthogonal complements given the input subspace projection $P$ and the transcript. Indeed independent rotations within those complements leave $P$, the transcript and $S$ fixed, and rotate the images of these plane-dependent words. One may choose the sign using only the input projection. If a different sign is used the tests apply to both choices.

It follows that in each block the empirical characteristic function of $\sqrt m U h'$ equals that of $\sqrt m Y\theta$ in the block times a circular Gaussian characteristic function, up to $o_P(1)$ at fixed arguments. The Gaussian variance is the squared residual norm divided by the limiting block fraction. To see the approximation, couple the uniform residual to a standard complex Gaussian in the block projected off at most $d=o(m)$ dimensions, then normalized. Removing these dimensions and normalizing causes vanishing empirical mean squared difference at the scaled coordinates, by the Gaussian norm law. Independent Gaussian coordinates added to the fixed offsets give the stated characteristic function by bounded variance. The same diagonal selection as before applies at all rational frequencies and words. This conclusion requires no concentration of the mask selected by the algorithm.


## 5. Consequences of a nonvanishing overlap

Suppose the two joint laws of $U,S$ have nonvanishing overlap on a subsequence. Their common subprobability measure (pointwise minimum of densities) then has mass bounded below. One can therefore choose a sequence of algorithm runs with all the typical properties used above for **both** laws. For precision about this step, select events of probability tending to one using countably many rational word combinations and characteristic-function arguments in (7), (10) and (11), increasing the finite list sufficiently slowly. Use the common subprobability measure and disintegrate over $U,S$ for the private transcript. The subprobability of violating either side's events is $o(1)$ by domination. Include the size and top eigenvalue limits in this selection. Pass to further subsequences so all inner products of the bounded vectors in fixed words converge (including sector projections and products with $N_X$ as needed). By continuity the limits hold for all fixed real linear combinations. This reduces the rest to deterministic constraints.

For a combination $h'$ set $\gamma=\sqrt q\,a$ with $a$ as in (7). Let $\mu_c,\mu_b$ denote limiting empirical coordinate laws of $\sqrt m Y\theta$ on $S,S^c$ respectively, passing to a subsequence if needed. Write $u_c=\lim\|P_S Y\theta\|^2$, $u_b=\lim\|P_{S^c}Y\theta\|^2$. The full frame law gives a circular Gaussian of variance $u_c+u_b$. By (7) and (11), dividing out the Gaussian characteristic functions of the residuals gives
\[
 \begin{split}
 \widehat\mu_b&=\widehat{\mathcal N}_{\mathbb C}(u_b/(1-p)),\\
 p\widehat\mu_c
   &=\widehat{\mathcal N}_{\mathbb C}((u_c-(1-p)\gamma^2)/p)
         -(1-p)\widehat{\mathcal N}_{\mathbb C}((u_c-\gamma^2)/p).
 \end{split} \tag{12}
\]
Here a hat on a variance means the Gaussian characteristic function, evaluated at a common frequency, formally $\exp(-v|\xi|^2/4)$ even before knowing the sign of $v$. If $\gamma\ne0$, the smaller variance on the right must be nonnegative since the left side is bounded. Now $p\widehat\mu_c+(1-p)\widehat\mu_b$ is the single Gaussian characteristic function of the full frame. By linear independence of the exponentials in $|\xi|^2$, the smaller variance must equal $u_b/(1-p)$ and the larger $u_c+u_b$. When $\gamma=0$ a positive mixture of the two exponentials must again be one exponential, so both variances agree. We have proved in particular
\[
             \lim(\theta,N_X\theta)=\frac{u_c-p(u_c+u_b)}{1-p}
                                         =\gamma^2. \tag{13}
\]

Form a real Hilbert space of limiting vectors, taking formal finite linear combinations with the limiting real inner products, quotienting out zero norm and completing. One may include the query coordinate vectors of (10) and their images by every fixed product of $N_X$ and the three sector projections in the diagonal selection. These uniformly bounded real operators therefore act on the resulting space, preserving self-adjointness and the sector projection identities. Denote the limiting $N_X$ by $T$, and still write $B$ for the multipliers. Let $\mathcal K$ be the closed **real** span of the word coefficient vectors. By (10) it is invariant under every $BT$ with centered $B$. By (13) the prescription $\theta\mapsto\gamma$ is a bounded nonzero real linear functional on $\mathcal K$, well-defined because of the boundedness of $T$. Equations (3), (7) and (13) give
\[
       (\theta,T\theta')=\gamma(\theta)\gamma(\theta'),
       \qquad \gamma(BT\theta)=\ell(B)\gamma(\theta)
                 \quad(\theta,\theta'\in\mathcal K,\ \langle B\rangle=0).
 \tag{14}
\]
The first uses real polarization.

Let $z\in\mathcal K$ represent the functional by the scalar product and put
\[
         F=\|z\|^2>0,\qquad e=z/\sqrt F,\qquad v=T e/\sqrt F,\qquad R=\|v\|^2 .
\]
Then $(e,T e)=F$. Since $Bv\in\mathcal K$, (14) implies
\[
        (v,Bv)=\gamma(Bv)=\ell(B)
\]
for every centered $B$. It follows that the squared norms of the three real components of $v$ are
\[
                       \|v_i\|^2=r_i(R+D_i).
\]
Indeed the difference from $r_i^*$ is orthogonal to all centered triples and the sum is $R$. In particular $R\ge \max_i(-D_i)$. By Cauchy–Schwarz on $\mathcal K$,
\[
 F\ge \sup_{\langle B\rangle=0}
       \frac{\ell(B)^2}{\sum_i r_i (R+D_i)B_i^2}
       = \mathcal F(R):=R-\left(\sum_i\frac{r_i}{R+D_i}\right)^{-1}. \tag{15}
\]
For the equality use $\ell(B)=\sum_i r_i(R+D_i)B_i$ on centered multipliers. In the weighted scalar product on the triples project the constant one off the normal vector with coordinates $1/(R+D_i)$. At a zero denominator the value is $R$ by taking $B$ constant on the positive weights and enforcing centering with a zero-weight coordinate. This is the continuous limit.

## 6. Two-coordinate entropy obstruction

First $F\le p$. Indeed for any unit direction of $\mathcal K$ the limiting law of its queried coordinates on $S^c$ is Gaussian of variance $1-\gamma^2$ by (12)–(13). It is dominated as a measure by the standard complex Gaussian divided by $1-p$, since this holds for the empirical subsample relative to the full frame. The variance cannot vanish, and comparing densities at zero gives $\gamma^2\le p$. Pass to the unit direction $e$ by continuity. The function $\mathcal F$ in (15) is strictly decreasing on its domain by Cauchy–Schwarz in the derivative (the $D_i$ are nonconstant), and $\mathcal F(1)=p$ since $\sum_i r_i/(1+D_i)=1+\rho$. Thus $R\ge1$.

The stronger constraint uses two coordinates. Approximate $e$ by unit finite word combinations. In the actual query coefficient spaces take a corresponding complex unit vector $e_m$ and its image under $N_X$ orthogonalized against $e_m$ and normalized. These are complex orthogonal since $N_X$ is Hermitian. Their full empirical coordinates in $Y$, scaled by $\sqrt m$, approach two independent standard circular Gaussians. The squared norm before normalizing the second vector tends, in the limit of the approximations, to
\[
                     F R-F^2>0 .
\]
By (12) and uniform integrability from Section 4, on taking subsequences and then passing to the approximation limit, the empirical law on $S^c$ gives two complex variables $(\xi,\eta)$ with
\[
 \xi\sim\mathcal N_{\mathbb C}(1-F),\qquad
 \mathbb E\bar\xi\eta=-\sqrt{F(R-F)},\qquad
 \mathcal L(\xi,\eta)\ \le\ \frac{1}{1-p}\mathcal N_{\mathbb C}(1)^{\otimes2}.
 \tag{16}
\]
For the cross moment, the second moment matrix in the unread rows here means the rows outside $S$, with coefficient-space operator $(1-M)/(1-p)=1-N_X$. Applying this to the two directions gives the stated negative inner product. The limit can be taken using a slow diagonal sequence of the finite combinations. Uniform integrability of the squared moduli suffices also for the mixed moment by Cauchy–Schwarz.

Relative entropy to the product standard normal is at most $-\log(1-p)$ by domination. Its first-coordinate term is $-F-\log(1-F)$. The conditional term is at least $F(R-F)/(1-F)$: divergence to a standard circular normal bounds the squared absolute mean from below in the sense $D(\nu\|\mathcal N_{\mathbb C}(1))\ge|\mathbb E_\nu z|^2$, by translating the normal to that mean. Apply this conditionally, then Cauchy–Schwarz with $\xi$. This lower bound is **strict** here. Equality would require a unit-variance circular normal with a nonzero translated mean for a positive measure of $\xi$ values by the cross moment. Its likelihood against the standard normal is unbounded for each such $\xi$, inconsistent with (16) and the positive first-coordinate density. We get
\[
             (R-1)\frac{F}{1-F}
                <\log\frac{1-F}{1-p}\le \rho-(1+\rho)F. \tag{17}
\]

Finally (15) contradicts (17). Put $d=1+\rho,\ h_0=R-1\ge0,\ a_0=1+s,\ b_0=d(1-\rho+2s)$, $K=1+d h_0$, $A_0=a_0+b_0 h_0$. Substitution of (1) into (15) and cancellation gives
\[
                  \mathcal F(R)=p\,\frac{A_0}{A_0+h_0 d K}.
\]
For example the sum of the two active reciprocals including their weights is $\alpha(R+(s-\rho)/d)/[(R+(s-\rho)/d)^2-s(1+s)/d^2]$. Our parameter condition is $2s>\rho(3+\rho)$, hence $a_0\ge d(d+1)/2,\ b_0\ge d^3$. We claim
\[
      h_0\frac{\mathcal F(R)}{1-\mathcal F(R)}
                 \ge \rho-d\,\mathcal F(R).
\]
At $h_0=0$ both sides are zero. Otherwise, after cancelling positive factors this reads
\[
 A_0^2+(h_0-1)d K A_0-h_0 d^3 K^2\ge0 .
\]
In ascending powers of $h_0$ the coefficients are
\[
 a_0(a_0-d),\quad
 (2a_0-d)b_0-(d-1)d a_0-d^3,\quad
 b_0^2-(d-1)d b_0+d^2 a_0-2d^4,\quad
 d^2(b_0-d^3).
\]
They are increasing in the parameters that occur on the stated range. The middle two at their lower endpoints equal $d^2(d^2-1)(d-1/2)$ and $d^3(d-1)(d^2-1/2)$ respectively. All are nonnegative. Increasing $\mathcal F(R)$ to $F$ preserves the claim, contradicting the strict inequality (17).

This proves vanishing joint overlap. Since the two joint laws have the same network marginal, their TV distance is the Haar mean of the conditional TV distances, proving the asserted convergence in Haar probability.


## 7. Interleaving forward products with row reads

**Further analytic consequence.** The same conclusion holds with $o(m)$ arbitrary adaptive forward products and $o(m)$ adaptively selected **row reads**, in any order. More generally allow reverse queries interleaved in any order, provided the raw reverse directions on a run are all contained in one member of a predetermined family of $\exp(o(m))$ complex subspaces of dimensions uniformly $o(m)$. The selected member may depend on the entire run. Arbitrary private coins remain allowed. Row queries are included by taking all coordinate subsets of size at most the budget, since the binomial sum is subexponential. An analogous dictionary of input columns with arbitrary reverse queries is not asserted here.

First, under the target law, for each fixed word $h_w$, both $P_S U h_w$ and $P_{S^c} U h_w$ have projections of norm $o_P(1)$ simultaneously on all subspaces in the prescribed family. In fact their empirical scaled squared moduli have uniformly vanishing tails in probability by (7) and its empirical second-moment calculation (or use fourth moments). The distribution of the vectors up to sign is invariant under independent output row phases since $P$ and $S$ do not change. Apply those phases independently. Truncate coordinates of magnitude above $M/\sqrt m$ for a fixed large $M$, losing arbitrarily small total norm with arbitrarily high probability. For the remaining vector the inner product with a fixed unit vector has exponentially small probability of exceeding any fixed positive threshold by the independent bounded summands inequality: the sum of squared bounds is at most $M^2/m$. Unit-sphere nets of fixed mesh in the prescribed spaces have total size $\exp(o(m))$, proving the claim by first fixing the truncation and then increasing it.

Orthogonalize the queries in chronological order, omitting dependent ones. As before, extend by forward queries so the final input space reduces all the multipliers. Keep the chronological orthonormal output frame and write its forward and reverse columns as $Y_F,Y_R$. Under the algorithm the columns of $Y_F$ can be coupled in **operator norm** up to $o_P(1)$ to an initial segment of independent circular Gaussian columns of covariance $\mathbf1/m$. Indeed for a fresh forward output project the next such column $g$ off the entire history frame and normalize. The new length differs from one by $o_P(1)$ uniformly over the choices by the Gaussian norm tails since the history has dimension $o(m)$. In history coordinates the discarded coefficients are conditionally independent standard circular Gaussians scaled by $1/\sqrt m$. To bound the operator norm of the matrix of all discarded columns, fix an upper bound $d_*=o(m)$ on the final history size. For each successive forward column, pad its initial history coefficients by new Gaussians to size $d_*$ and presample more columns if the process stops early. The used entries, in the full chronological row indexing and **forward-column** indexing, are prefixes of independent Gaussian columns of possibly different lengths fixed before each new column. For any two fixed unit vectors of length $d_*$ the bilinear form of this padded matrix with unused entries zeroed has sub-Gaussian tails at variance scale $1/m$. Indeed condition successively and use the Gaussian moment generating function, with variance contribution at column $j$ at most the squared right-vector entry divided by $m$. Real and imaginary parts obey the same bound. Fixed-mesh nets of size $\exp(o(m))$ prove the asserted vanishing norm, since the history columns are orthonormal. The normalization adjustments on the new directions have norm bounded by the maximal length error. This proves the coupling without assuming that the reverse choices are fixed before seeing forward answers.

In particular all the uniform Gaussian projection assertions of Section 4 hold for $Y_F$, by Gaussian concentration or equivalently by orthonormalizing a full $d_*$-column Gaussian matrix, which changes it by $o_P(1)$ in operator norm by the Gaussian norm law and a sphere net. Also the operator norm of its projection onto **every** prescribed subspace is $o_P(1)$ by the same nets and the fixed bilinear Gaussian tails. The actual reverse frame after orthogonalization is contained in the sum of the selected prescribed subspace and the forward span, by induction. It is orthogonal to the forward span, so its unit vectors are within $o_P(1)$ in distance of that prescribed subspace: they are normalized projections off the forward span of vectors in the latter, and the discarded fractions are uniformly $o_P(1)$.

Two technical details allow the rest of the proof to apply.

* The frame $Y=(Y_F,Y_R)$ need not have $M$ bounded away from zero and one. Nevertheless (9) holds with spectrum in $[0,1]$. For a zero eigenvalue of $M$ take the corresponding extra column of $W$ in the fully included part of the lower projection, and for an eigenvalue one take it from the fully excluded part. This gives (9) by counting the remaining ranks, since $h,m-h\ge d$. Equivalently construct such a block matrix and conjugate by a uniform complementary unitary, which is the unique invariant law given $M$ by transitivity. No inverse of $M$ is needed for (10). The projection statement following (11) continues to hold since the exact correction to $P_S Y\theta$ in the projection is $P_S Y M^+ J W^\dagger u_w$, where $+$ denotes the Moore–Penrose inverse, and $\|P_S Y M^+ J\|\le1$ by diagonalizing $M$. The analogous bound holds outside. Conditional uniformity of the remaining orientations holds as before, with at most $d$ dimensions removed per block.
* In the overlap selection in Section 5 the true simultaneous small projections and the algorithm's subspace bounds imply that $Y_R^\dagger U h_w$ and $Y_R^\dagger P_S U h_w$ are $o(1)$. Thus both $\theta_w$ and $N_X\theta_w$ have reverse-coordinate parts of vanishing norm, by (11). The full-frame Gaussian limits needed for (12) therefore follow from $Y_F$ alone. The two-coordinate laws used in (16) likewise involve only unit combinations of $\theta_w$ and their images under $N_X$, with the limiting orthogonalized norm bounded below. Each such direction is within $o(1)$ of a forward-coefficient direction for the fixed combinations, and the slow diagonal selection preserves this. Operator norm closeness gives vanishing scaled empirical mean squared error, enough for both the weak limits and second moments.

Thus (13)–(17) still contradict nonvanishing overlap. The argument leaves arbitrary interleaved reverse directions open. Independently, [queries.md](queries.md) treats arbitrary adaptive reverse products when there are no forward products.

