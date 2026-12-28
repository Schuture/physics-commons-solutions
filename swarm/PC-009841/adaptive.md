# A sharp query order for detecting a true mask

**Proved analytically.** In the region $\alpha(3+\rho)<2$ it takes order $\log m$ adaptive queries to distinguish a true mask from an independent one with constant advantage. Each query can be a matrix-vector product with $U$ **or** $U^\dagger$, with exact complex answers. This also gives a sampling obstruction for sequential algorithms that can recompute each bit probability with few queries. It allows many more than $\log m$ queries across the whole mask. No such access restriction is imposed by PC-009841.

Here is the lower bound, including its uniformity. Take $n/m\to\rho>0,\ k/m\to\alpha>0,\ h/m\to p=\rho/(1+\rho)$ with $n$ even. Give the procedure $n,h$ and the exact mask $S$ of size $h$. Compare

* ordinary Haar $U$,
* Haar $U$ conditioned on this exact output in the $n$-particle experiment, with likelihood $L_{n,S}$ as in [twocopy.md](twocopy.md).

For some $c>0$ depending only on $\rho,\alpha$, the TV distance of transcripts of **any** measurable classical procedure with at most $c\log m$ adaptive queries is $o(1)$. Random coins and arbitrary postprocessing are allowed. The lower bound works on both sides of the transition. It also applies to the joint experiments $\mathsf P,\mathsf Q$ with the usual random totals and masks, since their $(n,S)$ marginals agree and the required ratios hold with probability tending to one. The matching upper bound below the transition follows from [spectrum.md](spectrum.md) and is given in Section 5.

The main issue for the lower bound is that the likelihood given earlier answers need not be a low-degree polynomial. We keep sectors according to the number of particles already matched across the revealed directions. A single new query can increase the useful cutoff by a constant factor. The key estimate concerns an additional **random** direction in either remaining space. Even after a moderate postselection, its matrix elements at small photon counts are close to their Haar averages, relative to the natural occupation weights.

## 1. Transcript as a contraction

Orthogonalize and pad to a fixed number of matched directions. A new forward query specifies a unit vector in the remaining input space, with image uniform in the remaining output space under Haar. A reverse query exchanges the roles. The unknown complement is still a Haar isometry given the transcript, by induction. This applies conditionally on any private coins.

Let $D_N(d)=\binom{N+d-1}N$, $D=D_n(m)$. Use the two density operators $I,M$ in twocopy.md and fix purifications with separate ancillary spaces. After $i$ matches write the purifications in the two occupation bases of the matched modes. The coefficient vectors $a_r,b_r$ for multi-index $r$ have $n-|r|$ particles on the respective $d=m-i$ remaining modes, as well as the ancillas. Put
\[
 v_l=\sum_{|r|=l}a_r\otimes\overline{b_r},\qquad
 Z_i=\sum_{l=0}^n \frac{D}{D_{n-l}(d)}\|v_l\|^2 .
\]
Then $Z_i=\mathbb E_{\rm Haar}[L_{n,S}\mid\text{transcript}]$. Indeed the complementary Haar action removes cross terms between different $l$ by global phase. Within each sector Schur orthogonality pairs complement matrix entries with a factor $1/D_{n-l}(d)$, giving exactly the squared norm of this contraction. In particular $Z_i$ is nonnegative of expectation one and $Z_0=1$. Exchanging the two states conjugates and swaps the contraction, with no effect on its norm.

Assume the next direction $x$ on the first side is specified and its mate $y$ on the second is uniform. Use the exchange just described for a reverse query. In $v_l$ expand the first remaining factor in occupations $t$ along $x$ and write $v_{lt}$ for the coefficients. Set
\[
 N=n-l,\qquad R=N-t,\qquad
 w_{lt}=\frac D{D_N(d)}\|v_{lt}\|^2 .
\]
The first factor of $v_{lt}$ now has $R$ particles and the second has $N$. The weights sum to $Z_i$, and summing just over $t$ gives its old term at $l$.

For two indices $(l,t),(l',t')$ with $R=N-t=N'-t'$, define
\[
 E_{tt'}(y)=|t_y\rangle\langle t'_y|\otimes\mathbf1_{\operatorname{Sym}^R(y^\perp)},\qquad
 F_{lt,l't'}(y)=\frac{\sqrt{D_N(d)D_{N'}(d)}}{D_R(d-1)}
 \langle z_{lt},(\mathbf1\otimes\overline{E_{tt'}(y)})z_{l't'}\rangle ,
 \qquad z_{lt}=\frac{v_{lt}}{\|v_{lt}\|},
 \tag{1}
\]
where the operator is identity on ancillas and zero-weight indices can be omitted. This uses the usual orthogonal decomposition by occupation of a single mode, with normalized occupation vectors. The new term of $Z_{i+1}$ at matched total $n-R$ is exactly
\[
 \sum_{l+t=l'+t'=n-R}\sqrt{w_{lt}w_{l't'}}\,F_{lt,l't'}(y).
 \tag{2}
\]
This follows by extracting $t'$ or $t$ particles on the second side as well and then squaring the sum. Haar expectation of $F$ is one on the diagonal and zero otherwise by irreducibility and phase invariance. Its Haar $L^1$ norm is at most one by Cauchy–Schwarz between the two diagonal terms. In the estimates below conjugating all second-side spaces just replaces a uniform direction by its conjugate.

## 2. A conditional two-copy bound

For
\[
 L=\lfloor m^{1/100}\rfloor,\qquad
 l+t\le L,\quad w_{lt}\ge m^{-10},\quad i=O(\log m),
\]
let $\sigma$ be the normalized reduced density of $z_{lt}$ on its $N$-particle second side, undoing conjugation. We show that for its trace-one $j$-particle reduction $\sigma_j$,
\[
 \binom Nj^2\operatorname{tr}\sigma_j^2
 \ \le\ \frac{[C m(L+j)]^j}{(j!)^2},\qquad 0\le j\le\lfloor m^{1/4}\rfloor . \tag{3}
\]
Constants here and below are uniform in the specified directions and the history.

In fact with $B$ the previous second-side full state ($I$ or $M$), let $B_l$ be its unnormalized reduction to the remaining modes after requiring total $l$ in the revealed modes. Then
\[
                \sigma\le \|v_{lt}\|^{-2} B_l\le e^{C L} B_l .
\]
The contraction defining $\|v_{lt}\|^2\sigma$ uses on the revealed indices the Gram matrix of first-side coefficients at $l,t$. This operator is positive with trace at most one, proving the first inequality also after tracing the second ancilla. The second uses $D/D_N(d)\le e^{C(i+l)}$ by the consecutive dimension ratios and the weight lower bound.

For either full state $B$, its two-copy spin tail satisfies
\[
                 \Pr_{p_B}(J\ge u)\le C m^C e^{-c_0 u^2/m}.
\]
Indeed Sections 2–3 of twocopy.md bound $f_B(\cosh z)$ by $C m^C e^{Cmz^2}$ for $0\le z\le c_1$. Use (3) there with $z=c_2 u/m$ for sufficiently small $c_2$, as $u\le n$. For the reduced state, total spin of two copies is the sum in the sense of angular momentum addition of the spins on the revealed and remaining modes. With $l$ particles per copy on the revealed modes their spin is at most $l$. A remaining spin at least $u$ forces full spin at least $u-l$. More explicitly, restrict to total $2l$ particles on the revealed modes and remaining spin $\ge u$. That subspace is contained in the full spin $\ge u-l$ subspace by the two-spin tensor rule (from multiplying the weight strings $-J,\ldots,J$). Imposing equal numbers on the two revealed colors only takes a subspace. The density domination and the full tail bound thus give
\[
 \Pr_{p_\sigma}(J\ge u)\le
 \min(1,\exp(C L-c_3 (u-l)_+^2/m)).
\]
In particular $\mathbb E J^{2a}\le[C m(L+a)]^a$ for $a\ge1$, by integrating the tail. For instance $J^2$ is stochastically bounded by $C m(L+X)$ for a unit exponential $X$.

Finally apply the swap identity proved in [prior.md](prior.md) to $\sigma$. The left side of (3) is the expectation of the coefficient of $u^j$ in
\[
          (1-u)^{N-J}\sum_a\binom Ja^2 u^a .
\]
Bound its absolute value by summing $N^{j-a}\mathbb E J^{2a}/[(j-a)!(a!)^2]$. This gives (3) since $(j!)^2/[(j-a)!(a!)^2]\le\binom ja j^{j-a}$.


## 3. Relative accuracy in a new direction

For both indices satisfying the cutoffs in Section 2 with the same $R$ we claim
\[
               \|F-\mathbb EF\|_1=O(m^{-1/10}). \tag{4}
\]
All norms of functions here use normalized Haar measure. Realize the direction as $y=V e_1$ with $V\in U(d)$. On undoing the conjugation in (1), $F$ or its complex conjugate is a matrix coefficient of the action $A\mapsto V^{\otimes N}A(V^\dagger)^{\otimes N'}$ on maps between the two symmetric powers. The two matrices paired are a cross reduction $C_0$ of the unit vectors $z_{lt},z_{l't'}$ and
\[
        \sqrt{D_N(d)D_{N'}(d)}\,B_0,\qquad B_0=E_{tt'}(e_1)/D_R(d-1).
\]
Here the cross reduction traces out all factors other than the second particle space, using the same orthonormal basis of these factors for the two unit vectors. Its Hilbert–Schmidt norm is at most one.

### 3a. Low harmonic degrees

We give the details of this step, since ignoring the relative normalization in (1) would lose an exponential factor in $t$.

The irreducible sectors are indexed by $0\le j\le N,\ 0\le j'\le N'$ with $N-j=N'-j'$. For a matrix $X$ from the $j'$- to the $j$-particle space the embedding is given by
\[
 \mathcal A X=
 \sum_{|\mu|=j,|\nu|=j'}X_{\mu,\nu}\,
       (a^\dagger)^\mu a^\nu/\sqrt{\mu!\nu!}.
\]
Restrict $X$ to its traceless sector, meaning that its polynomial symbol
$\langle v^{\otimes j},X v^{\otimes j'}\rangle$ is killed by the complex Laplacian $\sum_b\partial_{v_b}\partial_{\bar v_b}$. This sector has dimension
\[
           r_{jj'}=D_j(d)D_{j'}(d)-D_{j-1}(d)D_{j'-1}(d)
\]
with $D_{-1}=0$, and is irreducible of highest weight $(j,0,\ldots,0,-j')$. Indeed the harmonic kernel has the stated dimension by adjointness to multiplication by $\|v\|^2$, and contains the highest weight line with disjoint first and last coordinates whose Weyl dimension is $r_{jj'}$. These dimensions telescope to the dimension of the full space. The squared Hilbert–Schmidt norm multiplier of the embedding on this sector is
\[
                      H=D_{N-j}(d+j+j').
\]
By equivariance it suffices to use the unit matrix element with all $j$ creations in coordinate 1 and $j'$ annihilations in coordinate $d$. The norm squared sums $\binom{b_1+j}j\binom{b_d+j'}{j'}$ over occupations $|b|=N-j$, giving the stated coefficient. This also establishes that all the embeddings are nonzero.

Let $\Theta$ be the Hilbert–Schmidt adjoint of $\mathcal A$ before the traceless restriction, and let $\Pi$ project onto the traceless sector there. By Schur orthogonality the squared $L^2$ contribution at $(j,j')$ is
\[
 \frac{D_N(d)D_{N'}(d)}{H^2 r_{jj'}}
       \|\Pi\Theta(C_0)\|_{\rm HS}^2\,
       \|\Pi\Theta(B_0)\|_{\rm HS}^2 . \tag{5}
\]
The constant sector, when present, is removed in $F-\mathbb EF$.

First, $\Theta(C_0)$ is the cross reduction to $j,j'$ particles multiplied by $\sqrt{\binom Nj\binom{N'}{j'}}$. This follows by splitting the symmetric tensors into $j$ particles and their complement, in which the partial inner product at occupation $\mu$ acts as $a^\mu/\sqrt{\mu!\binom Nj}$. Write the two split unit vectors as matrices $X,Y$ with rows the retained particles and columns all remaining systems. Then $\|XY^\dagger\|_{\rm HS}^2=\operatorname{tr}(X^\dagger X Y^\dagger Y)$ is bounded by the geometric mean of the two reduced purities by Cauchy–Schwarz. Thus by (3), for $j,j'\le J_0=\lfloor m^{1/4}\rfloor$,
\[
       \|\Pi\Theta(C_0)\|_{\rm HS}^2
         \le [C m(L+j+j')]^{(j+j')/2}/(j!j'!).
\]

Second, the symbol of $\Theta(B_0)$ at $v=(v_1,v_\perp)$ is
\[
 \sum_{a=0}^{\min(j,j')}
  \sqrt{\binom{t}{j-a}\binom{t'}{j'-a}
              \binom ja\binom{j'}a}\,
  \frac{\binom Ra}{D_a(d-1)}
  \bar v_1^{\,j-a}v_1^{j'-a}\|v_\perp\|^{2a}.
\]
Indeed use the common occupation basis on the $R$ particles in the complement. The first-coordinate annihilations give the first two binomials, the symbol gives the split binomials, and tracing the remaining $a$ annihilations on the flat complement gives $\binom Ra$ times the normalized flat $a$-particle reduction. When projecting by $\Pi$, replace $\|v_\perp\|^2$ by $-|v_1|^2$ since the difference is a multiple of $\|v\|^2$ and is orthogonal to the harmonic kernel in the factorial inner product, proportional to the matrix inner product. The symbol now is a scalar multiple of a single unit matrix element. Using $\binom Ra/D_a(d-1)\le (R/(d-1))^a$ and $t,t'\le L$ gives
\[
             \|\Pi\Theta(B_0)\|_{\rm HS}^2\le [C(L+1)]^{j+j'}
\]
for $j+j'>0$, absorbing the number of terms by a geometric bound.

In (5), $D_N(d)D_{N'}(d)/H^2\le C^{j+j'}$ by successive dimension ratios, since $j,j'\le J_0$, $N,N'\asymp m$, $d\sim m$. Also $r_{jj'}\ge (m/C)^{j+j'}/(j!j'!)$ in this range, by the dimension formula. Consequently (5) is at most
\[
          \left[C(L+1)\sqrt{(L+2J_0)/m}\right]^{j+j'} .
\]
The sum over nonconstant low degrees is $O(m^{-0.36})$ by a geometric series, so their total $L^2$ norm is $O(m^{-0.18})$.


### 3b. High degrees by a short diffusion

Let $\Delta$ be the group Laplacian for the real Frobenius metric, the sum of squared derivatives along a skew-Hermitian orthonormal basis. On degree $(j,j')$ it acts by
\[
                -[j(d+j-1)+j'(d+j'-1)] .
\]
This follows directly by acting on traceless tensors. Each factor contributes $-d$, each ordered pair on the same side contributes minus the flip, and pairs from opposite sides give contractions vanishing by tracelessness, using the matrix identities at the end of [separation.md](separation.md). The maps $\mathcal A$ intertwine these actions. The operator $e^{u\Delta}$ on the finite coefficient spaces contracts $L^1$ for $u\ge0$. For example it is the limit of repeated averages over small translations. For a basis of size $b=d^2$ average the translations by $\exp(\pm\sqrt{2bu/N_*}\,X)$ over all basis elements $X$ and both signs. On any fixed finite representation the average is $1+u\Delta/N_*+O(N_*^{-2})$ by Taylor expansion, and its $N_*$th power gives the claim.

We need an $L^1$ bound on $\Delta F$ with the relative normalization of (1). Acting on $E=E_{tt'}(e_1)$ in the representation gives
\[
 -[N(N+d-1)+N'(N'+d-1)] E
 +2\sum_{a,b}a_a^\dagger a_b E a_b^\dagger a_a .
\]
Here $a_a$ is the annihilation operator in mode $a$. This formula follows by differentiating the two tensor actions, or by the same basis identities. In the sum without the factor two, the terms with $a,b>1$ give $R(R+d-2)E$, those with $a=b=1$ give $tt'E$, and the others give
\[
 (R+d-2)\sqrt{(t+1)(t'+1)}\,E_{t+1,t'+1}
       +(R+1)\sqrt{tt'}\,E_{t-1,t'-1}.
\]
In the first shift the complement has $R-1$ particles and in the second it has $R+1$. These factors follow by summing $a_b a_b^\dagger$ or $a_b^\dagger a_b$ in the complement. The coefficient of $E$ after cancellation is $O(m(L+1))$, as are both shifted coefficients. Each shifted matrix element has $L^1$ norm at most one with its own normalization as in (1), by the same Cauchy–Schwarz and twirl even for the unchanged vectors $z$. The ratios of the normalizations are bounded since $R\asymp m$ and $d\sim m$. This proves
\[
           \|\Delta F\|_1\le C m(L+1).
\]

Take $u=m^{-1-1/8}$. Integrating the derivative of the diffusion gives
$\|F-e^{u\Delta}F\|_1\le u\|\Delta F\|_1=O(m^{-0.115})$. The raw $L^2$ norm of $F$ is at most $\exp(C(L+1))$ just by the dimension ratios and the operator norm one of $E$. Terms above $J_0$ in either index now have total $L^2$ norm at most $\exp(C(L+1)-c_4 m^{1/8})$, by the Laplacian eigenvalues and orthogonality. Low terms only decrease in $L^2$, and the constant is unchanged. Together with Section 3a this proves (4).

## 4. Iteration with increasing cutoffs

Choose a sufficiently large constant $K>1$ and set $L_0=0$ and
\[
           L_{i+1}=\lceil K(L_i+\log m)\rceil .
\]
For $i\le c\log m$ and $c>0$ small enough these are at most $L$ in Section 2. Write $\widehat Z_i$ for the sum in $Z_i$ through $L_i$. We establish
\[
             \mathbb E_{\rm Haar}|\widehat Z_{i+1}-\widehat Z_i|
                      \le O(m^{-0.06}). \tag{6}
\]

In (2) summed through the new cutoff first replace $F$ by its conditional expectation. For weights both at least $m^{-10}$ the error after Haar averaging is $O(m^{-1/10})$ per pair of indices, using (4) and $\sqrt{w_{lt}w_{l't'}}\le Z_i$ of mean one. For a smaller weight use the $L^1$ bound of one for $F$ and $\mathbb E\sqrt{Z_i}\le1$ for cost at most $2m^{-5}$. There are at most $(L+1)^3$ summands.

The result after replacement is the sum of $w_{lt}$ over $l+t\le L_{i+1}$. It contains the old terms with $l\le L_i$ except for a tail, and can contain extra terms with $l>L_i$. We will use **only the lower bound** obtained by discarding the extra nonnegative terms. For the missing tail, $\|v_{lt}\|^2$ is bounded by the first-side probability of observing $l$ particles in the $i$ revealed modes and $t$ in the new mode, by the Gram contraction with the second-side coefficients. Either state on that first side has probability at most
\[
                   m^C e^{C(i+1)-c_5 L_{i+1}}
\]
of more than $L_{i+1}$ particles in **any** space of dimension $i+1$. For the pair input use the enlargement to $2(i+1)$ real active directions as in [queries.md](queries.md), with unconditioned mean per active mode chosen to be $n/k$. This is permitted since the fixed-total vector does not depend on the squeezing. Conditioning on its mean total costs $O(\sqrt m)$ by Stirling. For the mask use the binomial-moment bound in Section 2 there with projection norm at most one, choosing a fixed $z'>1$ sufficiently near one. Both exponential bounds are uniform since $n/k$ and $n/h$ have finite positive limits. For $l\le L_i$ the weight multiplier $D/D_{n-l}(d)\le e^{C(i+L_i)}$, so a sufficiently large $K$ makes the missing weight at most $m^{-2}$.

Thus the argument directly proves the bound in (6) with the absolute value replaced by $(\widehat Z_i-\widehat Z_{i+1})_+$. This one-sided estimate suffices. Indeed $\widehat Z_0=1$ and $\widehat Z_i\le Z_i$ with $\mathbb E Z_i=1$. Consequently $\mathbb E(1-\widehat Z_i)_+=O(i m^{-0.07})$ using the $(L+1)^3$ count above, and the same bound holds for its positive deviation above one by the mean bound. This also gives (6) as stated by the triangle inequality. Finally $\mathbb E(1-Z_i)_+\le\mathbb E(1-\widehat Z_i)_+=o(1)$, exactly the TV claim about the transcript.


## 5. Matching upper bound and the sequential consequence

When $\alpha(3+\rho)<2$, [spectrum.md](spectrum.md) gives a constant gap between the limiting squared operator norms $b_+$ and $b_*$ under the two laws. Apply the power method to $D_S D_S^\dagger$ for $D_S=(RR^t)_{S,S}$, now writing $R$ for the active columns of $U$. Each product costs a constant number of queries by inserting the coordinate projections and taking complex conjugates for transposed operations. Starting with a uniform unit vector, the absolute overlap with a fixed top eigenvector is at least $m^{-1}$ with probability tending to one, by the beta distribution of its square. After $j$ products the $j$th root of the norm is between $m^{-1/j}\lambda_1$ and $\lambda_1$. Thus $j=\lceil C\log m\rceil$ with a sufficiently large constant distinguishes the laws with error tending to zero, even without knowing $n$. This proves the sharp query order.

**Corollary for sampling.** In this same strict region consider an autoregressive candidate $Q_U$ for the mask. For each output string the point probability factors into $m$ conditional probabilities, one for each bit given its predecessors. The order can depend on previously emitted bits through a fixed rule independent of $U$. Suppose each conditional can be evaluated to arbitrary **fixed** additive accuracy with any fixed failure probability, using $o(\log m)$ matrix-vector queries in either direction, given the prefix. This includes the ability to simulate just that conditional bit with those queries using fresh randomness, by averaging a constant number of runs. Then the TV error tends to **one** in Haar probability. There is no bound required on the offline processing or on how complicated the dependence on the prefix is. The hypothesis is on the actual conditional probabilities. A generator carrying a hidden state between steps need not satisfy it.

To prove this, use the exponential distinction in (1) of [separation.md](separation.md), writing $c_6$ for its exponent. Under the true joint law
\[
       P_U(S)/\overline P(S)\ge \exp(c_6m/2)
\]
with probability tending to one by change of measure. Smooth each binary conditional of $Q_U$ by a fixed small mixture weight $\eta$ of a fair coin, obtaining $Q'_U$. Thus $Q'_U(S)\ge(1-\eta)^m Q_U(S)$. Under the independent experiment $\mathsf Q$,
\[
 \Pr\big(m^{-1}\log[Q'_U(S)/\overline P(S)]>c_6/8\big)
                         \le \exp(-c_6m/8)
\]
by Markov. Given $S$, this normalized log ratio can be estimated to fixed error less than $c_6/20$ with arbitrarily small fixed failure probability using $o(\log m)$ queries. Sample a sufficiently large constant number of uniform bit positions, evaluate their conditional probabilities for the actual prefix, and average the smoothed log probabilities. These logs are in $[\log(\eta/2),0]$ and Lipschitz in the original probabilities, so this follows by bounded variance and a union bound. The term $m^{-1}\log\overline P(S)$ is independent of the circuit and may even be supplied.

The transcript theorem now implies that under the true law the normalized log ratio is at most $c_6/4$ with probability tending to one. Indeed a nonvanishing larger tail on a subsequence would distinguish the two laws by thresholding the estimate between $c_6/8+c_6/20$ and $c_6/4-c_6/20$, choosing a sufficiently small fixed estimation failure probability. Choose $-\log(1-\eta)<c_6/16$. On an event of true probability tending to one, $Q_U(S)/P_U(S)\le e^{-c_6m/8}$, proving joint and hence Haar-typical conditional separation.

The same argument applies to any candidate with an upper estimate on point probabilities of the form $Q_U(S)\le e^{c_6m/16} Q'_U(S)$ for a normalized law $Q'_U$ whose per-mode log probability can be estimated this way. A direct sampler with no such estimator is outside the theorem.

