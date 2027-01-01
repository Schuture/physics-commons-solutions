# An exact parity law for collective measurements

**Proved in a joint precision limit.** In the ideal experiment let $n_1$ allow arbitrary sequences of single-photon measurements with classical feedforward and no retained quantum system. Keep $n_Q$ for arbitrary joint measurements. Let $m\to\infty$, $0<\Delta\le1/4$, $\tau\to0$ with $m\tau\to\infty$. All limits below hold along every such sequence within the indicated parity. For $k=\lceil m/2\rceil$, $s_k=s_k(\Delta)$, write
$$
 a_*=\frac{\sqrt{129}-1}{64},\qquad
 d(a)=\frac{1+a}{2},\qquad y(a)=1-a^2.
$$
Then
$$
 \begin{aligned}
 m=2k-1:\quad & \tau^2s_k^2 n_Q,\ \tau^2s_k^2 n_1
      \longrightarrow \frac{4}{\pi^2},\\
 m=2k:\quad & \tau^2s_k^2 n_Q
      \longrightarrow \frac{16}{\pi^2}\left(\frac{17}{16}\right)^2,\\
 &\tau^2s_k^2 n_1
      \longrightarrow \frac{16}{\pi^2}
       \left(\sqrt{y(a_*)}+\tfrac12\sqrt{d(a_*)}\right)^2 .
 \end{aligned}\tag{C1}
$$
The last two limits differ strictly. Thus one-photon measurements suffice even for the leading constant at odd order. At even order there is a collective advantage in the leading constant, and it can be attained by measuring two commuting observables on retained two-mode systems. This is a sharper limit than the main fixed-tolerance result. It makes no assertion of exact constants at $\tau=0.1$.

[Deshler et al.](https://arxiv.org/pdf/2608.19524v1#page=1) study multiparameter brightness on finite grids and give numerical evidence of a collective gap. Here the coefficients of an arbitrary density are estimated at global minimax risk, allowing bias and unknown structure at all other orders. The source of the gap is specific. At the even boundary one must learn both a small population and a coherence from the same photons. At the odd boundary only the coherence remains at the leading noise scale.

## 1. Normalization of the highest amplitude

Use [NOTES §1](NOTES.md) at $c=\Delta$, negative sign, with the phased pupil basis $(-i)^j a_j$, so $B$ is real. Let $L,U,\omega_j$ be the elimination factors in (7). In these coordinates we have
$$
 \psi_u=L\,\operatorname{diag}(g_j)F(u),\qquad
 F_j=\alpha_j\sum_{l\ge j} U_{jl}C_l,\qquad
 g_j=s_j(\Delta)\omega_j/\alpha_j,
$$
where $\alpha_0=1$, $\alpha_j=1/\sqrt2$ for $j\ge1$. These $F_j$ are exactly the separately calibrated functions in [PRECISION §1](PRECISION.md). The row $v_j^\mathsf T=e_j^\mathsf T L^{-1}/g_j$ extracts $F_j$ from $\psi_u$, uses pupil indices only through $j$, and gives precisely the required coefficients through $j$. We use $e_j$ here for coordinate vectors. By (7) and (P3),
$$
 \|v_j\|=(1+o(1))/|g_j|,\qquad
 \|F_j-T_j\|_\infty=O(\Delta^2/j)\quad (j\to\infty).
$$
We need the uniform limits
$$
 g_j/s_j(\Delta)\longrightarrow\sqrt{2\pi},\qquad
 c_j=[T_j]a_j=2\sqrt{2j+1}\binom{2j}{j}4^{-j}
       \longrightarrow c=2\sqrt{2/\pi}. \tag{C2}
$$
The second follows by leading coefficients. For the first, use the matrix $K$ of PRECISION before the leading-coefficient diagonals, phased as above. Its left triangular factor is $X^\lambda$ with signs $(-1)^h$ at offset $2h$, and its right one is $(X^\nu)^\mathsf T$. Consider the principal section of the parity of $j$ through $j$, in descending order $j,j-2,\ldots$, extended by identity beyond the section. Along any sequence with $\Delta\to4z\in[0,1/4]$, its entries at fixed reversed indices $r,s\ge0$ converge to
$$
 \sum_{l\ge\max(r,s)}\frac{z^{l-r}(-z)^{l-s}}{(l-r)!(l-s)!}.
$$
Indeed the two triangular absolute entries at offset $2h$ tend to $z^h/h!$ by the explicit formula for $X$ in NOTES, and their summation index in the product is $j+2(l-r-s)$. The factorial majorants there give summable tails uniformly in each column away from the diagonal. This proves strong convergence by first testing finite vectors and using uniform boundedness. The limit is $e^{zS}e^{-zS^*}$ for the shift $(Sx)_r=x_{r+1}$ on nonnegative indices. Its inverse has first diagonal entry 1 by triangularity. The inverses converge strongly as well by the inverse difference identity and the uniform inverse bound in (5). The reciprocal of that corner entry before taking the limit is the last pivot of the unscaled $K$ section. The additional diagonal factors converge to $\sqrt{\pi/2}$ and $\sqrt2$, respectively. This proves (C2) by subsequences.

## 2. Reduction to two modes

Throughout the upper bounds take $n$ of order $\tau^{-2}s_k^{-2}$. Use a fraction $1/k$ of the photons rounded up to estimate the Chebyshev moments through $2k-2$ by NOTES §2 with cutoff $k-1$. Together they can also supply a fixed number of additional linear combinations with uniformly bounded coefficients at those degrees. Indeed after including those combinations in the output vector the reconstruction columns there still have norm $O((2k-1-l)^{3/2})$, by the same summation, for $1\le l\le2k-2$. Thus the root total error for all the ordinary lower Legendre targets and the extra combinations is
$$
 O\left(k^{-1}+\sqrt{k/n}\,s_{k-1}^{-1}\right)=o(\tau).
$$
Use the remaining $n'$ photons, $n'/n\to1$, as follows.

For $0\le a<1$ fixed set $X=T_k-aT_{k-2}$ and $Y=T_{k-1}$. Write
$$
 d=\int Y^2\,d\mu,\qquad x=\int XY\,d\mu,\qquad y=\int X^2\,d\mu.
$$
The last odd target is $2c_{2k-1}x$ plus a known linear combination of lower Chebyshev moments and a constant. At even order the last even target is $2c_{2k}y$ plus such a combination. This follows from $T_iT_j=(T_{i+j}+T_{|i-j|})/2$ and (8), and all coefficients of the extra combinations are uniformly bounded. At even order the following pointwise identity is useful, with $u=\cos\theta$,
$$
 X^2+4aY^2+\left(\sin k\theta+a\sin((k-2)\theta)\right)^2=(1+a)^2.
 \tag{C3}
$$
It follows by writing $X$ and the sine combination as a rotation of the two components $(1-a)\cos((k-1)\theta)$ and $(1+a)\sin((k-1)\theta)$, with a sign choice on one of the components.

The receiver selects the orthogonal pupil vectors
$$
 q_Y=\gamma v_{k-1},\qquad q_X=\lambda (v_k-a v_{k-2})
$$
normalized by positive scalars. Orthogonality is by parity. Here $\lambda$ denotes a scalar. By (C2), $\lambda\sim\sqrt{2\pi}s_k$, $\gamma\sim\sqrt{2\pi}s_{k-1}$ and $\lambda/\gamma=O(1/k)$. Put $N=n'\lambda^2$. Let $d',x',y'$ denote the same three integrals with $T_j$ replaced by $F_j$. They differ by $O(1/k)=o(\tau)$ from $d,x,y$ uniformly. The two-mode block of the state in order $Y,X$ is exactly
$$
 \begin{pmatrix}\gamma^2d'&\gamma\lambda x'\\
                 \gamma\lambda x'&\lambda^2 y'\end{pmatrix}. \tag{C4}
$$

**One photon at a time.** At odd order measure the two normalized plus and minus combinations, assigning zero on the complement. The sign divided by $2\gamma\lambda$ estimates $x'$ with variance for the average at most $(d+o(1))/(4N)$. As $d\le1$, (C2) gives the upper bound at odd order. At even order use a fraction $p$ of photons to count $q_X$ directly for $y'$, dividing the fraction of hits by $\lambda^2$. Use the rest for the sign measurement. To leading order the total squared risk is bounded by
$$
 \frac{4c^2}{N}\left(\frac{y}{p}+\frac{d}{4(1-p)}\right)+o(\tau^2).
$$
Take $a=a_*$ and $p=\sqrt{y(a)}/(\sqrt{y(a)}+\sqrt{d(a)}/2)$. Then $p/(1-p)=16a$ because $32a^2=1-a$. By (C3) the bracket is bounded by $(1+a)^2/p$, equal to $(\sqrt{y(a)}+\sqrt{d(a)}/2)^2$ since $y(a)+4ad(a)=(1+a)^2$. This proves the last upper bound.

## 3. A joint measurement of population and coherence

Take $a=1/16$ at even order. Select the two-mode subspace in (C4), preserving coherence. For a photon outside it, with probability $\gamma^2/k$ replace the rejected state by a locally prepared $q_Y$ and flag it as selected, forgetting the replacement. Otherwise discard that outcome. Equivalently this is a fixed quantum channel to a two-level system and a failure flag. It requires no extra incident object photons. It changes $d'$ in (C4) to
$$
 D=d'+(1-\gamma^2d'-\lambda^2y')/k,
$$
leaving the other entries unchanged. This ensures $D\gtrsim1/k$ at large $k$ even if the object gives nearly zero power in the lower mode.

Write $q=\gamma^2 D+\lambda^2 y'$. The number $M$ selected is binomial $(n',q)$. Given $M$, the two-level systems are independent with the real state obtained by dividing the changed block by $q$. The second population $p=\lambda^2 y'/q$ is $O(1/k)$ uniformly. Use Pauli matrices $\sigma_x,\sigma_y,\sigma_z$ in the indicated basis, with $\sigma_z$ positive on $q_Y$, and put $J_i=\frac12\sum_{b=1}^M \sigma_i^{(b)}$. Measure jointly
$$
 J_x,\qquad J_y^2+J_z^2 .
$$
They commute by the angular momentum relations, or directly by the Pauli commutators. Use zero for the first if $M=0$. The output $J_x/(n'\gamma\lambda)$ estimates $x'$ without bias, with variance at most $(d+o(1))/(4N)$. This follows also from its marginal law as the sum of independent sign measurements with failure assigned zero.

For $M\ge2$ form
$$
 U_M=\frac{M(M+1)/4-J_y^2-J_z^2}{M(M-1)},\qquad
 \widehat y=M U_M/N,
$$
and take zero if $M<2$. Conditional on $M\ge2$, $U_M$ has expectation $p(1-p)$ and variance at most $p/M+C/M^2$. Indeed it is the average over pairs of the operator
$$
 H=\tfrac14(I-\sigma_y\otimes\sigma_y-\sigma_z\otimes\sigma_z).
$$
In the real state the mean of $\sigma_y$ is 0 and that of $\sigma_z$ is $r=1-2p$. The one-site partial expectation of $H$ is $(I-r\sigma_z)/4$, of variance $r^2(1-r^2)/16$. In the variance expansion for the pair average disjoint pairs give zero covariance by independence. Pairs sharing one site give exactly this last variance by tracing out their other sites, with total coefficient at most $4/M$. Identical pairs contribute $O(1/M^2)$ by boundedness. This proves the asserted estimate without requiring individual pair observables to commute.

Since $\mathbb E M\,p=N y'$, the absolute bias from $y'$ is at most $y'p+1/N=o(\tau)$. The mean conditional variance is at most $y'/N+C/N^2$. The variance of the conditional mean is $O(y'p/N+1/N^2)$ since $\operatorname{Var}M\le\mathbb E M$ and excluding $M=1$ changes the mean function by at most $1/N$. Thus the variance for estimating $y$ is at most $(y+o(1))/N$. Together with the lower-order estimates the risk is at most
$$
 \frac{4c^2}{N}(y+d/4)+o(\tau^2)
 \le \frac{4c^2}{N}(17/16)^2+o(\tau^2)
$$
by (C3). Terms of root mean squared error $o(\tau)$ throughout can be absorbed by the $L^2$ triangle inequality. In all three upper bounds one can take a fixed arbitrarily small relative excess in the photon budget and then send the excess to zero, since $N\sim 2\pi n s_k^2$. This proves achievability in (C1).

## 4. Perturbations invisible at all cheaper orders

In the lower bounds we vary the last odd moment, and also the last even one when $m=2k$. Ordinary harmonics alone could leave measurable traces in the lower pupil modes. We cancel these traces using small changes in the lower moments. This is important for a constant-level converse.

For $l=2k-1$ or $2k$, construct a real polynomial
$$
 H_l=2\sum_{q=1}^l b_q T_q,\qquad
 b_l=1,\quad b_q=0\quad(q\not\equiv l\bmod2).
$$
Require all the integrals $\int F_i F_j H_l\,d\nu$ to vanish on the balanced pairs $i=\lfloor h/2\rfloor,j=\lceil h/2\rceil$ for $1\le h<l$. To do this apply the matrix $G$ of PRECISION §1, on positive indices with $w_q=s_{\lceil q/2\rceil}(\Delta)$. The integral of $T_q H_l$ is $b_q$, and $H_l$ has zero mean. Invert the leading section on $1,\ldots,l-1$ to cancel the contribution of column $l$ with scaled unknowns $w_q b_q$. This preserves parity and gives
$$
 |b_q|\le C e^{-c_0(l-q)}s_k/w_q\quad(q\le l),\qquad
 \|H_l-2T_l\|_\infty=O(1/k) . \tag{C5}
$$
Here $c_0>0$ is absolute. To justify the exponential, the row sums for $G-I$ are less than $0.71$ before weighting. The entries above the diagonal have uniformly summable exponential tails by the estimate after (P3), since at correction orders $r,s$ the output index is at most the row index plus $2(r+s)$, with factorial majorants. For an output index $i$ below row $h$ the unscaled product coefficients are absolutely summable uniformly by (P3), and $w_h/w_i\le16^{-\lfloor(h-i)/2\rfloor}$. Thus the maximum row sum of $|G-I|_{hi} e^{c_0|h-i|}$ remains less than 1 for some small $c_0$ by uniform tail control. This weighted norm is submultiplicative, so a Neumann series proves (C5). The sup bound then follows by summing ratios of $s_j$ within one parity.

Let $J_{ij}=\int F_iF_j H_l\,d\nu$, using the same $l$ throughout each estimate. We will need
$$
 \begin{aligned}
 \sum_{j<k}s_j^2\|J_{[j]}\|_{\rm HS}^2&=o(s_k^2),\\
 \sum_{i\le k-2}|J_{ik}|^2&=o(1),\\
 (J_{k-1,k},J_{kk})&=
 \begin{cases}(1/2,0)+o(1)&(l=2k-1),\\
 (0,1/2)+o(1)&(l=2k).
 \end{cases}
 \end{aligned}\tag{C6}
$$
Here $[j]$ is compression to $0,\ldots,j$ and $s_j=s_j(\Delta)$. The last row follows by (C5), (P3) and cosine multiplication. To see the first two, take $i\le j\le k$, $b=\lceil(i+j)/2\rceil$, $a=\lfloor(i+j)/2\rfloor$, $D=j-b=a-i$. Extend $w_0=1$. By (P3), at amplitude offsets $2r,2s$ the two coefficients are bounded in product by
$$
 C\frac{(\Delta/2)^{r+s}}{r!s!}
 \frac{(\Delta/4)^{r+s}}{\sqrt{(i+1)_{2r}(j+1)_{2s}}}.
$$
The resulting moment index $q$ is at most $i+j+2(r+s)$. Thus use (C5) with $w_q\ge s_{b+r+s}$, interpreting missing coefficients as zero. With $t=r+s$ the extra factorial ratio satisfies
$$
 \frac{(b+1)_t}{\sqrt{(i+1)_{2r}(j+1)_{2s}}}
 \le 2^{r+D/2}\sqrt{1+t}.
$$
In fact the balanced pair $a,b$ in the denominator gives at most $\sqrt{1+t}$ by the factorial comparison after (P3), also when $a=b=0$. Replacing $b$ by $j$ increases the denominator and
$(a+1)_{2r}/(i+1)_{2r}=(i+2r+1)_D/(i+1)_D\le 2^{2r+D}$.
Consequently for $D\ge1$,
$$
 (s_j/s_k)|J_{ij}|\lesssim
 2^{D/2}s_j/s_b\lesssim j^{-1}8^{-(D-1)}
$$
by summing the factorial majorant and retaining the last $1/j$ in $s_j/s_b$. This proves the second line of (C6). For $j<k$ the remaining $D=0$ entries vanish by construction or parity except possibly $i=j=0$. For each fixed $i,j$, the normalized entry $(s_j/s_k)J_{ij}$ tends to zero by the exponential in (C5) termwise in $r,s$, dominated by the same factorial majorant, including at $i=j=0$. This justifies summing squares by domination, using $\sum_{j\ge1}j^{-2}<\infty$. Each entry with maximal index $j$ occurs in all larger compressions, but $\sum_{h\ge j}s_h^2\lesssim s_j^2$. This proves the first line of (C6).

## 5. Objects that give the largest errors

For each fixed $0\le a<1$ use a probability measure $\mu_a$ with Chebyshev moments $\eta_j=\int T_j\,d\mu_a$ given by
$$
 \eta_j=0\quad(1\le j\le2k-3),\quad
 \eta_{2k-2}=a,\qquad \eta_{2k-1}=0,\qquad \eta_{2k}=1-a^2.
$$
Such a measure exists for $k\ge3$. With $\eta_0=1$, the matrix $(\eta_{|i-j|})_{0\le i,j\le2k}$ is positive semidefinite. Eliminating the interior identity block except for the pair $1,2k-1$ leaves the two endpoints with both diagonal and off-diagonal equal to $1-a^2$ and the separate pair with diagonal 1 and off-diagonal $a$. To see the moment representation, take vectors with this Gram matrix. Sending the first $2k$ vectors to their successors is an isometry on their span by the Toeplitz property, and extends to a unitary by completing orthonormal bases. Its spectral probabilities in the first vector give the stated real moments upon taking cosines of eigenangles.

For fixed $0<\zeta<1$ and small parameters $|\theta_l|\le h$ put
$$
 d\mu_\theta=(1-\zeta)d\mu_a+
 \left(\zeta+\sum_l\theta_l H_l\right)d\nu .
$$
The sum is over $l=2k-1$ alone for odd $m$ and both values for even $m$. Take $h$ small enough at fixed $\zeta$ to dominate $\zeta\nu/2$ by (C5). These measures are permissible in lower bounds for densities. Indeed the target and the state are continuous under approximation of each atom by densities on short intervals, in Euclidean and trace norm respectively. For each finite $n$, data laws then converge in TV for every measurement. Clipping estimates to the known coordinate ranges never increases risk and gives bounded loss, so the supremum over densities dominates the risk at each of these measures.

Write $M=\int FF^\mathsf T\,d\mu_\theta$. Its finite leading sections have a uniform positive lower bound depending on $\zeta$ since the corresponding matrix under $\nu$ is $\operatorname{diag}(\alpha)UU^\mathsf T\operatorname{diag}(\alpha)$ and (7) gives a bounded inverse. Denote the consistent lower Cholesky factors by $R$ with positive diagonal. We need the final two entries in each of the last two rows of $R_{[k]}$ that lie on or below its diagonal. Put
$$
 A=(1-\zeta)a,\quad B=(1-\zeta)(1-a^2),\qquad
 d_\zeta=(1+A)/2,\quad y_\zeta=(1+B-A^2)/2 .
$$
Then
$$
 (R_{k-1,k-1},R_{k,k-1},R_{kk})=
 (\sqrt{d_\zeta},0,\sqrt{y_\zeta})+O_\zeta(h)+o_\zeta(1).
 \tag{C7}
$$
Here and below $o_\zeta(1)$ is uniform in the indicated parameter box at fixed $\zeta$. At $\theta=0$ start with the Gram matrix of $T_0,\ldots,T_k$ instead of $F$. It is diagonal with entries $1,1/2,\ldots,1/2$ except for the two last diagonal entries $(1+A)/2,(1+B)/2$ and the symmetric entries $(k,k-2),(k-2,k)$ equal to $A/2$. Elimination gives exactly the indicated trailing factor. Varying $\theta$ perturbs the Gram matrix in operator norm by $O(h)$ by (C5) and orthogonality under $\nu$.

To pass to $F$, truncate their expansions to degree $k$. The discarded tails through row $k$ have combined pointwise Euclidean norm $O(1/k)$ by (7) and (6), summing $C d_l/d_j$ for $l>k$, $j\le k$ of the same parity, where $d_j=\sqrt{s_j}$. Thus the discarded part has operator norm $O(1/k)$ as a synthesis into $L^2(\mu_\theta)$. In the truncated change of basis the top two degrees form an identity block, while their coefficients in earlier rows have combined norm $O(1/k)$ by the same estimate. The earlier square block and its inverse are bounded by (7). Hence the Gram matrix through $k$ is uniformly bounded and differs by $O(1/k)$ in operator norm from that given by a block diagonal basis change acting only on degrees below $k-1$. Such a change preserves the trailing Schur complement. The Schur complement is Lipschitz here in operator norm by the inverse difference identity and the uniform spectral bounds. Its two-dimensional Cholesky factor is also Lipschitz. This proves (C7).

## 6. Information bounds and the minimax constants

Use as purification the real Hilbert–Schmidt matrix $V=L\operatorname{diag}(g_j)R$. Its product with its transpose is the state by the amplitude expansion. We claim the derivatives satisfy, in Hilbert–Schmidt norm,
$$
 \begin{aligned}
 \partial_{2k-1}V/g_k&=\frac{e_k e_{k-1}^\mathsf T}{2\sqrt{d_\zeta}}+
       O_\zeta(h)+o_\zeta(1),\\
 \partial_{2k}V/g_k&=\frac{e_k e_k^\mathsf T}{4\sqrt{y_\zeta}}+
       O_\zeta(h)+o_\zeta(1)
 \end{aligned}\tag{C8}
$$
using the second line only at even order. In fact $\partial_l M=J$ of (C6). The finite Cholesky derivative estimate in NOTES §3 and (C6) show that rows $j<k$ of $\operatorname{diag}(g_j)\partial_l R$ have combined Hilbert–Schmidt norm $o_\zeta(s_k)$. For $j>k$, $\|J_{[j]}\|\le C$ in operator norm since $H_l$ is bounded and the $F$ synthesis under $\nu$ is bounded. Thus
$$
 \|R_{[j]}^{-1}\partial_l R_{[j]}\|_{\rm HS}
 \le\|R_{[j]}^{-1}J_{[j]}R_{[j]}^{-\mathsf T}\|_{\rm HS}
 \lesssim_\zeta\sqrt{j+1}.
$$
Row $j$ of $R$ has bounded norm since $F_j$ is uniformly bounded. Hence the contribution of rows past $k$ to the squared norm before $L$ is at most $C_\zeta\sum_{j>k}(j+1)s_j^2=o_\zeta(s_k^2)$. This summable derivative estimate justifies differentiation in Hilbert–Schmidt norm by finite truncation.

Write $R_<=R_{[k-1]}$ and $r=(R_{k,0},\ldots,R_{k,k-1})^\mathsf T$. Differentiate the two equations
$$
 R_<r=M_{0:k-1,k},\qquad \|r\|^2+R_{kk}^2=M_{kk}.
$$
The first block derivative $\partial_l R_<$ has norm $o_\zeta(1)$ by (C6) and the finite-section Cholesky estimate. The vector $r$ is bounded. As $R_<^{-1}e_{k-1}=e_{k-1}/R_{k-1,k-1}$, (C6)–(C7) give precisely the two asserted derivatives in row $k$. In particular the inner product $r^\mathsf T\partial_l r$ is $O_\zeta(h)+o_\zeta(1)$ in both cases. Finally $L$ is bounded and $L e_k=e_k+o(1)$ by (7), proving (C8).

Set $t_{2k-1}=d_\zeta$, $t_{2k}=4 y_\zeta$. Write $I_l$ for the diagonal classical Fisher information about $\theta_l$ in the data of any $n$-photon procedure. For arbitrary joint measurements,
$$
 t_l I_l\le n g_k^2(1+O_\zeta(h)+o_\zeta(1)) \quad\text{for each }l.
 \tag{C9}
$$
Indeed for a purification $W$ the derivative of an effect probability is $2\operatorname{Re}\langle E^{1/2} W,E^{1/2}\partial_l W\rangle_{\rm HS}$. Cauchy–Schwarz and summing bound the information by $4\|\partial_l W\|_{\rm HS}^2$. For $W=V^{\otimes n}$ that squared norm is $n\|\partial_l V\|_{\rm HS}^2$ since $V$ is real with constant norm, and (C8) applies.

In contrast for a sequence of individual measurements we have
$$
 \sum_l t_l I_l\le n g_k^2(1+O_\zeta(h)+o_\zeta(1)).
 \tag{C10}
$$
For a single measurement use (C8) in the derivative just given. The leading terms of $2\sqrt{t_l}\partial_l V/g_k$ are the two matrices $e_k e_i^\mathsf T$ with distinct column indices. For each effect $E$ the matrices $E^{1/2}e_k e_i^\mathsf T$ are orthogonal of common squared norm $E_{kk}$. The sum over $i$ of the squared inner products with $E^{1/2}V$, divided by its squared norm, is bounded by $E_{kk}$ by Bessel's inequality. Summation gives 1. The derivative remainders cost $O_\zeta(h)+o_\zeta(1)$ in root summed information by Cauchy–Schwarz as in (C9) and the triangle inequality. These information bounds hold for general outcomes by taking finite partitions and approximating the score by simple functions. The probability derivatives are dominated by a constant times probabilities at one copy since the object derivatives are bounded relative to the objects. At fixed finite $n$ this gives bounded scores also for joint outcomes by the tensor product rule. For adaptive single-photon measurements the conditional scores have zero conditional means, so their squared expectations add. This proves (C10) without imposing a fixed basis.

Finally average over independent smooth prior densities on $[-h,h]$ vanishing at both endpoints, with finite prior information $I_0(h)$, for example proportional to $(1-\theta^2/h^2)^2$. Integration by parts in $\theta_l$ against the joint prior and data gives
$$
 \mathbb E|\widehat\beta_l-\beta_l|^2
 \ge\frac{(\mathbb E\,\partial_l\beta_l)^2}{\mathbb E I_l+I_0(h)},\qquad
 \partial_l\beta_l=c_l+o(1).
$$
This follows by Cauchy–Schwarz on the error and the joint score, whose prior and data parts are orthogonal. The derivative assertion follows from (8) and (C5). The argument applies to clipped estimates as above and requires no unbiasedness.

Sum these risk bounds. Under (C9) multiply each denominator and numerator by $t_l$, bounding each scaled information by the right side of (C9). Under (C10) use Cauchy–Schwarz in the form $\sum_l t_l/b_l\ge(\sum_l\sqrt{t_l})^2/\sum_l b_l$ for the scaled denominators $b_l=t_l(\mathbb E I_l+I_0(h))$. Thus for risk at most $\tau^2$ we obtain
$$
 \tau^2\big[n g_k^2(1+O_\zeta(h)+o_\zeta(1))
       + I_0(h)\sum_l t_l\big]\ge
 (c^2+o(1))
 \begin{cases}
 \sum_l t_l &\text{joint},\\
 (\sum_l\sqrt{t_l})^2 &\text{individual}.
 \end{cases}
$$
The same inequalities apply to infima of risks. First take the specified sequence limit, so the prior term disappears, then $h\downarrow0$, then $\zeta\downarrow0$. For odd $m$ take $a\uparrow1$ to obtain $d(a)\to1$. For even $m$ take $a=1/16$ for the joint bound and $a=a_*$ for the individual bound. With (C2) these match the upper bounds in (C1). Strict separation follows, for example, since the individual lower bound even at $a=1/16$ exceeds the joint constant there. This completes the proof.

