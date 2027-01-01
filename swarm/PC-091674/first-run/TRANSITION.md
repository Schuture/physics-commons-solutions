# The quantum risk curve at fixed tolerance

**Proved.** There is also a limiting experiment that specifies the *multiplicative constant* at fixed tolerance. The result is variational. It replaces the growing number of unknown moments, the image and the $n$-photon state by a bounded two-parameter decision problem involving one real coherent state and one independent Poisson observation. It complements the explicit constants of [COLLECTIVE.md](COLLECTIVE.md), which apply in a different limit. The fixed network of [PORTS.md](PORTS.md) still suffices for constant factors. The implementation here for the exact limit allows joint operations.

### 1. The limit formula

Use $k=\lceil m/2\rceil$, $c=2\sqrt{2/\pi}$, and define $N=2\pi n s_k(\Delta)^2$. Use the real coherent vector on nonnegative integer indices
$$
 |z\rangle=e^{-z^2/2}\sum_{j\ge0}\frac{z^j}{\sqrt{j!}}\,|j\rangle,\qquad z\in\mathbb R.
$$
The following three quantities are **known design parameters** in the limit experiment,
$$
 -1<a<1,\qquad 0<w\le1,\qquad |h|\le H(w,a).
$$
The explicit range function $H$ is given in §3. Put $r=w(1-a^2)$ and $b=(1-a)/2$. The unknown parameters are $-1\le t\le1,\ 0\le v\le1$. At exposure $N$ the observations and target are
$$
 \begin{aligned}
 &|\sqrt{N r b}\,t\rangle\quad\text{and independently}\quad
 P\sim{\rm Poisson}(N r(1-t^2)v),\\
 &c r\left(t,\ \ 2 h t+2 b t^2+2(1-t^2)v\right).
 \end{aligned}\tag{T1}
$$
Use only the first target component at odd $m$. Let $R_{\rm odd}(N),R_{\rm even}(N)$ be the supremum over the known parameters of the minimax squared Euclidean risks in (T1). The optimization inside this supremum allows any measurement, including dependence on $P$. At odd order one may omit $P$ and set $w=1,h=0$ in the supremum. Indeed $v=0$ can force $P=0$ and ignoring $P$ suffices. For $w<1$, attenuating the coherent vector by a factor $\sqrt w$ in amplitude gives exactly the $w=1$ problem at $t'=wt$. Attenuation is obtained by the isometry $|z\rangle\mapsto|\sqrt w z\rangle\otimes|\sqrt{1-w}z\rangle$ and discarding the second factor, valid by the inner products $e^{-(z-z')^2/2}$.

For either parity $p$, write $\mathcal R_Q(n,m,\Delta)$ for the minimax risk in [NOTES.md](NOTES.md). As $m\to\infty$ through that parity,
$$
 \begin{aligned}
 2\pi n s_k(\Delta)^2\to N\in(0,\infty)
 &\quad\Longrightarrow\quad
 \mathcal R_Q(n,m,\Delta)\to R_p(N),\\
 n_Q(m,\Delta,\tau)&\sim
 \frac{N_p(\tau)}{2\pi s_k(\Delta)^2},\qquad
 R_p(N_p(\tau))=\tau^2 .
 \end{aligned}\tag{T2}
$$
This holds along every width sequence $0<\Delta\le1/4$ with $0<\tau\le1/10$ fixed. The root is unique. No numerical evaluation of a limiting decision problem is needed for the proof.

### 2. What positivity permits after fixing all lower moments

Represent the image by a symmetric measure on the unit circle, taking $\theta=\pm\arccos u$ with equal probabilities. Write $z=e^{i\theta}$ and $\eta_j=\mathbb E z^j=\int T_j\,d\mu$. Fix the moments through $2k-2$. Initially assume all the relevant lower moment matrices are positive definite. In the complex $L^2$ space of this measure project off the span of $z^j$ for $|j|\le k-2$. Denote by $F=Y+iY_s$ and $G=X+iX_s$ the residuals of $z^{k-1}$ and $z^k$, respectively. Thus $Y,X$ are $T_{k-1},T_k$ with lower cosine predictions subtracted, and $Y_s,X_s$ are the corresponding sine residuals. These predictions depend only on the fixed moments. Reflection makes cosines and sines orthogonal. Put
$$
 \begin{aligned}
 d&=\mathbb E Y^2,\quad e=\mathbb E Y_s^2,\quad
 w=d+e,\quad a=(d-e)/w,\\
 h&=\mathbb E(G\bar F)/w,\qquad
 x=\mathbb E XY,\quad y=\mathbb E X^2.
 \end{aligned}
$$
Both $h$ and $\mathbb E|G|^2$ are fixed by the lower moments since $\mathbb E z^k\bar z^{k-1}=\eta_1$ and $|z^k|=1$. The squared residual after also projecting $G$ off $F$ is
$$
 \mathbb E|G-hF|^2=w(1-a^2)=r .
$$
Indeed shifting indices down one, the enlarged prediction of $z^k$ from $z^{-k+2},\ldots,z^{k-1}$ has the same error as predicting $z^{k-1}$ from $z^{-k+1},\ldots,z^{k-2}$. This last step projects $F$ off $\bar F$ and $\mathbb E F^2=d-e$.

Put $x'=x-hd$, $y'=y-2hx+h^2d$. In the real and imaginary parts of $G-hF$, the two covariances with $Y,Y_s$ are $x',-x'$ and the remaining variances are $y',r-y'$. Therefore the exact restrictions on the two free moments are
$$
 \frac{(x')^2}{d}\le y'\le r-\frac{(x')^2}{e}.
$$
These are necessary and sufficient. The Gram matrix of $z^{-k},\ldots,z^k$ is positive semidefinite precisely under these two Schur complement conditions after the lower projection and separation into cosines and sines. The other entries are fixed, since $x$ and $y$ equal $\eta_{2k-1}/2,\eta_{2k}/2$ respectively plus known constants. Every such Toeplitz matrix is realized by a probability measure by the unitary shift construction of COLLECTIVE §5.

Thus we have precisely the parametrization
$$
 x'=r t/2,\qquad y'=r[b t^2+(1-t^2)v],
 \qquad \frac{x}{\sqrt d}=h\sqrt d+\sqrt{r b}\,t,\qquad
 y-\frac{x^2}{d}=r(1-t^2)v .
 \tag{T3}
$$
Subtracting known lower-moment terms, the targets at the two final degrees are $2c_{2k-1} x'$ and $2c_{2k}(y'+2h x')$ with $c_j$ as in (C2). This gives (T1). The second moment $\eta_{2k}$ is free also at odd $m$ since it is then unmeasured detail.

### 3. The range of the known parameters

Here is the formula for $H$. With $A=|a|$ and $\rho\ge0$ set
$$
 W_q(\rho)=\frac{e^\rho}{\cosh\rho+\sqrt{\sinh^2\rho+q^2}},\qquad
 D_q(\rho)=\sqrt{\sinh^2\rho+q^2}-\sinh\rho\qquad(0\le q\le1).
$$
For $1/[2(1+A)]\le w<1$ take the unique $\rho\ge0$ with $W_1(\rho)W_A(\rho)=w$ and put $H=D_1(\rho)+D_A(\rho)$. Set $H(1,a)=0$. For $w<1/[2(1+A)]$ put
$$
 H(w,a)=1+A+\log\frac{1}{2(1+A)w}.
$$
The inversions are unambiguous. Dividing the denominator of $W_q$ by $e^\rho$ gives $(1+u+\sqrt{(1-u)^2+4q^2u})/2$ at $u=e^{-2\rho}$. This is nondecreasing in $u$ and strictly increasing for $q>0$, by differentiation.

We prove two facts about this range. Every limit of finite-image triples with $w$ bounded away from zero and $|a|$ bounded away from 1 lies in the stated range. Conversely the range can be approximated to any accuracy by lower moment sequences of **all sufficiently large orders** with a uniform positive lower bound on their moment matrices. For the latter, the same lower bound, possibly reduced, holds for the full moment matrices through $2k$ if $(t,v)$ stays in a compact subset of the interior of its box.

Use the monic residual $\Phi_j$ of $z^j$ after projection onto $1,\ldots,z^{j-1}$ and the reversal $\Phi_j^*(z)=z^j\overline{\Phi_j(z)}$ on the circle. The coefficients are real. There are free real reflection coefficients $|\alpha_j|<1$ with
$$
 \Phi_0=1,\qquad
 \Phi_j=z\Phi_{j-1}-\alpha_j\Phi_{j-1}^*,\qquad
 \|\Phi_j\|^2=(1-\alpha_j^2)\|\Phi_{j-1}\|^2 .
$$
Indeed the two terms before taking the combination are residuals at the two ends after removing the intervening powers and have the same norm. Their normalized inner product is $\alpha_j$. It is an affine function of the next moment with nonzero slope. Any choice in $(-1,1)$ gives a positive definite extension by the two-end Schur complement and hence a representing measure. The final normalized inner product at $j=2k-2$ is $a$ by shifting to the pair $F,\bar F$. Write $n_0=2k-3$. The recurrence and the coefficient just below the leading one in $\Phi_{2k-2}$ give
$$
 w=\prod_{i=1}^{n_0}(1-\alpha_i^2),\qquad
 h=\alpha_1-\sum_{i=1}^{n_0}\alpha_i\alpha_{i+1},\qquad
 \alpha_{n_0+1}=a .
 \tag{T4}
$$
In particular $|h|\le 2+\log(1/w)$ by $\sum_{i=1}^{n_0}\alpha_i^2\le\log(1/w)$.

Here is an extremal calculation for (T4). On a half-line with fixed $u_0=q$ consider, for $\rho\ge0$, the difference
$$
 \sum_{i\ge0}u_i u_{i+1}-\cosh\rho\sum_{i\ge1}[-\log(1-u_i^2)]
$$
on square-summable sequences with $|u_i|<1$ for $i\ge1$. Its maximum equals $D_q(\rho)+\cosh\rho\log W_q(\rho)$. For $q>0,\rho>0$ set
$$
 u_i=\frac{\sinh\rho}{\sinh((i+\gamma)\rho)},\qquad
 \sinh(\gamma\rho)=\sinh\rho/q .
$$
At $\rho=0$ take $u_i=1/(i+1/q)$ and at $q=0$ take zeros. These choices solve
$u_{i-1}+u_{i+1}=2\cosh\rho\,u_i/(1-u_i^2)$ for $i\ge1$, by the addition formula. The second derivative of $-\log(1-u^2)$ is at least 2. On any square-summable change $v$ with $v_0=0$ the linear terms therefore cancel and the increase is at most
$\sum_{i\ge1}v_i v_{i+1}-\cosh\rho\sum_{i\ge1}v_i^2\le0$.
All sums converge, or one can first take finite changes and pass by truncation. The adjacent products telescope via the differences of consecutive hyperbolic cotangents times $\sinh\rho$. The product of $1-u_i^2$ telescopes using the two neighboring hyperbolic sines divided by the squared central one. This gives $D_q,W_q$ respectively, with the rational versions giving the same formulas at $\rho=0$.

For the upper range bound take absolute values in (T4). Cut the chain into two halves at an interior edge where $|\alpha_i\alpha_{i+1}|\le\log(1/w)/(n_0-1)$. Applying the half-line result from each endpoint with zeros past the cut gives
$$
 |h|\le D_1+D_A+\cosh\rho\log(W_1 W_A/w)+\frac{\log(1/w)}{n_0-1}.
$$
Choose $\rho$ as specified, or zero below the specified range. When $w=1$ use (T4) directly. This proves the first fact, also in the limit $w\to1$.

For the reverse, take long finite truncations of the two maximizing tails, with zeros separating them. Use alternating signs, starting positive on the left and opposite to $a$ on the right. Then each contribution to $h$ at the two ends is nonnegative. To use any remaining cost $C=\log(1/w)-\sum_i[-\log(1-\alpha_i^2)]\ge0$ place a separate block of $l$ alternating entries of magnitude $\sqrt{1-e^{-C/l}}$ in the middle with zeros on each side. Its gain in $h$ tends to $C$ as $l\to\infty$. This approaches the proposed endpoint with $w$ exactly fixed. Intervening $h$ are obtained by continuity. Indeed reversing the signs of the odd indices changes the sign of $h$ since $2k-2$ is even. On the allowed finite locations the level set of the cost is connected in dimension at least two, by the coordinate change $\alpha\mapsto\operatorname{sign}(\alpha)\sqrt{-\log(1-\alpha^2)}$ onto a Euclidean sphere. Keep fixed zeros in a gap, so one can insert arbitrarily many further pairs of zeros without changing the triple. The case $w=1$ is immediate.

For such finite patterns the number of nonzero coefficients and $\sum_i|\alpha_i|$ are bounded independently of $k$. The $\ell^1$ norms of the polynomial coefficient rows are at most $\prod(1+|\alpha_i|)$ by the recurrence. In a run of zero coefficients, all these rows are shifts of the initial row in that run and the column sums there have the same bound. Thus the triangular transformation to monic orthogonal polynomials has bounded operator norm by the bounded number of runs. Their squared norms are bounded below by the fixed $w(1-a^2)$. This proves a uniform positive lower bound on the Gram matrix through $2k-2$. For the two further orders, the projection coefficients in §2 are bounded in Euclidean norm, since projection does not increase norm and the smaller Gram matrix is bounded below. For the degree $k$ residual one uses the interior span indexed from $-k+2$ to $k-2$, a submatrix of the same lower matrix. In the real sine and cosine blocks the remaining Schur complements have diagonals $d,e$ followed by residual variances $r(1-t^2)v$ and $r(1-t^2)(1-v)$ by (T3). These are bounded below on compact interior boxes. The bounded triangular changes of basis now give the asserted full lower bound.

### 4. A two-mode limit used in both directions

Consider a state consisting of a two-mode block
$$
 \begin{pmatrix}u_0^2 & u_0 g\alpha\\
 u_0g\alpha & g^2(\alpha^2+\beta)\end{pmatrix}
 \tag{T5}
$$
and the remaining probability on a known orthogonal state. Suppose $u_0\to0$, $g/u_0\to0$, $n g^2\to N\in(0,\infty)$, with $\alpha$ real bounded and $\beta\ge0$ bounded. From $n$ copies one can produce, up to trace-norm error tending to zero uniformly, the independent observations
$$
 |\sqrt N\alpha\rangle,\qquad {\rm Poisson}(N\beta).
 \tag{T6}
$$
The forward operation needs none of $u_0,g,\alpha,\beta$. Conversely, when $u_0,g$ are known, one can produce the $n$ copies to the same accuracy from (T6) without knowing $\alpha,\beta$. This is a boundary version of the spin decomposition used for local qubit experiments. For related statistical context see [Acharya and Guţă](https://arxiv.org/pdf/1708.04941#page=18) on the Poisson range near a pure qubit. We include the argument.

Select the two-mode block in each copy. Its count $M$ may be replaced in TV by $\mathrm{Binomial}(n,u_0^2)$ since the product Bernoulli chi-squared bound is at most $\exp(C n g^4/u_0^2)-1=o(1)$. The selected positions given $M$ are uniform. Writing $s=g/u_0$, we have $M\to\infty$ and $Ms^2\to N$ in probability by the first two binomial moments. Conditioned on selection the qubit's smaller eigenvalue is $p=s^2\beta+O(s^4)$ and its leading eigenvector is $(\cos\phi,\sin\phi)$ with $\phi=s\alpha+O(s^3)$, by the two-by-two eigenvalue formula.

Use the fixed decomposition of $M$ two-level systems into symmetric powers of degrees $M-2j$ times $j$ determinant factors, with multiplicities
$$
 m_j=\binom Mj-\binom M{j-1},\qquad 0\le j\le\lfloor M/2\rfloor.
$$
For clarity this identity applies to the action of any matrix $A^{\otimes M}$ on the tensor power. To see it, tensor the degree-$d$ symmetric power with one more copy. Full symmetrization leaves a degree-$d+1$ space. The orthogonal complement is the image of the degree-$(d-1)$ symmetric power times the antisymmetric two-tensor, symmetrizing the first $d$ slots. For $d\ge1$ the map with normalized antisymmetric tensor has squared norm factor $(d+1)/(2d)$ on each normalized symmetric basis vector. Indeed with $l$ excitations among $d-1$ the two terms have squared factors $(d-l)/(2d)$ and $(l+1)/(2d)$, and different $l$ give orthogonal images. The dimensions sum correctly, the normalized map intertwines the action, and for $d=0$ only the first summand occurs. Induction by Pascal's rule gives the stated multiplicities.

In the eigenbasis of the qubit, block $j$ has weights per multiplicity
$$
 (1-p)^{M-j-l}p^{j+l},\qquad l=0,\ldots,M-2j.
$$
The multiplicity state is uniform. Conditional on $j$ of positive probability the probability of $l>0$ is $O(p)$ by the geometric ratio, so the state in the symmetric power is close in trace norm to the pure tensor of $M-2j$ leading eigenvectors. For every fixed $j$, summing the weights including multiplicity gives the limiting Poisson probability with mean $N\beta$, by the binomial formula. These statements are uniform for bounded $\alpha,\beta$ as $Ms^2\to N$. Uniformly small tails follow by summing any fixed initial segment and then using the uniform Poisson tail bound for bounded means.

Embed the normalized symmetric basis with $l$ excitations in the original basis into the number basis $|l\rangle$. The pure tensor has coefficients
$$
 \sqrt{\binom{M-2j}{l}}\,(\cos\phi)^{M-2j-l}(\sin\phi)^l.
$$
They converge to those of $|\sqrt N\alpha\rangle$ for fixed $j,l$ with uniformly small squared tails by the bounded binomial means. This proves (T6) by measuring $j$, discarding multiplicity and embedding. The reverse uses a simulated $M$, the Poisson output for $j$, the inverse embedding on the truncated number space, a uniform multiplicity state and the inverse fixed decomposition, with the known orthogonal states inserted at the remaining positions. On overflows one may use arbitrary fixed states. For a coherent vector, cutting off a squared tail $\eta$ and replacing overflow by a fixed output costs at most $2\sqrt\eta+2\eta$ in trace norm by decomposition into the two orthogonal parts. This proves the reverse statement. Errors vanish also after averaging over $M$, by concentration and bounded trace distances. A known real shift in the coherent amplitude can be removed by a unitary, since simultaneous real translations preserve the inner products of these vectors and the real-amplitude family spans a dense subspace by the power series.

### 5. Achievability of the limiting risk

It suffices first to work uniformly on measures dominating $\zeta\nu$ for any fixed $\zeta>0$. Indeed in the general experiment locally replace each photon independently by $\rho_\nu$ with probability $\zeta$, and undo the resulting affine change in the targets. This increases squared risk by $(1-\zeta)^{-2}$, and $\zeta$ can tend to zero after the limit.

Use $\lceil n/k\rceil$ photons to estimate the vector of lower $\eta_j$, $1\le j\le2k-2$, by NOTES §2 at cutoff $k-1$. The root mean square of the $\ell^1$ error is $O(k^{-1/2})$, and the lower Legendre vector has the same bound in Euclidean norm. To check the first bound, each measurement setting contributes one column to the affine reconstruction of the Chebyshev vector, with $\ell^1$ norm at most $C(2k-1-l)^{3/2}$ for setting $l$, including the first setting used in every higher odd moment. Use that upper weight for both reconstructions in the probability allocation of NOTES. Summing the individual root variances by the triangle inequality costs at most
$$
 C\sqrt{k/n}\,s_{k-1}^{-1}\!
 \sum_{l=1}^{2k-2}
 \sqrt{(2k-1-l)^{3/2} d_{k-1}/d_{\lceil l/2\rceil}}
 =O(k^{-1/2})
$$
by (6) and (10), and (9) gives bias $O(1/k)$. Here $d_j=\sqrt{s_j(\Delta)}$. Keep the lower Legendre estimates. For design, replace the moment estimates by nearest feasible vectors in $\ell^1$ among measures dominating $\zeta\nu$, at most doubling the error. One can use a finite net of mesh $o(1/k)$ in this compact set for measurability.

All functions of these lower moments needed below are stable at fixed $\zeta$. The moment matrix perturbation in operator norm is at most twice the $\ell^1$ error by Toeplitz row sums. The projection coefficients defining $Y,X,Y_s,X_s$ have bounded Euclidean norm by the lower spectral bound and the unit norm bound of each predicted function. Changes in their coefficients are $O_\zeta(\|\widehat\eta-\eta\|_1)$ by subtracting the projection equations. Their prediction errors in $L^2(\mu)$ due to this change satisfy the same bound, by multiplying the subtracted equations by the coefficient difference and using the inverse bound. The norms and inner products giving $w,d,e,h$ are likewise stable by the reduced Gram formulas. Here $d,e\ge\zeta/2$ and $w\le1$. The known lower terms converting $x,y$ to final Legendre targets are also stable. Indeed (8) gives bounded entries in the lower target rows, and subtracting $T_{k-1}T_k$ from $XY$ or $T_k^2$ from $X^2$ leaves products evaluated with only lower moments. The bilinear forms change by at most a constant times the $\ell^1$ error for bounded coefficient vectors. Changes of prediction coefficients under the true law are controlled by the $L^2$ estimate just given. These bounds are global on the regularized class, so the root mean square cost of lower-term errors tends to zero.

Use the inferred predictions to form two pupil vectors giving the amplitudes $X,Y$ to uniform $o(1)$ before normalization, with true predictions replaced by the inferred ones. For the leading terms use $v_k,v_{k-1}$ of COLLECTIVE §1. For all subtractions use the common cutoff $k-2$ in NOTES §2. By (9) and Cauchy–Schwarz the pointwise errors are $O_\zeta(1/k)$ and the norm of each correction vector is $O_\zeta(1/s_{k-2})$ by the geometric bounds in (6). Normalize the $X$ vector first and orthogonalize the $Y$ vector against it. The two original leading vectors are orthogonal by parity. Before orthogonalizing, the overlap of the normalized modes is $O_\zeta(s_{k-1}/s_{k-2})=o(1)$. The subtraction changes the unnormalized $Y$ response by a multiple $o(1)$ of the $X$ response since their normalization factors have ratio $O(s_k/s_{k-1})$ in this direction. Their response norms under $\mu$ stay bounded by the projection estimates. Thus the three integrals $d,x,y$ of these unnormalized responses differ from the desired ones by $o(1)$ in probability uniformly.

Perform the two-mode selection on the remaining photons. Write the positive normalization factors as $\gamma\sim\sqrt{2\pi}s_{k-1}$ for $Y$ and $g\sim\sqrt{2\pi}s_k$ for $X$, by (C2). This yields (T5) with $u_0=\gamma\sqrt{d+o(1)}$, $\alpha=x/\sqrt d+o(1)$ and $\beta=y-x^2/d+o(1)$ on pilot events of probability tending to one uniformly. Apply §4 and remove the known shift $\sqrt N h\sqrt d$ using the inferred values. By (T3) this gives precisely (T1) to vanishing trace error. No pilot is outside the budget.

For precision about the decision rule, the design parameters here lie in a fixed compact domain bounded away from $w=0$ and $|a|=1$. Take a fine finite net of the limiting range there, slightly enlarging the compact domain if necessary. The inferred feasible triples have distance tending uniformly to zero from that range by §3 and compactness. Choose the nearest net point and a nearly minimax rule for that point. Clip the reduced estimates to a common bounded box. For each fixed $(t,v)$ the targets and states in (T1) are uniformly continuous in the design parameters, using the coherent inner product formula and continuity of Poisson laws in TV. Thus the same rule works up to an arbitrarily small additional risk on a sufficiently fine net, independently of the unknown $(t,v)$. Add the estimated lower terms and use the separately estimated lower Legendre coefficients. The vanishing root errors proved above, the convergence $c_j\to c$ and bounded loss on the reduced problem give $\limsup\mathcal R_Q\le R_p(N)$ after sending $\zeta$ to zero.

### 6. Lower bound by a family with no additional usable information

Fix an approximating triple given by the finite patterns in §3 and restrict $(t,v)$ to a compact interior box. Work at each large $k$ with its lower moment pattern, keeping the triple fixed. The moment matrices through $2k$ have a common positive lower bound. Thus for every $(t,v)$ choose a representing measure with the prescribed moments and with a common component $\zeta\nu$ for some fixed $\zeta>0$. Subtract $\zeta$ times the identity from the Toeplitz matrix, rescale and use the unitary shift construction. Atomic parts are allowed for a lower bound by the clipping and approximation argument in COLLECTIVE §5. Let subscript $0$ denote one fixed member.

**Removing lower-order leakage.** In this section $F_j$ denotes the calibrated response of COLLECTIVE §1, distinct from the complex residual $F$ in §2 here. Modify the lower moments of each member by adding $2\sum_{q=1}^{2k-2} b_q T_q\,d\nu$. Choose the coefficients so the differences from member 0 of all balanced product means $\int F_iF_j$ through $1\le i+j\le2k-2$ are zero, where $i=\lfloor(i+j)/2\rfloor$. These equations use the invertible leading section of $G$ of PRECISION §1 exactly as for (C5), this time with the input differences at all $q\ge2k-1$ bounded by 2. With $w_q=s_{\lceil q/2\rceil}$ the scaled tail differences there are bounded by $2s_k$. The weighted inverse and the exponentially weighted row bound used in (C5) give
$$
 |b_q|\le C e^{-c_0(2k-1-q)}s_k/w_q .
$$
Indeed the product of the inverse leading block and the block from higher inputs has bounded exponentially weighted row sums by submultiplicativity. Thus the adjustment has total coefficient sum $O(1/k)$, retains the component $\zeta\nu/2$ for large $k$, and does not change the higher moments. Its effect on each of the two final target coordinates is $o(1)$ by (8).

Let $J$ denote the difference of the response Gram matrices between a modified member and member 0. Then
$$
 \sum_{j<k}s_j^2\|J_{[j]}\|_{\rm HS}^2=o(s_k^2),
 \qquad
 \sum_{i\le k-2}|J_{ik}|^2=o(1).
 \tag{T7}
$$
To check this apply the proof of (C6) with the new moment differences. At indices $q\ge2k-1$ the same bound $C s_k/w_q$ holds because $w_q\le s_k$. At each fixed positive $q$ the difference divided by $s_k/w_q$ tends to zero by the new adjustment bound. The zero moment difference is zero. These are all the moment bounds used for the factorial domination and convergence in that proof, and the same balanced pairs vanish. Thus (T7) holds uniformly.

**Purifications.** Use $V=L\operatorname{diag}(g_j)R$ of COLLECTIVE §6, with $R$ the lower Cholesky factor of the $F_j$ Gram matrix for the modified object. The row norms of $R$ are bounded by uniform boundedness of these responses, and all leading inverses are bounded by the common $\nu$ component and (7). The two-by-two trailing Cholesky block through index $k$ is
$$
 \begin{pmatrix}\sqrt d &0\\
 \alpha &\sqrt\beta\end{pmatrix}+o(1),
 \qquad \alpha=x/\sqrt d,\quad \beta=y-x^2/d ,
 \tag{T8}
$$
with $d,x,y$ from the original moments before the adjustment. For ordinary cosines this follows first by the definitions in §2. An $\ell^1$ moment adjustment of $O(1/k)$ changes the Gram matrix by $O(1/k)$ in operator norm and the two projected residuals' Gram entries by $o(1)$ by the stability argument of §5. For $F_j$ through $k-2$, truncate each expansion to that degree. This invertible triangular basis change leaves that cosine span unchanged, with inverse bounded by (7). The omitted synthesis operator has norm $O(1/k)$ by (6)–(7) as in (C7). Perturbing a synthesis operator by $\delta$ in norm when both smallest singular values exceed $c_0'>0$ changes its range projector by at most $2\delta/c_0'$. Indeed compare unit vectors in each range to their images with the same coefficients in the other and decompose the projector difference. The last two $F_j$ are $o(1)$ from the last cosines by (P3). This proves (T8) without needing an upper spectral bound on the entire moment matrix.

With $I=0,\ldots,k-2$ we have
$$
 \sum_{j<k} s_j^2\|(R-R_0)_{j,\cdot}\|^2=o(s_k^2),\qquad
 \|(R-R_0)_{k,I}\|=o(1).
 \tag{T9}
$$
For the first estimate interpolate the two response Gram matrices linearly. The derivative formula of NOTES §3 on each section $[j]$ bounds the norm of the last row derivative by $C_\zeta\|J_{[j]}\|_{\rm HS}$, using the last row norm of $R$ instead of its full norm when multiplying $R^{-1}\dot R$ by $R$. Integrate and apply (T7). Thus the entire difference through row $k-1$ is $o(1)$ in Hilbert–Schmidt norm, since $s_j\ge s_{k-1}$ there. For the second estimate subtract the equations $R_{II} R_{k,I}^\mathsf T=M_{I,k}$ with $M$ the corresponding Gram matrix. Use (T7), the bounded inverse and the first estimate.

The remaining rows past $k$ have combined weighted norm $O(s_{k+1})$. Since $L$ is bounded and $Le_k=e_k+o(1)$, (T8)–(T9) in particular show that all variation in $V$ outside columns $k-1,k$ is $o(s_k)$ in Hilbert–Schmidt norm.

**Separating a common block.** We detail a small change of purification needed because the low columns of $V_0$ may still overlap the two signal directions. Let $\Pi$ project on the span of columns $I$ of $V_0$, and let $P_I$ be the coordinate projector on those indices in the pupil. Then
$$
 \|\Pi-P_I\|=O(\Delta/k).
$$
Indeed the top square $I$ block of these columns has inverse norm $O(1/s_{k-2})$ by its three triangular factors. The graph of their lower rows over the top square is $L_{I^c I}L_{II}^{-1}$ plus a term of norm $O(s_{k-1}/s_{k-2})$ from the remaining rows of $\operatorname{diag}(g_j)R_0$, by the row norm bound. The crossing block of $L$ has norm $O(\Delta/k)$ by (6)–(7), since every crossing has distance at least two at equal parity and further ratios are geometric. The graph estimate implies the projector bound by comparison in both directions.

Split the rows by $\Pi,1-\Pi$ and the columns by indices through $k-2$ and above. Replace the low columns by those of $V_0$ at $o(s_k)$ cost by (T9). Replacing their top-right neighboring block by its member-0 value also costs $o(s_k)$, since by (T8)–(T9) the high-column variation to this precision lies along $e_k$ and $\|\Pi e_k\|=O(\Delta/k)$. We thus have the block form
$$
 \begin{pmatrix}A&B\\0&D\end{pmatrix},
 \qquad \|A^{-1}\|\lesssim1/s_{k-2},\quad
 \|B\|_{\rm HS}=O(s_k),\quad \|D\|_{\rm HS}=O(s_{k-1})
$$
with common $A,B$. Indeed the high columns are
$$
 g_{k-1}Le_{k-1} R_{k-1,k-1}+g_k Le_k R_{k,k-1},
 \qquad g_k Le_k R_{kk}
$$
up to total $O(s_{k+1})$ including the further columns. Now $\|\Pi Le_{k-1}\|=O(\Delta/k)$ and $s_{k-1}\Delta/k=4s_k$.

Right multiply by the unitary exponential of the real skew block matrix with top-right block $-A^{-1}B$, bottom-left its negative transpose and zero diagonal blocks. This preserves the represented state for the actual purification. In first order it kills $B$ and adds a bottom-left block of norm $O(s_{k-1}s_k/s_{k-2})=o(s_k)$. The first-order change has norm $O(s_k)$, so all higher orders together are $o(s_k)$ since the generator has norm $O(s_k/s_{k-2})$. This proves approximation by a direct sum of $A$ and $D$ to $o(s_k)$ in Hilbert–Schmidt norm.

Use as first vector of the new two-mode basis the normalized projection of $Le_{k-1}$ onto the complement of $\Pi$, as second the normalized projection of $Le_k$ orthogonal to both lower spaces. These are $o(1)$ from the corresponding coordinate vectors by (7) and the projector bound. By (T8)–(T9) the high block $D$ in this basis is, up to the same $o(s_k)$ error,
$$
 \begin{pmatrix}u_0&0\\g\alpha&g\sqrt\beta\end{pmatrix},
 \qquad u_0=g_{k-1}(R_0)_{k-1,k-1}\|(1-\Pi)Le_{k-1}\|,\quad g=g_k .
$$
The first entry is retained with its exact common value since an $o(1)$ relative approximation there alone would be inadequate. The high block has trace weight varying by $O(s_k^2)$. Normalize the common low block by a scalar for each parameter so the whole purification has unit norm. This costs $o(s_k)$ since its norm tends to 1 and all previous approximation errors are $o(s_k)$. The normalized state within the low block is common.

The resulting states have form (T5). The TV discrepancy of any measurements on $n$ copies is at most $\sqrt n\,o(s_k)=o(1)$ by the purification test of NOTES §3. Here $u_0\asymp s_{k-1}$ and $g_k\sim\sqrt{2\pi}s_k$ by (C2). By the reverse part of §4 and the known shift in (T3), the entire data law of any joint procedure on the chosen family can be simulated from (T1) to vanishing TV error, uniformly on the interior box.

For a risk lower bound, keep just the required last one or two coordinates. Subtract the known offsets for the common lower moments before adjustment. Their remaining targets converge uniformly to those in (T1), as the adjustment changes the coordinates by $o(1)$. Clip the remaining estimates to a fixed box containing these bounded targets. The simulation therefore gives the minimax lower bound for (T1) on the interior box. Exhausting the parameter rectangle by such boxes gives the full bound by uniform continuity of the states and targets and bounded clipped loss, uniformly over rules. The same continuity permits approximation of any design triple by the finite patterns of §3. Taking the supremum proves the lower risk inequality in (T2).

### 7. From the risk curve to a count

In (T1) the targets are uniformly bounded because $|h|\le2+\log(1/w)$ and $r\le w$. Thus one can always clip the estimates to a common bounded box. The coherent inner products and the Poisson laws are continuous in $N$ uniformly in all other parameters on bounded $N$ intervals. This proves continuity of $R_p$ including at zero by a uniform risk comparison. It is strictly positive at finite $N$. Take $w=1,a=h=0,t=\pm1$ with zero Poisson count. The first targets are $\pm c$ and the coherent states have nonzero overlap. The testing argument of NOTES §3 applies. At $N=0$ the identical observations give risk at least $c^2$ by the midpoint argument.

For every $\delta>0$ there is an unbiased rule in (T1) at exposure $\delta$ with a uniform finite variance bound $C_\delta$, tending to zero for large $\delta$. Indeed one can measure a coherent vector $|z\rangle$ at real $z$ to obtain a normal variable with mean $z$ and variance $1/4$. Map it isometrically to the square root of that normal density in $L^2(\mathbb R)$, which has the same pairwise inner products by Gaussian integration, and measure position. Dividing the observation by $\sqrt\delta$ gives $Z$ with mean $\sqrt{r b}\,t$ and variance $1/(4\delta)$. Use
$$
 c\sqrt{r/b}\,Z,\qquad
 2c\left(h\sqrt{r/b}\,Z+ Z^2-1/(4\delta)+P/\delta\right).
$$
Both $\sqrt{r/b}$ and $h\sqrt{r/b}$ are uniformly bounded since $r/b=2w(1+a)$, so the variance claims follow from the normal and Poisson moments.

At exposure $N+\delta$, split the coherent vector and thin the Poisson count to get independent problems at $N$ and $\delta$. For each design triple combine an arbitrarily nearly optimal estimator at $N$ and the unbiased one at $\delta$ by a deterministic convex combination. Their error cross term is zero. Optimizing the combination using the common risk upper bounds gives
$$
 R_p(N+\delta)\le R_p(N) C_\delta/(R_p(N)+C_\delta)<R_p(N).
$$
Hence the root in (T2) exists and is unique. Bracket the counts by rounding the photon numbers corresponding to any two fixed positive exposures just below and above it. Monotonicity in the photon budget and the first line of (T2) prove the second line.

**Meaning of the formula.** It defines the limit constants by a bounded statistical problem. They can in principle be enclosed by finite optimizations. The squared tails of the coherent vector and the Poisson observation are bounded by Poisson tails at mean at most $N$, so truncation has uniform trace control as in §4. The slice $w$ near zero or $|a|$ near 1 contributes uniformly vanishing risk by outputting zero there, since $r(1+|h|)$ tends uniformly to zero on those slices. On the remaining compact set take finite nets of designs, unknowns and clipped estimates. Risk changes are bounded by the maximum loss times trace distance plus the uniform change in the loss at fixed data, using the explicit inner products and targets. The truncated finite problem for each design is a semidefinite program in the outcome effects with a risk inequality for each possible parameter. This describes a reduction, without claiming any numerical computation of the constants.

