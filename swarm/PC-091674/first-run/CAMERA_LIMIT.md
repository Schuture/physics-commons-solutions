# An asymptotically exact camera threshold

**Proved.** Keep $0<\tau\le1/10$ fixed and the full width range of [NOTES.md](NOTES.md). Even to *relative error in the counts*, one scalar nuisance parameter suffices in the asymptotic minimax camera calculation. It measures the contrast of the dark fringes at large distances. The correction $r_m$ of (3) remains important. The sharper formula below uses the same two Gram matrices with modified weights, a one-variable maximization and the minimax risk of a bounded normal mean.

### 1. Formula

Let $G(w,I)$ be the minimax squared risk for estimating $t\in[-w,w]$ from a real normal observation of mean $t$ and variance $1/I$. Put $G(w,0)=w^2$. Use
$$
 c=2\sqrt{2/\pi},\quad S=s_m(2\Delta),\qquad
 f_\Delta(u)=\frac{\sin^2(\Delta u)}{\sin^2\Delta}.
$$
For $0<q<1$ let $D(u)$ be the positive affine function of $f_\Delta(u)$ for which
$$
 \int \frac{d\nu}{D}=1,\qquad \int f_\Delta\frac{d\nu}{D}=q,\qquad
 W_\Delta(q)=\exp\left(-\int\log D\,d\nu\right).
$$
The measure $\nu$ is the arcsine law of NOTES. Set
$$
 V=1-2q\sin^2\Delta,\qquad z=\frac{V}{1+\sqrt{1-V^2}} .
$$
For the same polynomials $P=b_m+\sum_{j<m,\ j\ge1} x_j b_j$ as in (3), write $A(P),B(P)$ for the first and second integrals in (3) without any multiplicative weights. Define
$$
 \begin{aligned}
 J_m(q)&=\frac{4}{r_m(\Delta)^2\sqrt{1-V^2}}\,
 \min_P\{(1-z)A(P)+z B(P)\},\\
 \mathcal D_{m,\Delta}(T)&=
 c^2\sup_{0<q<1} G\big(W_\Delta(q),T J_m(q)\big).
 \end{aligned}\tag{D1}
$$
This uses only known functions and real Gram matrices. The index $m$ on $J_m$ suppresses the dependence on $\Delta$.

Let $\mathcal R_D(n,m,\Delta)$ be the camera minimax risk. Uniformly for $T=n S^2 r_m^2$ in any compact subinterval of $(0,\infty)$, as $m\to\infty$,
$$
 \begin{aligned}
 \mathcal R_D(n,m,\Delta)&=\mathcal D_{m,\Delta}(T)+o(1),\\
 n_D(m,\Delta,\tau)&\sim\frac{T_{m,\Delta}(\tau)}{S^2 r_m^2},\qquad
 \mathcal D_{m,\Delta}(T_{m,\Delta}(\tau))=\tau^2 .
 \end{aligned}\tag{D2}
$$
The root is unique and stays bounded above and away from zero for each such $\tau$. Consequently with $p$ the parity and $N_p$ from [TRANSITION.md](TRANSITION.md),
$$
 \frac{n_D}{n_Q}\sim
 \frac{2\pi T_{m,\Delta}(\tau)}{N_p(\tau)}\,
 \frac{s_{\lceil m/2\rceil}(\Delta)^2}{S^2r_m(\Delta)^2}.
 \tag{D3}
$$
These constants are specified by decision problems. We make no claim to have numerically solved them.

### 2. The available interval

Use $\eta_j=\int T_j\,d\mu$, without the $\sqrt2$ factor. At given lower moments through $m-1$, the admissible interval for $\eta_m$ is $[l-w,l+w]$. Here $w$ is the squared residual for predicting $Z^{m-1}$ by $1,Z,\ldots,Z^{m-2}$ for the symmetric lift $Z=e^{i\theta}$, $\cos\theta=u$, and $l$ is the inner product of the projections of $1,Z^m$ onto $Z,\ldots,Z^{m-1}$. Indeed the two end residuals have the same squared norm $w$ by shifting and reversing, and their mutual inner product is $\eta_m-l$. Positive semidefiniteness is equivalent to the claimed interval by projection, and suffices by the unitary shift moment construction of COLLECTIVE §5. When $\mu\ge\zeta\nu$ the interval endpoints are Lipschitz in the $\ell^1$ norm of lower moment perturbations within this class, uniformly in $m$ at fixed $\zeta$. The Toeplitz matrices have lower bound $\zeta$ and change in operator norm by at most twice that perturbation. Each projection coefficient vector has norm at most $1/\sqrt\zeta$, and the projection equations or the Schur complement formulas give the Lipschitz bound.

The quantity $w$ is concave in $\mu$ since it minimizes integrated squared moduli of monic polynomials. It is invariant under reflection, hence cannot decrease on symmetrizing. Also
$$
 w\le 1-\eta_2^2\quad(m\ge3)
$$
by predicting with $Z^{m-3}$ alone. Thus $w$ tends uniformly to zero if $q=\int f_\Delta\,d\mu$ tends to either endpoint. Indeed $f_\Delta$ and $1-f_\Delta$ are uniformly comparable to $u^2$ and $1-u^2$ respectively, using the sine addition formula.

For $q$ in any fixed compact subinterval of $(0,1)$ we claim
$$
 w\le W_\Delta(q)+o(1),\qquad
 w\ge W_\Delta(q)\quad\text{for }\mu=\nu/D .
 \tag{D4}
$$
To see first that $D$ exists, take the density proportional to $(1+\lambda f_\Delta)^{-1}$ relative to $\nu$ for $-1<\lambda<\infty$. Its expectation of $f_\Delta$ decreases continuously and strictly from 1 to 0. The derivative is the negative covariance of $f_\Delta$ with the strictly increasing function $f_\Delta/(1+\lambda f_\Delta)$. At the first endpoint the normalizing integral diverges from the region $|u|\approx1$. At the other endpoint the mass concentrates near zero since the integral is at least a constant times $\lambda^{-1/2}$ and the contribution away from zero is $O(\lambda^{-1})$. These bounds are uniform by the comparisons just given. Hence $D$ and its reciprocal are uniformly bounded on compact $q$ ranges, also in the limit $\Delta=0$ with $f_0(u)=u^2$.

For the upper bound in (D4), expand
$$
 \log D(\cos\theta)=b_0+2\sum_{j\ge1} b_j\cos(j\theta).
$$
The coefficients are $O(j^{-2})$ uniformly on the compact ranges by two integrations by parts since the second derivatives are uniformly bounded. The power series of $A(z)=\exp(\sum_{j\ge1}b_j z^j)$ has constant coefficient 1 and uniformly small absolute tails on the closed unit disk. Indeed majorize by the exponential of $\sum C j^{-2}z^j$, with finite coefficient sum. On the circle $|A|^2=D e^{-b_0}$. Use $Z^{m-1}$ times the degree-$(m-1)$ truncation of $A(1/Z)$ as a monic competitor. Its squared norm is $e^{-b_0}\int D\,d\mu+o(1)=W_\Delta(q)+o(1)$ since the mean of $D$ is fixed by $q$. For the lower bound under $\nu/D$, Jensen's inequality applied to $|P|^2/D$ for a monic $P$ on the circle gives at least $e^{-b_0}$. Each root $\alpha$ contributes $\log\max(1,|\alpha|)$ to the circular mean of $\log|Z-\alpha|$ by the log series inside and outside the unit circle, also on the circle by the integrable logarithmic singularity. This proves (D4), and $W_\Delta(q)$ itself tends to zero uniformly at the endpoints by the bound with $\eta_2$.

### 3. The efficient camera contrast

For $j\ge1$ put $Q_j=\sqrt2\,p_j$ with $p_j$ as in NOTES §6. Thus
$$
 p_\mu=p_\nu+\sum_{j\ge1}\eta_j Q_j .
$$
At a reference law $p_*=p_{\mu_*}$ write
$$
 U=Q_m+\sum_{j<m,\ j\ge1} v_j Q_j,\qquad
 I_m(p_*)=\min_{v}\int U^2/p_* .
$$
Use $U$ for the minimizing residual. For the present analysis assume $p_*\asymp p_\nu$ with fixed comparison constants. This holds whenever $\mu_*\ge\zeta\nu$ at fixed $\zeta$, since each point density is bounded by $C p_\nu$ by the sine estimates in NOTES §4. We prove
$$
 I_m(p_*)\asymp S^2 r_m^2,\quad
 \sum_{j<m}|v_j|\lesssim\sqrt{\Delta/m},\quad
 \sup_x |U(x)/p_*(x)|=o(1) . \tag{D5}
$$
More precisely put $\rho_m(p_*)=\min_P\|\mathcal P P\|_{1/p_*}$ with $P$ as in (3) but using the phased basis $i^j b_j$ instead, last coefficient 1. The norm here is the real density norm with weight $1/p_*$ and $\mathcal P$ is as in (14). Then
$$
 I_m(p_*)=(8+o(1))S^2\rho_m(p_*)^2 .
 \tag{D6}
$$
By (13)–(14) the density norm is uniformly comparable to the polynomial norm in (3) after applying $\mathcal P$. Take a linear combination of the $Q_j$ through $m$ with coefficient vector $v$, and represent the density as $\mathcal P\mathcal J P$ by NOTES §5 with arbitrary phased coordinates $x$. Its norm is $(1+O(m^{-1/2}))\|\mathcal P P\|_{1/p_*}$ by (18). With $I=1,\ldots,m$, $D_s=\operatorname{diag}(d_j)$, $d_j=\sqrt{s_j(2\Delta)}$, the inverse formula is
$$
 v=2^{-1/2}D_s^{-1} E_{II}^{-1} D_s^{-1}x .
$$
As a functional of $P$ the last component satisfies
$$
 \sqrt2 S v_m=(E_{II}^{-1})_{mm} x_m+
 O\left(\frac{\sqrt{\Delta/m}}{m}\right)\|\mathcal P P\|_{1/p_*}.
$$
This follows from (17). The scalar $(E_{II}^{-1})_{mm}$ converges uniformly to $1/2$ by the proof of (C2), now with Chebyshev polynomials on both sides and the positive exponential with row phases $i^{-j}$. The two limiting triangular sequences are the same as in that proof at $z=2\Delta/4$, the leading diagonals are both $\sqrt2$, and dropping the zero index does not change the reversed limit. The functional $x_m$ has norm exactly $1/\rho_m(p_*)\asymp 1/r_m$. Thus the displayed error is a vanishing relative error by (4). Taking the inverse squared norm of $v_m$ proves (D6).

For any coordinate $v_j$ the same expansion bounds its functional norm by
$$
 \frac{C}{S r_m}\frac{d_m}{d_j}. \tag{D7}
$$
Applying this to the minimizing density proves the second estimate in (D5) by (6). Each $|Q_j|\le2p_\nu$ and for later use we have the summable tail bound
$$
 \sup_x |Q_j(x)/p_\nu(x)|
 \lesssim (j+1)^2(2\Delta)^j/(j!\Delta^2)\qquad(j\ge2).
 \tag{D8}
$$
Indeed in Fourier space use the triangular factor and the Taylor remainder after removing powers of degree $<j$ as in [LOG_LAW.md](LOG_LAW.md). Up to two derivatives of the contrast factor on the band are bounded by $C(j+1)^2(2\Delta)^j/j!$, by differentiating and using the remaining moment cancellations. The triangular factor gives the same bound on the total variation of the second distributional derivative, including the finitely many derivative jumps. Fourier inversion bounds $(1+x^2)|Q_j(x)|$ accordingly and $p_\nu(x)\gtrsim\Delta^2/(1+x^2)$. This proves (D8), the last estimate of (D5), and uniform relative convergence of the density expansion.

One further estimate from NOTES §6 will be needed. For any bounded tail coefficients of modulus at most 2, write the corresponding density tail as
$$
 \sum_{j>m} c_j Q_j=\sum_{j=1}^m e_j Q_j+R,\qquad
 \sum_j|e_j|\lesssim\sqrt{\Delta/m},\qquad
 \|R\|_{1/p_*}=o(S r_m). \tag{D9}
$$
Use the low-coordinate cancellation $B_{II}^{-1}B_{IJ}$ there, with $J$ the tail. The individual coefficients are bounded by $C d_{m+1}/d_j$, and the remaining weighted norm by $C m s_{m+1}(2\Delta)/\sqrt\Delta=o(Sr_m)$. This bound also holds for the weight in (13). All these estimates are uniform in the stipulated class of references.

### 4. Why one scalar describes the worst reference

Symmetrizing the reference cannot increase $I_m$. Indeed the integral of $U^2/p_*$ is jointly convex in the contrast and reference by Cauchy–Schwarz. Reflecting the minimizing contrast and multiplying by $(-1)^m$ leaves the leading coefficient 1 and yields the minimizing value for the reflected reference. Average these two competitors. Symmetrization also cannot decrease $w$ by §2, and preserves $q$. We now show for symmetric references in the comparison class of §3 with $q$ in a compact interior interval,
$$
 I_m(p_*)/(S^2r_m^2)=J_m(q)+o(1) . \tag{D10}
$$

Replace $1/p_*$ in $\rho_m$ by
$$
 W_V(x)=\frac{2\pi x^2}{1-V\cos(2x)} .
$$
For $|x|>\Delta$ the relative error is bounded by $C\Delta/|x|$, since replacing $(x-\Delta u)^2$ by $x^2$ in the denominators leaves average sine-squared numerator $(1-V\cos(2x))/2$. More explicitly $1/p_*$ lies between $W_V(x)(1-\Delta/|x|)^2$ and $W_V(x)(1+\Delta/|x|)^2$ there. The norms are comparable on the bandlimited densities under consideration by (13)–(14), since $1-V\cos(2x)\asymp \sin^2x+\Delta^2$. For $\Delta\to0$ they are even relatively equivalent uniformly on that space. On $|x|\ge\sqrt\Delta$ use the relative error bound, and on the remaining interval use boundedness of the two weights and $\|p\|_\infty\lesssim\|p\|_2$ by the finite Fourier band. This costs $O(\sqrt\Delta)$ in relative squared norm.

For sequences with width bounded away from zero we need equivalence only on the two normalized residuals. Here each norm on the polynomial image space is uniformly equivalent to the norm in $L^2((1+x^2)dx)$ by the same comparisons. Pass to a subsequence of widths and references converging in width and weakly as measures on the compact support in $u$. The weight functions divided by $1+x^2$ converge uniformly along this subsequence. For $W_V$ this is immediate. For $1/p_*$, on bounded $x$ it follows by continuity of the sinc kernel and the uniform lower bound. In the tails use the displayed relative error and the uniform bound on $W_V/(1+x^2)$.

For either varying weight the minimizing residual with unit norm is weakly null in the closure of the increasing polynomial image spaces in $L^2((1+x^2)dx)$. Indeed it is orthogonal in the varying metric to every fixed smaller space eventually. The limiting metric is equivalent and the convergence just proved permits passage to that metric, so density proves weak convergence. Band limitation now gives convergence to zero at each point since evaluation is bounded by the $L^2$ norm. The two weights give squared norms differing by $o(1)$ on these residuals. On compact intervals use dominated convergence and in the tails use the relative error bound. Test the two minima against each other's residuals to obtain relative equivalence of the minimum norms. This subsequence argument and the small-width case prove the assertion uniformly.

Finally
$$
 (1-V\cos(2x))^{-1}=(1-V^2)^{-1/2}
 \sum_{j\in\mathbb Z}z^{|j|} e^{2ijx}.
$$
Exactly as in (14), Plancherel gives the squared norm with $W_V$ as
$[(1-z)A(P)+z B(P)]/(2\sqrt{1-V^2})$.
Phases leave the minimum unchanged since parity is orthogonal for this even weight. Substituting in (D6) proves (D10). In particular $J_m(q)$ is bounded above and below by positive constants on compact interior $q$ intervals. Its lower bound is uniform on all $0<q<1$, by $(1-z)/\sqrt{1-V^2}\gtrsim1$ and $z/\sqrt{1-V^2}\gtrsim 1/\Delta$.

### 5. Upper bound by a normal observation

First suppose $\mu\ge\zeta\nu$ with $\zeta>0$ fixed. Use $n_0=\lceil n/\sqrt m\rceil$ photons in the projection estimator (19) on **all** $m$ degrees. Retain the first $m-1$ Chebyshev moments for design and the first $m-1$ Legendre targets for output. The root mean square of the lower Chebyshev $\ell^1$ error and the lower Legendre Euclidean error are both $o(1)$ uniformly. Indeed the functional bound (D7) also holds with the weight of (19) by the norm equivalence. The sum of standard deviations of the lower moment estimates, even weighted by $\sqrt{m-j+1}$ to account for (8), is bounded by
$$
 \frac{C}{\sqrt{n_0} S r_m}\sum_{j<m}\sqrt{m-j+1}\,d_m/d_j
 \lesssim m^{1/4}\sqrt{\Delta/m}=o(1).
$$
For bias use (D9) with its individual bounds and (D7) on the projected remainder.

Choose nearest lower moment estimates in $\ell^1$ among measures dominating $\zeta\nu$, and use any representative $\mu_*$ of those estimates as reference, again allowing a finite net of vanishing mesh. Then the inferred center and radius $l_*,w_*$ are consistent by §2. The known lower contribution converting $\eta_m$ to $\beta_m$ using (8) has root mean square error $o(1)$ by the bounded entries. Also
$$
 \sup_x |p_\mu(x)/p_*(x)-1|=o(1)
$$
in probability uniformly, by $|Q_j|\le2p_\nu$ for the lower terms, (D8) for the rest, and $p_*\ge\zeta p_\nu$.

On the $n'=n-n_0$ remaining photons measure positions, using $U$ from §3. Form
$$
 Z=\frac{1}{I_m(p_*)}
 \left[\frac1{n'}\sum_{i=1}^{n'}\frac{U(X_i)}{p_*(X_i)}
      -\int U p_\nu/p_*\right].
$$
Conditionally on the pilot, $Z$ has mean $\eta_m+o(1)$ uniformly. This uses orthogonality to the lower contrasts, $\int U Q_m/p_*=I_m(p_*)$ and (D9), since the final projected change $e_m$ is $o(1)$ and the remainder has norm $o(\sqrt{I_m})$. On pilot events with probability tending to one, the single summand has variance $(1+o(1))I_m(p_*)$ since the relative density discrepancy vanishes and $\int U=0$. By (D5), each centered term after division by $n'I_m(p_*)$ is uniformly $o(1)$, since $n'I_m$ stays in a compact positive interval. The Lindeberg central limit theorem gives a normal observation with the stated mean and precision $n'I_m(p_*)$ in the sense of expectations of bounded Lipschitz functions up to $o(1)$, uniformly on the good pilot events. Uniformity follows by applying the theorem to every sequence and taking a subsequence of the precisions.

Use a nearly minimax bounded rule for $Z-l_*$ and radius $w_*$, restoring the estimated center afterwards. For clarity, $G(w,I)$ is continuous in $w\in[0,1]$ and $I$ in a compact positive interval. Clip outputs to $[-1,1]$, parametrize the mean by $w t$ for $t\in[-1,1]$, and use continuity of normal densities in TV, uniformly in the parameter. Rules can be taken uniformly Lipschitz for any fixed excess risk on this compact set. Choose a finite net in $w,I$, and smooth nearly optimal rules there by a narrow normal convolution. By Jensen this costs at most the excess from adding a small independent normal noise, uniformly small by TV continuity. Thus weak convergence above suffices and small center or radius errors cost $o(1)$ at fixed smoothing. Clipping keeps the contribution of bad pilot events negligible.

By §4 and (D4), the normal risk multiplied by $c_m^2$ for conversion to the last Legendre coefficient, where $c_m=[T_m]a_m\to c$, is bounded by $\mathcal D_{m,\Delta}(T)+o(1)$ up to the chosen excess risk. Indeed $G$ increases with radius and decreases with precision by inclusion and addition of normal noise. Symmetrize the pilot reference in those inequalities and use $q=\int f_\Delta\,d\mu_*$, in a compact interior range because of the reference component. This proves the upper risk bound after sending the excess to zero. For a general object simulate the regularized one by independently replacing positions with known draws from $p_\nu$ with probability $\zeta$. Undo the affine transformation at cost $(1-\zeta)^{-2}$ in risk and then let $\zeta\downarrow0$.

### 6. A least favorable family and a normal lower bound

It suffices to use $q$ in compact interior ranges since $G(w,I)\le w^2$ and $W_\Delta$ vanishes uniformly at the endpoints. Let $\mu_*=\nu/D$ from §1 for such a $q$, so the density relative to $\nu$ is uniformly bounded above and below. Write $l,w$ for its center and radius in §2, with $w=W_\Delta(q)+o(1)$ by (D4). For every $t\in[-w,w]$ take any extension $\mu_t$ of its moments through $m-1$ with final moment $l+t$. For fixed $0<\zeta<1$ take the object $(1-\zeta)\mu_t+\zeta\mu_*$. Its lower moments are still common. The difference in its last moment from the reference is
$$
 a_t=(1-\zeta)(l+t-\eta_m(\mu_*)).
$$
The camera difference from $p_*$ is $a_t Q_m$ plus a higher tail. Apply (D9) to this tail. Change the object further by the signed measure
$$
 2\left[\sum_{j<m,\ j\ge1} a_t v_j T_j-\sum_{j=1}^m e_j T_j\right]d\nu
$$
with $v_j$ from the residual $U$. This has zero mass and sup norm relative to $\nu$ tending uniformly to zero by (D5) and (D9), so positivity holds. If any atoms occur, the minimax lower bound still applies by bounded clipping and approximating them by densities as in COLLECTIVE §5. The last target changes by $o(1)$ because of (8).

For this modified family the camera densities are $p_*+a_t U+R_t$ where $\|R_t\|_{1/p_*}=o(S r_m)$. The simpler laws $p_*+a_t U$ are positive and dominate $p_*/2$ for large $m$ by (D5). Their $n$-copy TV discrepancy from the actual laws tends uniformly to zero by the product chi-squared bound. After subtracting a common known offset, the last target in this experiment is $c_m(1-\zeta)t+o(1)$.

For completeness we justify a minimax lower bound from these nearly linear alternatives. Pass along any sequence to a subsequence on which $w$, $nI_m(p_*)$, and $a_0$ converge, with limits $w_\infty,I_\infty,A$. The first two limits are positive by the compact ranges of $q,T$. Under the reference law, with $L_i=U(X_i)/p_*(X_i)$, we have
$$
 \sum_i L_i\ \Rightarrow\ \mathcal N(0,I_\infty),
 \qquad \sum_i L_i^2\ \longrightarrow I_\infty
 \quad\text{in probability for the second sum}.
$$
This is Lindeberg's theorem and the variance bound $n I_m\|U/p_*\|_\infty^2=o(1)$ using (D5). For any bounded values $a_t$ the log likelihoods satisfy
$$
 \sum_i\log(1+a_t L_i)=a_t\sum_i L_i-\tfrac12 a_t^2\sum_i L_i^2+o_{\mathbb P}(1)
$$
by the cubic remainder. The likelihood ratios have bounded second moments $(1+a_t^2 I_m)^n$. On every fixed finite grid in $t/w$, the likelihood vector therefore converges in distribution under the reference to the likelihood vector for one normal observation of precision $I_\infty$, mean $A+(1-\zeta)t$ at the limiting grid, against a mean-zero reference.

For any prior on the finite grid this gives convergence of the Bayes squared risk. Indeed for bounded targets $b_i$, prior masses $\pi_i$ and likelihoods $L^{(i)}$, the Bayes risk is the reference expectation of
$$
 \sum_i \pi_i L^{(i)} b_i^2-
 \frac{(\sum_i\pi_i L^{(i)} b_i)^2}{\sum_i\pi_i L^{(i)}} .
$$
This function, defined by zero for zero denominator, is continuous and bounded by a constant times the sum of likelihoods, uniformly integrable here. The negligible changes of target and law cost $o(1)$ with clipped decisions. On a finite grid the largest Bayes risk equals the minimax risk. One proof takes the closed convex hull of risk vectors of bounded rules, with randomization allowed, and separates it from the open orthant of vectors strictly below the minimax value in every coordinate. The separating normal can be normalized to prior weights because the orthant extends to minus infinity in each coordinate. Randomization cannot improve squared loss over its conditional mean. Finally the finite-grid minimax risks tend to the full interval minimax risk as the mesh tends to zero, by uniform continuity in TV and bounded loss.

Subtracting the normal shift $A$, this proves a lower bound of $c^2 G((1-\zeta)w_\infty,I_\infty)$ along the subsequence. Let $\zeta$ decrease to zero, using (D4), (D10) and continuity. Applying this reasoning to nearly maximizing sequences of $q$ proves the matching lower bound of (D2), since endpoint slices can be discarded to arbitrary accuracy. The subsequence proof establishes uniformity.

### 7. Inverting the risk

The functions in (D1) are uniformly bounded above by $c^2$ and decrease to zero uniformly as $T\to\infty$ by $J_m(q)\gtrsim1$ and the direct normal observation. They are continuous for positive $T$ by uniform continuity of the normal laws on compact interior $q$ ranges and the negligible endpoint bound. For each $m,\Delta$, using $q=\int f_\Delta\,d\nu$ gives $W_\Delta=1$ and $J_m(q)\lesssim1$ uniformly. The two normal means $\pm1$ at this design point give a risk bounded away from zero for bounded exposures by testing, and one tending uniformly to 1 before multiplication by $c^2$ as $T\downarrow0$ by the identical-law limit and clipping.

There is a uniform strict decrease wherever the risk stays positive. An observation of precision $(T+\delta)J_m$ can be split by adding independent Gaussian noise into independent observations of precisions $TJ_m$ and $\delta J_m$. Explicitly add to the original observation a centered normal of variance $\delta/[T(T+\delta)J_m]$ for the first and subtract $T/\delta$ times that same noise for the second. Combine a nearly optimal estimate based on the first with the unbiased second observation, as in TRANSITION §7. Writing $F=\mathcal D_{m,\Delta}$ gives
$$
 F(T+\delta)\le F(T) C_\delta/(F(T)+C_\delta),\qquad C_\delta=C/\delta
$$
with $C$ absolute. This proves uniqueness and uniform bracketing of the roots for the stated tolerances. The same strict decrease gives separation from the tolerance at every fixed positive exposure offset above or below the root while staying in a compact positive interval. Monotonicity of the original risk in $n$, rounding the counts at such exposures, and the uniform risk approximation prove the count claim of (D2). Equation (D3) follows by division.

### 8. A formula without growing matrices

**Proved.** In particular if $\Delta\to0$ and $\log(1/\Delta)=o(m^{1/3})$ then
$$
 n_D\sim \frac{\Theta(\tau)\,\Delta^{2/3}}{C_0 m^2}\,[m!(2/\Delta)^m]^2 ,
 \tag{D11}
$$
where $C_0$ is the explicit constant in [FRINGES (F12)](FRINGES.md) and $\Theta(\tau)>0$ here denotes a specific number, the unique solution $u$ of
$$
 c^2\sup_{0<q<1}G\big(4q(1-q),\,2^{5/3}q^{-1/3}u\big)=\tau^2.
$$
More generally for $\log(1/\Delta)=o(m^{1/3})$ with or without shrinking, one may use the variable $u=n C_0 m^2 S^2$ and calculate the risk to $o(1)$ near threshold by
$$
 c^2\sup_{0<q<1}G\left(W_\Delta(q),\,
       \frac{4(1-z^2)^{1/3}}{\sqrt{1-V^2}}\,u\right).
 \tag{D12}
$$
This has no growing Gram matrices.

To verify this, on compact interior $q$ intervals $z/(1-z)\ge1$ for the full width range (use $V\ge\cos(1/2)>4/5$). Apply (F12) with multiplier $z/(1-z)$ in (D1). Then $(1-z)$ times the corresponding product factor is $(1-z^2)^{1/3}$. This proves (D12) by (D2), excluding endpoint slices as before. As $\Delta\to0$, $\sqrt{1-V^2}\sim 2\sqrt q\,\Delta$ and $1-z^2\sim4\sqrt q\,\Delta$. Thus the factor on $u$ is asymptotic to $2^{5/3}q^{-1/3}\Delta^{-2/3}$. Also $W_\Delta(q)\to4q(1-q)$ uniformly on compact interior intervals by continuity of the normalization in §2. To evaluate the limit, at $\Delta=0$ put $a=2q-1$ and use
$$
 \frac1{D(\cos\theta)}=\frac{1-a^2}{1-2a\cos(2\theta)+a^2}.
$$
It has mean 1 and second cosine moment $a$ by the geometric series. The mean log of its denominator on the right is zero by the log series. This gives the asserted limit of $W$. The strict root argument in §7 on the rescaled exposure $u/\Delta^{2/3}$ now proves (D11).

As a check on the interpretation, $\tau^2\Theta(\tau)\to c^2/2^{5/3}$ as $\tau\downarrow0$. The bound $G(w,I)\le1/I$ gives the upper limit. At each fixed $q<1$ in the interior, $I G(w,I)\to1$ for fixed $w=4q(1-q)>0$ as $I\to\infty$ by integration by parts with any smooth prior of finite information inside the interval, as in (V1) of [CERTIFICATES.md](CERTIFICATES.md). Taking $q\uparrow1$ proves the lower limit. This last statement takes the precision limit after the order limit.

