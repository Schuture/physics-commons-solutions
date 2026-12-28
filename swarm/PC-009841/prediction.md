# An exact prediction law after averaging the clicked basis

**Proved analytically.** This refinement of [forecast.md](forecast.md) in the regime $0<f<1,\ f\beta>1$ gives a quantitative benchmark for sequential methods. At a fixed prefix, suppose the predictor can use the whole circuit except that the rows already clicked are given only up to arbitrary unitary mixing among themselves. A predictor using that information can be asymptotically optimal for it in polynomial time. The lost orientation nevertheless makes a strictly positive difference to the optimal squared prediction risk, as proved in [refinement.md](refinement.md). No conclusion on the optimal forecast with the full circuit is inferred from this benchmark alone.

Use the notation of Sections 2–3 of forecast.md. In particular $C$ is the set of clicked rows in the measured prefix and $B$ is the unread set. Put
\[
 c=fp,\quad e=1-f,\quad p=\rho/(1+\rho),\quad
 w=\frac{\rho(2+\rho)}{(1+\rho)^2},\qquad W=P_C+wP_B .
\]
Take a unit top Takagi vector $v$ of $D_W=W^{1/2}RR^tW^{1/2}$, and put $v_g=P_g v/\|P_g v\|$ for $g=C,B$ when the respective projection is nonzero. Write $x$ for the smaller positive root of $\mathfrak b(x)=\mathfrak b(\rho)$ with the function $\mathfrak b$ from forecast.md. Thus $0<x<x_*<\rho$. Define the following constants by a scalar equation with a unique solution $z\in(0,1)$.
\[
 d_C=\frac{z}{1-z},\quad d_B=\frac{wz}{1-wz},\quad
 c d_C+e d_B=x,\qquad
 r_C=1+\rho-d_C,\quad r_B=\rho-d_B .
\]
Both $r_C,r_B$ are strictly positive by comparison with the solution at $\rho$.

Let $\mathcal G$ consist of the prefix mask and the circuit up to rotations of $C$ as described above. For any fixed next unread bit $X_i$ the following limit is in $L^2$ of the true joint experiment:
\[
 \mathbb E[X_i\mid\mathcal G]=
       1-\frac1{1+d_B}
          \exp\left(-\frac{r_B\,b|(v_B)_i|^2}{1+d_B}\right)+o_{L^2}(1),
                         \qquad b=|B| . \tag{1}
\]
Use any value in $[0,1]$ in exceptional cases of a tie or zero projection. The squared prediction improvement over the constant $p$ converges to
\[
               \frac{1}{(1+\rho)^2}\frac{\kappa^2}{1-\kappa^2},
                      \qquad \kappa=\frac{r_B}{1+\rho} . \tag{2}
\]
For $f\beta\le1$ the limiting improvement is zero even given the entire circuit by forecast.md. The coefficient $r_B$ in (1) measures the macroscopic occupation per unread mode in one direction. The term $d_B$ is the remaining density.

## 1. A single separated singular value for the weighted compression

First use the tilted measure $T$ in Section 3 of forecast.md at typical $n,h$ (counts of all photons and clicked prefix rows). We prove the refinement
\[
                    \lambda_2\le b_*+o_P(1)
                    \qquad\text{under }T, \tag{3}
\]
where $\lambda_j$ are the ordered squared singular values of $D_W$. Since $\lambda_1\to b_+>b_*$ as already proved there, this gives a fixed gap.

As in that section, use the joint sphere weighting $|a^\dagger D_W\bar a|^n$ with $a$ initially uniform on $C\oplus B$. Put $y=W^{1/2}a/\|W^{1/2}a\|$ and $u=U^\dagger y$. The conditional density of $u$ against the sphere is proportional to $|\sum_{i\le k}u_i^2|^n$. Given these two directions the remaining isometry is Haar. We use the real Euclidean scalar product and the real symmetric map $A$ of [spectrum.md](spectrum.md), conjugation in the active coordinates and zero elsewhere. Choose the common phase of $y,u$ to make $u^\dagger A u$ nonnegative. As shown there, writing $\tau$ for the active squared length and $\ell=u^\dagger A u$, the weights of $u$ on the real sectors $+1,-1,0$ of $A$ are
\[
           (\tau+\ell)/2,\quad(\tau-\ell)/2,\quad1-\tau,
 \qquad \tau\to\frac{\alpha+\rho}{1+\rho},
 \quad\ell\to\frac{\sqrt{\rho(\alpha+\rho)}}{1+\rho}.
\]
The active real and imaginary parts are orthogonal as real lists. In particular $\tau+\ell>\alpha$ and $\tau-\ell<\alpha$ with probability tending to one. Under a uniform $u$ instead the first two weights both tend to $\alpha/2$.

Fix $\sqrt{b_*}<t<1$. The number of singular values exceeding $t$ is the positive index of the real quadratic form
\[
              (U^\dagger s,A U^\dagger s)-t(s,W^{-1}s)
                              \quad (s\in C\oplus B).
\]
The inverse is taken on the support. This follows by congruence using $W^{1/2}$ and the positive and negative Takagi eigenvalues. Increase one weight in $B$ to one, on the line of $P_B y$, using any such line at zero. This only increases the form. Now $y$ has weight one and in its complex orthogonal complement the weights are one on $h$ dimensions and $w$ on $b-1$ dimensions. Identify the inverse weights there with a deterministic positive diagonal matrix $K$. On the input side the enlarged form, with $V$ a Haar isometry from those $h+b-1$ dimensions to $u^\perp$, is
\[
 (a_0 u+V s', A(a_0 u+V s'))-t|a_0|^2-t(s',K s'),
               \qquad a_0\in\mathbb C .
\]
We prove it is negative definite on the real hyperplane $\operatorname{Re}a_0=0$ with probability tending to one.

By $O(k)\times U(m-k)$ symmetry put $u$ on two active and one inactive coordinates, and take a fixed coordinate space $D$ consisting of those plus one extra active mode. Write $A_0$ for $A$ with all of $D$ replaced by zero. With high probability both
\[
              tK-V^*A V,\qquad H=tK-V^*A_0 V
\]
are positive definite with inverses bounded by constants. Here and below $*$ is the real adjoint. To verify this, the compression of either real map to the complex space $u^\perp$ is complex antilinear with a symmetric matrix having at most $k$ nonzero Takagi values, all at most one. In a Takagi basis this matrix is a convex combination of diagonal matrices with the first $k$ entries signs and the rest zero. Each of those has the same law of its weighted compression norm by right or left unitary invariance of Haar frames, since phases remove the signs. By convexity the expected norm for the original matrix is at most the unweighted Haar expectation with $k$ active modes in dimension $m-1$ and these same output weights $K^{-1}$. By (3) of forecast.md that expectation is at most $\sqrt{b_*}+o(1)$ by boundedness and stability of the unweighted edge bound under bounded size changes. The corresponding norms are uniformly Lipschitz in the Haar matrix, so concentrate. This proves the assertion by congruence, since $K\ge1$.

Write $P_D$ for the orthogonal projection onto $D$ and $\Pi$ for the projection onto $D\cap u^\perp$. Then, in real operator norm on the fixed-dimensional space,
\[
                  M=P_D V H^{-1}V^*P_D=c_m\Pi+o_P(1)
\]
for deterministic bounded $c_m\ge0$ independent of $u$. Indeed clip $H$ from below at a fixed small positive constant before inversion, with vanishing probability of any change. The map of $H$ to this bounded inverse is Lipschitz in Frobenius norm, as follows by writing a scalar Lipschitz function in the two eigenbases and bounding each divided difference. Hence the finitely many entries concentrate. Their expectation is scalar on $D\cap u^\perp$ by unitary invariance there and real self-adjointness, and vanishes along the complex line of $u$. Rotating $D$ carries this construction to any other $u$ in $D$ since $A_0$ vanishes there, proving independence of $c_m$.

We have $c_m\le1-\eta$ for some fixed $\eta>0$ at large sizes. In fact $H^{-1/2}(tK-V^* A V)H^{-1/2}$ is bounded below by a positive constant. The matrix subtracted from identity has the nonzero eigenvalues of $M^{1/2} A_D M^{1/2}$ with $A_D$ the restriction to $D$. The latter has largest eigenvalue at least $c_m-o_P(1)$ by the extra active real coordinate in $\Pi$. This gives the gap.

Maximizing over $s'$ by Schur complementation leaves on $\mathbb C u$ the compression of
\[
                   A_D(1-M A_D)^{-1}-t\mathbf1 .
\]
Indeed the added term from maximizing is $A_D P_D V(tK-V^*AV)^{-1}V^*P_D A_D$, giving this expression by the inverse identity. We can replace $M$ by $c_m\Pi$ with $o_P(1)$ error. Let $P_u$ project onto the complex line and put $J=P_u A_D(1-c_m A_D)^{-1}P_u$ on it. Before subtracting $t$ the resulting compression is $J(1+c_m J)^{-1}$ by $\Pi=1-P_u$ on $D$. The denominators are positive since the smallest eigenvalue of $J$ is at least $-1/(1+c_m)$. In the real basis $u,iu$, $J$ is diagonal since the active real and imaginary lists are orthogonal. Its entry on $iu$ is the weighted average of $a/(1-c_m a)$ over $a=+1,-1,0$ with weights $(\tau-\ell)/2,(\tau+\ell)/2,1-\tau$. This average is smaller, up to $o_P(1)$, than for uniform $u$, since weight on $+1$ decreases and weight on $-1$ increases. The scalar map $x\mapsto x/(1+c_m x)$ is increasing there.

For uniform $u$ the full enlarged frame is Haar, up to the common phase fixing which does not change its subspaces or the eigenvalues. The enlarged weight multiplicities are $h+1,b-1$. Hence the full form is uniformly negative with high probability by the unweighted edge upper bound. In particular the maximum on the coset $iu+\operatorname{ran} V$ is below a fixed negative constant since all these vectors have norm at least one. The same holds for the tilted $u$ by the preceding comparison with the same deterministic $c_m$. This proves negativity on the hyperplane and gives (3) by taking any fixed $t>\sqrt{b_*}$.


## 2. Where the photons go

Use the normalized pair state $\sigma$ with matrix $D_W$ and fixed total $n=2s$ before prescribing the split. The fractions $c,e$ and the constants $d_C,d_B$ refer to the beginning of this file. Denote the other Takagi vectors by $v_j$. Under $T$,
\[
 \frac1m\sum_{j\ge2}\frac{\lambda_j}{\lambda_1-\lambda_j}
             \|P_g v_j\|^2 \ \longrightarrow\
             \begin{cases} c d_C &g=C,\\ e d_B &g=B.\end{cases} \tag{4}
\]
The total limit $x$ follows from (3) of forecast.md by capping between $b_*,b_+$ and using (3) here. We give the argument for the second block.

First work under unweighted Haar and vary $w$ to $w'=we^a$ near $a=0$, writing $D(a)$ for the new matrix. At fixed $\zeta=b_+$ the function
\[
             -\frac1{2m}\log\det(1-D(a)^\dagger D(a)/\zeta)
\]
converges in probability for each sufficiently small fixed $a$ to
\[
                F^{(a)}(x_a)-\tfrac12 x_a\log\zeta ,
\]
where $F^{(a)}$ is (3) of fraction.md with weight $w'$ in the limit, and $x_a$ solves $2(F^{(a)})'(x_a)=\log\zeta$ on the decreasing branch. Here $x_0=x$. To see this, the proof of (2)–(3) of forecast.md depends only on the strict curvature inequality at arguments below the inflection and persists for these weights. The unique inflection stays near its value at zero by the monotonicity in (5) of fraction.md and smoothness. Thus the top stays below $\zeta$ by a fixed margin with high probability. In the series of the determinant the term at pair index $\lfloor mx_a/2\rfloor$ gives the desired lower bound on the logarithm. For the upper bound replace its coefficients by the upper log-concave coefficients $H_t$ in (4) of containment.md. Compare weights $H_t\zeta^{-t}$ at the maximum of the limiting exponent and two nearby arguments on either side. The geometric tail bound from Section 1 of spectrum.md shows concentration inside any such interval. For an explicit upper bound on this central sum one may use Markov at all $O(m)$ indices there and the uniform log Haar-mean formula in (3) of fraction.md, since $H_t\le(2t+1)g_t(w')$. This gives the claimed limit.

The finite function is convex in $a$ wherever the series converges, by its nonnegative coefficients in $w'$. With high probability it is defined throughout a fixed interval about zero by the upper bound at its right endpoint and monotonicity of the series. Its derivative at zero converges to the derivative of the limit by bracketing between the two secant slopes, then shrinking the interval. Differentiating at the optimum gives $e d_B$ in the limit. At finite size differentiation of the determinant gives
\[
            m^{-1}\sum_j\frac{\lambda_j}{\zeta-\lambda_j}\|P_Bv_j\|^2
\]
since $D'(0)=(P_BD_W+D_W P_B)/2$. This trace still converges to $e d_B$ if one caps each $\lambda_j$ at a fixed point between $b_*$ and $b_+$. The capped trace is $m^{-1}\operatorname{tr}[P_B F_0(D_W D_W^\dagger)]$ for a Lipschitz scalar function $F_0$. Its Lipschitz constant on Haar space is $O(m^{-1/2})$ by the eigenbasis comparison above and $\|P_B\|_{\rm F}\le\sqrt m$. This transfers the limit under the at-most-exponential density $T$ by concentration. Remove the top term and replace $\zeta$ by $\lambda_1$ using the gap to prove (4).

Under $T$ the occupation along $v$ in $\sigma$ divided by $m$ converges to $\rho-x$, and the other mean occupations in the Takagi basis are within a uniform $o_P(1)$ of $\lambda_j/(\lambda_1-\lambda_j)$ for $j\ge2$. Indeed apply Section 4 of spectrum.md with (3)–(4). In more detail, the independent bulk pair variables have uniformly geometric tails on the gap event. They are reweighted by $c_{s-N}\mathbf1_{N\le s}$ with $N$ their sum and $c_l=\binom{2l}l/4^l$. Except for probability $e^{-\Omega(m^{1/3})}$ their sum is within $m^{2/3}$ of its conditional mean by the centered exponential moment estimate for independent variables with uniformly bounded exponential tails. That mean is below $s$ by a fixed multiple of $m$ with high tilted probability. On this window the weight is within relative $o(1)$ of a common scalar of order $m^{-1/2}$ by Stirling. Uniform second moments bound the omitted contribution even after this polynomial reweighting. The one-particle matrix is diagonal in the Takagi basis by even occupations.

The total number of particles in $B$ divided by $m$ converges to $e\rho$ under $T$ and $\sigma$ together, by the first split mixture in Section 4 of forecast.md. In particular its mean in $\sigma$ divided by $m$ converges in tilted probability to $e\rho$. Apply (4) to that mean, and use the same argument for $C$, to obtain
\[
       \|P_B v\|^2\to\frac{e r_B}{\rho-x},\qquad
       \|P_C v\|^2\to\frac{c r_C}{\rho-x}. \tag{5}
\]
In $\sigma$ the occupations along the **normalized** block directions $v_B,v_C$, divided by $m$, converge in probability to $e r_B,c r_C$ respectively. For example write $v_B=a v+u'$ with $a=\|P_B v\|$, $u'\perp v$. The occupation of the unit direction of $u'$ has bounded mean on the typical events just proved. The cross terms between $v$ and that direction in the number operator have squared norm on the state at most $O((n+1)(1+\mathbb E N_{u'/\|u'\|}))$ by the occupation basis formula. The square of the bulk number has expectation at most $n$ times its mean. Hence the difference from $a^2 N_v$ divided by $m$ vanishes in second moment there. All claims of concentration refer to the probability of outcomes of the indicated measurement, with no need for simultaneous measurement of noncommuting particle numbers.

## 3. Imposing the photon split

Project onto the split and normalize, calling the resulting state $\sigma^0$. Both numbers $N_{v_C},N_{v_B}$ commute with this projection. Their concentration thus persists jointly under $T$ followed by its split draw. Also in either block the maximal mean occupancy of a unit vector orthogonal to the block direction remains $o_P(m)$ in $\sigma^0$. Indeed such a vector is orthogonal to $v$, so its prior mean is uniformly bounded as above. Its number commutes with the split, thus the conditional mean is at most that bound divided by the probability of the prescribed split in $\sigma$. With probability tending to one this split probability is at least $m^{-3/4}$ for the split actually drawn. For any fixed central window of width $O(\sqrt m)$, the total probability of drawing one of the smaller atoms there is $O(m^{-1/4})$, and these windows are tight by the first split mixture.

These conclusions transfer to the true experiment for statistics of the state **before** the rotation test inside $C$, including the numbers just considered. More precisely, sample $n,h$ as in the true experiment, retain the hidden split, and average the basis inside $C$. Conditional on $n,h$ in a fixed central window, the laws with first and second split mixtures in Section 4 of forecast.md differ only by weights of the splits. On any fixed central split window their ratio is bounded above and below by positive constants, and the windows are tight for both. The same transfer works for every bounded random statistic, including the probability of an exceptional measurement outcome. It applies to (3)–(5) as well. First use the argument on central windows, where all convergence statements are uniform by subsequences, then increase their widths. Thus the indicated concentration statements also hold jointly for the true experiment with the clicked basis forgotten. The construction is equivariant in the unread basis, which is uniform by the unmeasured status of that block.

## 4. Vacuum probability of a random unread mode

We give the reduction to a single-mode formula. Consider a general state on $b$ modes with total $N/b\to\rho$. Assume the occupation of a specified unit direction $v_B$, divided by $b$, tends in probability to $r_B$, and the maximum mean occupancy on $v_B^\perp$ is $o(b)$. Rotate the state and the direction together by a Haar unitary $V$. Use a complex amplitude $\xi$ with density
\[
              \pi^{-b}\langle \xi|\sigma_B|\xi\rangle
\]
on $\mathbb C^b$ where $\sigma_B$ is the unrotated state and $|\xi\rangle$ is a normalized coherent state. This is the Husimi probability law. Its squared radius has gamma law of shape $N+b$ and unit rate. Its projection onto the specified direction has squared modulus distributed as a mixture of unit-rate gammas of shapes $l+1$ with weights the occupation probabilities there. This follows by expanding the coherent vector and integrating angular phases. Also its matrix of raw second moments is the one-particle number matrix plus identity by antinormal ordering. Thus
\[
 \frac{|\langle v_B,\xi\rangle|^2}{b}\to r_B,\qquad
 \frac{\|\xi_\perp\|^2}{b}\to 1+d_B,\qquad
 \frac{\langle\xi_\perp,\xi'_\perp\rangle}{b}\to0
\]
in probability, where the prime is an independent draw and the subscript denotes orthogonal projection off $v_B$. For the last claim the second moment is the squared Hilbert–Schmidt norm of the compressed second-moment matrix divided by $b^2$, which tends to zero by the bound on its operator norm and its $O(b)$ trace.

Write $y=b|(V v_B)_i|^2$ and fix $t>0$. Then in mean square over $V$
\[
 \mathbb E_\xi \exp(-t|(V\xi)_i|^2)
  =\frac{\exp[-t r_B y/(1+t(1+d_B))]}{1+t(1+d_B)}+o_{L^2}(1).
\]
To check, compute the expectation and second moment conditional on $Vv_B$ using one and two draws of $\xi$. In the complement the test row is a uniform complex direction times $\sqrt{1-y/b}$. The two scaled projections of the bulk parts are asymptotically independent circular normals with variance $1+d_B$, by the preceding norms and overlap and by representing a uniform direction as a normalized Gaussian. The shift in each coordinate from $v_B$ has squared modulus $r_B y+o_P(1)$ for bounded $y$. Its phases are immaterial by circular symmetry. The displayed Gaussian integral and its square therefore give the two conditional moments up to $o(1)$ uniformly on bounded $y$ by subsequences. The functions are bounded and $y$ is tight by its unit mean. This proves the mean-square formula.

For each rotation, $(1+t)\mathbb E_\xi\exp(-t|(V\xi)_i|^2)$ differs from the exact vacuum probability on mode $i$ by at most $(1+t)^{-1}$ by the projected gamma formula, since the vacuum term is exact and occupation $l\ge1$ contributes a multiplier $(1+t)^{-l}$. Let $t$ increase after taking the limit. This yields the vacuum probability in (1) and proves the reduction.

Apply it to the unread marginal of $\sigma^0$ at the retained split. Twirling the measured projector in $C$ makes this the correct prediction state given $\mathcal G$ and the totals, by Section 4 of forecast.md. The conditions follow from Section 3 here, by passing to typical sequences (or almost surely convergent subsequences of the bounded conditional errors). The formula on the right of (1) uses no hidden totals. Conditional expectation onto $\mathcal G$ contracts the mean-square error and removes those labels. This proves (1). Finally $y$ tends to an exponential of mean one by the sphere law. Integrating the predicted vacuum probability and its square gives $1/(1+\rho)$ and $1/((1+\rho)^2(1-\kappa^2))$, proving (2). The vector and the formula are computable up to $o(1)$ error in bounded prediction with polynomial bit precision on the typical gap and block-mass event. For example use the power method with a Gaussian start as in forecast.md and enough fixed multiples of $\log m$ iterations for inverse-polynomial vector error, then the elementary exponential at the resulting argument. The scalar constants can equivalently be computed by bisection on the indicated monotone branches.

