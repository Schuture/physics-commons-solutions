# An exact information law at every squeezing and filling

**Proved analytically.** This file gives a scalar variational formula for the entropy density of the full click law and for a prefix of any fixed fraction. The proof uses a positive fraction of auxiliary heterodyne measurements, then takes that fraction to zero. There is no physical loss and the target experiment still has only threshold detectors. This proof is independent of the sign certificates, the spectral-edge estimates and the access lower bounds. The formula supplies the exact exponential obstruction to selecting from circuit-independent proposals. The polynomial-time sampling proof uses this law in the root transfer of [theorem.md](theorem.md).

## 1. Result and the scalar functions

Use $s=\sinh^2r$, $\rho=\alpha s$, $p=\rho/(1+\rho)$, $d=1-p$, $\beta=(1+(2-\alpha)s)/(1+\rho)^2$ at fixed $0<\alpha\le1$, $s>0$. Logs are natural. Let $S_f$ denote the mask on any predetermined $\lfloor fm\rfloor$ modes. Write $D(a,x)=(a+x)\log(a+x)-a\log a-x\log x$ with $0\log0=0$, and $D_{\rm b}(v\|d)=v\log(v/d)+(1-v)\log((1-v)/(1-d))$. Define on $0\le z\le1$ and $0\le u\le-\log d$
\[
\begin{split}
 K(z)&=z\log(1+\rho)-\tfrac\alpha2\log(1+s)\\
     &\quad+\max_{x\ge0}\left\{\tfrac12 D(\alpha,x)
           +\tfrac x2\log\frac{s}{1+s}+D(1-z,x)-D(1,x)\right\},\\
 \phi(u)&=\int_0^\infty e^{-t}
          D_{\rm b}\!\left(d e^u \exp[-(e^u-1)t]\ \big\|\ d\right)\,dt .
\end{split}                                                     \tag{1}
\]
For $z<1$ the maximizer $x=x(z)>0$ is the unique positive solution of
\[
       \left(1+\frac\alpha x\right)
        \left(\frac{1-z+x}{1+x}\right)^2 = \frac{1+s}{s},
 \qquad K'(z)=\log\frac{1+\rho}{1+x(z)/(1-z)} .                  \tag{2}
\]
Use $x(1)=0$, $K'(1)=-\log d$. Define
\[
             \mathcal I(f)=\max_{0\le z\le1}
                   \left[K(z)-zK'(z)+f\phi(K'(z))\right].       \tag{3}
\]
Under the true joint law, $m\to\infty$,
\[
 \begin{split}
  \frac1m\log\frac{P_U(S_f)}{\overline P(S_f)}
       &\longrightarrow\mathcal I(f)\quad\text{in }L^1,\qquad
    \frac1m I(U;S_f)\longrightarrow\mathcal I(f),\\
  \frac1m H(P_U^{(f)})&\longrightarrow
             f[-p\log p-d\log d]-\mathcal I(f)
                     \quad\text{in }L^1\text{ over Haar}.        \tag{4}
 \end{split}
\]
Here $H(P_U^{(f)})$ is the Shannon entropy of the prefix law at the supplied network. In particular (3) with $f=1$ gives the full result. At $f\beta>1$ the answer is strictly positive by the scalar formula alone. In fact at $z=0$ one has $K(0)=K'(0)=0$, $K''(0)=\rho\beta$ by (2), while $\phi(0)=\phi'(0)=0$, $\phi''(0)=1/\rho$ as verified below. Thus the objective in (3) is $\rho\beta(f\beta-1)z^2/2+o(z^2)$. The vanishing for $f\beta\le1$ follows also from the sampler proofs and their typical second moments. Section 1 of [optimal.md](optimal.md) gives an independent analytic verification and proves uniqueness throughout the triangle.

The proof also characterizes the typical state in the unread block. [optimal.md](optimal.md) derives a one-direction representation of the optimal next-bit forecast and its limiting prediction risk directly for the original click experiment. The required direction in that representation is the leading eigenvector of a **conditional quantum one-particle matrix**, which need not be computable in polynomial time by the present method.

## 2. Interpolation and concentration of log probabilities

At finite size measure $i$ output modes with clicks and $j$ different modes by heterodyne. Arbitrary deterministic disjoint sets give the same averages by Haar invariance. The complex heterodyne coordinates are divided by $\sqrt{1+\rho_m}$ with $\rho_m=(k/m)s$. Thus the scalar reference is a standard circular normal with density $\gamma(w)=\pi^{-1}e^{-|w|^2}$. Take the reference on clicks to have independent no-click probability $d_m=1/(1+\rho_m)$. Use the independent product of these references, denoted by $\nu$, and let $P_U^{i,j}$ denote the actual conditional law of all data $O$ in this experiment. Write
\[
 \mathcal L(U,O)=\log\frac{dP_U^{i,j}}{d\nu}(O),\qquad
 F_m(i/m,j/m)=m^{-1}\mathbb E\mathcal L .
\]
When including $U$, the reference draws it from Haar. The mean is relative entropy. Its increments in $i,j$, after multiplication by $m$, are the mean divergences of one conditional outcome from its reference by the chain rule. They are nonnegative and nondecreasing in both counts, by conditional Jensen applied to a fixed next site and permutation symmetry. They are bounded uniformly. For bits this follows from the positive reference masses. For heterodyne the conditional density at a single site is at most $(1+\rho_m)/\pi$ by the coherent-state formula, and the unconditioned expected squared modulus is one by Haar averaging. Thus the continuum limits on the closed triangle $f,g\ge0$, $f+g\le1$ are uniformly Lipschitz. More precisely from every subsequence we can extract a uniformly converging subsequence using nearest grid points, with a Lipschitz limit $F$ convex in either coordinate separately. Rounding within the triangle costs $O(1/m)$ in these means.

We first prove, uniformly on the grids,
\[
             \mathbb E|\mathcal L-\mathbb E\mathcal L|=o(m).
                                                                  \tag{5}
\]
The measured outputs may be strongly dependent, so a concentration argument only for $U$ would be insufficient.

### Smoothing the bits

Give each click a private chance $\epsilon=(m+1)^{-4}$ of being flipped, writing $p^\epsilon_U(o)$ for the resulting density against counting and Lebesgue measure. Write $p_U$ for the original density and $\mathcal L^\epsilon=\log(p^\epsilon_U/\nu)$ evaluated on the **original** outcomes. Since $p^\epsilon_U\ge(1-\epsilon)^i p_U$ and the two laws are within $i\epsilon$ in TV, the expectation of $|\mathcal L-\mathcal L^\epsilon|$ at fixed $U$ is at most $-i\log(1-\epsilon)+i\epsilon$. Use $\log x\le x-1$ where the smoothed density is larger. Changing just one reported bit changes $\mathcal L^\epsilon$ by at most $C\log(m+1)$ at every configuration by the ratio of the two flip-channel probabilities and the fixed reference masses. The smoothed density lies between $\epsilon^i$ times the marginal heterodyne density and that marginal, which is Gaussian with covariance bounded above and below at fixed $s$. Thus the smoothed log has magnitude at most $C(m\log(m+1)+\|w\|^2)$.

### A variance bound in the quantum state

We use the following elementary form of the oscillator gap. If a normalized pure state $\psi$ is the vacuum of a complete family of bosonic annihilators $b_l$, and $B$ is a real multiplication observable of the measurements on a space where these measurements are projective, then
\[
            \operatorname{Var}_\psi B
                   \le \sum_l\|[b_l,B]\psi\|^2 .                \tag{6}
\]
Indeed the total number in this oscillator basis is at least identity off its vacuum. Apply its quadratic form to $(B-\langle B\rangle)\psi$. For ordinary number measurements use the Fock space and the diagonal function of the occupied indicators. For heterodyne one needs a projective realization, which we describe explicitly.

Use the **unscaled** complex coordinate $v$ and map the number vector $|n\rangle$ isometrically to $\pi^{-1/2}e^{-|v|^2/2}\bar v^n/\sqrt{n!}$ in complex $L^2$ of the plane. Multiplication measurements give exactly the heterodyne law. On this larger space the optical annihilator is $\partial_{\bar v}+v/2$ and the additional vacuum annihilator is $\partial_v+\bar v/2$, with $\partial_v=(\partial_{\operatorname{Re}v}-i\partial_{\operatorname{Im}v})/2$. Their adjoints are $-\partial_v+\bar v/2$ and $-\partial_{\bar v}+v/2$. They have the two oscillator commutation relations and common normalized Gaussian vacuum. The products of their adjoints on it have leading monomials $\bar v^a v^b$ times the Gaussian, with lower total degrees, and span densely by Gaussian polynomial completeness. This last fact also follows by taking the Fourier transform of a function orthogonal to all such monomials after multiplication by the Gaussian. The transform is entire with all Taylor coefficients zero. The extra oscillator remains in vacuum. These facts justify (6) for the joint realization.

The annihilators of the actual optical state are obtained by passive mixing and single-mode Bogoliubov transformations with coefficients $\cosh r,\pm\sinh r$ on the squeezed axes (and identity on the others). They are a complete vacuum family since the state is obtained from vacuum by these Gaussian unitaries. Their coefficient map on annihilators and creators has norm bounded in $m$ at fixed $r$. In the sum in (6) we can therefore use the optical annihilators and creators and the additional vacuum operators, up to a constant factor. A click-mode commutator is supported just on transitions between zero and one photons, with coefficient the one-bit difference. Each costs at most $O(\log^2(m+1))$ in squared norm for $B=\mathcal L^\epsilon$. Unread optical modes commute. The heterodyne commutators are multiplication by first derivatives, with only bounded factors from the scaling. Their total squared norm is $O(m)$ as we now verify.

Take the vector-valued heterodyne wavefunction, with other occupation and ancilla indices in its Hilbert space. At each reported bit value the smoothed density is the squared norm of a vector of components obtained by diagonal projection onto the original bit patterns and multiplication by square roots of the flip probabilities. For a squared norm $p=\|v(w)\|^2$,
\[
                       (\partial p)^2/p\le4\|\partial v(w)\|^2.
\]
Sum over the bits and integrate. The sum of squared derivative norms of the original wavefunction in the heterodyne coordinates is $O(m)$ by the annihilation and creation formulas above: each derivative is a linear combination of those oscillators and their adjoints, and the expected total optical number is $ks$. The extra modes are in vacuum. Hence the expected squared norm of the smoothed density score is $O(m)$ under the smoothed law and also under the original by domination. The reference log derivative costs $O(m)$ by the second moments. This proves the commutator bound. These computations can first be made with truncated smooth log and spatial cutoffs and then passed to the number quadratic form. The growth bound and Gaussian tails ensure convergence of the multiplication observables in state norm, and the stated derivative and difference bounds control the commutators (use smooth truncations of derivative at most one). We obtain
\[
                   \operatorname{Var}_{P_U^{i,j}}\mathcal L^\epsilon
                        \le C m\log^2(m+1)                       \tag{7}
\]
uniformly in $U$.

### Varying the interferometer

For a unit Frobenius skew-Hermitian direction $X$, differentiating the optical state along $e^{tX}U$ gives $\sum_{ab}X_{ab}a_a^\dagger a_b\,\psi$. Its component orthogonal to $\psi$ has norm at most a constant depending on $r$. Indeed insert the inverse linear transformation to the vacuum operators. The scalar term is pure phase and the remaining vector consists of two creations with coefficient matrix of Frobenius norm at most a constant times $\|X\|_{\rm F}$ by the operator bounds on the two linear transformations. Its norm is at most $\sqrt2$ times that Frobenius norm by the commutation rule. The same bound holds in the projective realization. Consequently both the original and smoothed **parameter** scores in this direction have squared mean in the sense of second moment bounded by a constant, by the same projected squared-norm inequality with the phase removed.

For $G(U)=\mathbb E_{P_U^{i,j}}\mathcal L^\epsilon$, differentiating the law costs $O(\sqrt m\log(m+1))$ by (7), centering the observable and applying Cauchy–Schwarz. Differentiating the explicit log costs $O(1)$ by the smoothed score bound and domination. All derivatives here may be taken along smooth paths. For detail, the state and its path derivative have finite moments of every fixed order in the measured coordinates, locally uniformly, by the Gaussian wavefunction and its quadratic-action derivative. The differentiated density is bounded in weighted integral by Cauchy–Schwarz between these vectors. The explicit score contribution is integrable by the same domination bound uniformly on the path. One can differentiate on bounded coordinate sets where the smoothed density is positive and pass to the integral along the path by these bounds. This proves the geodesic Lipschitz estimate for $G$. The geodesic and extrinsic Frobenius distances on the unitary group are comparable by taking principal angles. Haar concentration as in [separation.md](separation.md) thus gives $\mathbb E|G-\mathbb E G|=O(\log(m+1))$. Combining with (7) and removing the smoothing proves (5).


## 3. The conditional law of an unread coordinate

Fix a subsequential limit $F$. Take $f,g>0$, $f+g<1$ at a point of differentiability, and grid counts tending there on this subsequence. Write $b=m-i-j$, of order $m$. For an unread location $a$, let $D_a$ be the divergence of the conditional heterodyne law there from $\gamma$, given $U,O$. Define $\bar D=b^{-1}\sum_a D_a$. We have
\[
                      \bar D\ \to\ F_g(f,g)\quad\text{in }L^1 .  \tag{8}
\]
Here and below subscripts $f,g$ on $F$ are partial derivatives. First, $\mathbb E\bar D\to F_g$ by convexity in $g$ on the grid, squeezing an increment between nearby secant slopes. Next reveal $l=\lfloor \tau m\rfloor$ other heterodyne coordinates uniformly sampled without replacement from the unread block with fixed small $\tau>0$. Conditional on the chosen locations and $U,O$, the expected new log likelihood minus the old one is the divergence of the joint conditional law there. It is at least the sum of the $D_a$ on these locations by the chain rule or nonnegative total correlation. Averaging the locations gives $l\bar D$ as a lower bound. By (5) the actual log difference divided by $l$ tends in $L^1$ to $[F(f,g+\tau)-F(f,g)]/\tau$. So does its conditional expectation given $U,O$. This upper bound on $\bar D$, followed by $\tau\downarrow0$, gives convergence in mean of its positive excess over $F_g$. Convergence of the means proves (8).

For two distinct unread coordinates with both measured by heterodyne, their expected conditional mutual information given $U,O$ tends to zero. It is the difference between successive mean increments for an additional heterodyne measurement, both converging to $F_g$ by the same secant argument. Thus the conditional joint distribution of two such coordinates approaches the product of its conditional marginals in mean TV by Pinsker.

Let $w\in\mathbb C^b$ have the joint conditional distribution of measuring **all** unread coordinates by heterodyne, with the scaling used above. This is a positive probability law even after the original click measurements. Write
\[
           v=\mathbb E[w\mid U,O],\quad q=\|v\|^2/b,\quad
           K_0=\mathbb E[(w-v)(w-v)^\dagger\mid U,O].
\]
The following bounds hold in the joint experiment:
\[
       \|w\|^2/b\to1,\qquad
       b^{-2}\mathbb E\operatorname{tr}K_0^2\to0,\qquad
                  q\le p+o_{L^1}(1).                            \tag{9}
\]
The first convergence holds in every fixed $L^k$. Ignoring the earlier results gives the marginal Gaussian law on these unread coordinates, with covariance of bounded norm. Its normalized squared radius concentrates in every fixed moment at its trace mean for that $U$ by diagonalizing the real Gaussian. The trace mean tends to one by Haar concentration (it is a normalized trace of a fixed-rank-fraction compression with Lipschitz constant $O(m^{-1/2})$), and its Haar expectation is one by the scaling. All fixed one-coordinate moments are uniformly bounded. For the second assertion, conditional product approximation for distinct sites gives vanishing off-diagonal squared covariances in expectation. First truncate the two variables to a fixed ball and apply the mean TV bound to their product, then remove the truncation using Cauchy–Schwarz, Jensen and the uniform higher moments. The diagonal terms divided by $b^2$ vanish by the same moment bounds. Finally on a conditional unread state the Husimi mean square in any unit direction is $d_m$ times one plus the mean photon number there, and the mean amplitude is $\sqrt{d_m}$ times the annihilator mean. Thus $K_0\succeq d_m\mathbf1$ by the nonnegative variance of the annihilator, with the same conclusion in every direction. These identities follow by integrating the coherent-state series in the occupation basis, or by the plane realization in Section 2. All moments used are finite almost surely by the unconditional bounds. This gives the last assertion. In expressions requiring $0\le q\le p$ we use $q\wedge p$ without changing any limits.

**Projection lemma.** At an unread site $a$ the conditional scaled heterodyne density converges to that of a circular complex normal with mean $v_a$ and variance $1-q$, in the following sense. The difference tends to zero in mean uniformly on every fixed compact set. The difference of their divergences from $\gamma$ tends to zero in $L^1$ as well. This compares random conditional densities, with no assumption that the whole conditional state is Gaussian.

To prove this, draw two conditionally independent samples $w,w'$. The Gram matrix of $v,w,w'$ divided by $b$ differs by $o_P(1)$ from the matrix with diagonal $q,1,1$ and every off-diagonal $q$. Indeed $\mathbb E[|(w-v)^\dagger(w'-v)|^2\mid U,O]=\operatorname{tr} K_0^2$ and the cross terms with $v$ use $v^\dagger K_0 v\le\|v\|^2\sqrt{\operatorname{tr} K_0^2}$. Use (9). Apply an independent Haar rotation $V$ on the unread block, transforming the circuit with it. This preserves the joint law of the past and circuit and rotates the conditional state and Husimi vectors accordingly. For fixed vectors, the three projections onto the tested output coordinate after rotation are asymptotically jointly circular Gaussian with covariance their scaled Gram matrix, up to transposition convention. Indeed the row is a normalized complex Gaussian, and the normalization divided by $\sqrt b$ tends to one. Uniformity on bounded Gram matrices follows by subsequences. In the limiting comparison one therefore has
\[
            Z,\qquad Z+\sqrt{1-q}\,G,\qquad Z+\sqrt{1-q}\,G',
\]
where $Z$ is circular normal of variance $q$ and $G,G'$ are independent standard circular normals independent of $Z$. For any bounded Lipschitz scalar test, expand the squared difference between its conditional mean on the tested coordinate and its Gaussian mean at $(Vv)_a,1-q$. The two copies and the displayed projection limit make each term converge to the corresponding Gaussian expression with squared difference zero, also for varying $q$ by compactness. This proves weak test approximation in mean square.

Every one-mode conditional heterodyne density is bounded and uniformly Lipschitz, with constants uniform because the scale stays bounded. Indeed the trace distance of two coherent projectors at $z,z'$ is $\sqrt{1-e^{-|z-z'|^2}}\le |z-z'|$ by their overlap. Use the density formula with a trace-one state. The comparison normal has variance bounded below. Testing with compactly supported Lipschitz approximate identities and then using finite nets upgrades the mean convergence to the claimed uniform one on compacts. For divergence use continuity of $x\log x$ on the bounded density interval. On tails one can bound the absolute integrand for a density $p_0$ by
\[
            C(1+|z|^2)p_0(z)+C e^{-|z|^2}
\]
using $x\log x\ge-1/e$ on the likelihood ratio. Its integrated tail in expectation tends uniformly to zero by the fourth moments of the original coordinate and its conditional mean. This proves the lemma.

The divergence of the comparison normal from $\gamma$ is $|v_a|^2-q-\log(1-q)$. Average over the $b$ sites, use (8), and put $u=-\log(1-q)$. Then
\[
                              u\to F_g(f,g)\quad\text{in }L^1 .  \tag{10}
\]
In particular $F_g\in[0,-\log d]$. With the clipping convention the average of $|v_a|^2-q$ is $o_{L^1}(1)$.

For a click instead, the conditional vacuum probability is $\pi d_m$ times the conditional scaled heterodyne density at zero. This follows directly from the coherent projector at zero. The projection lemma therefore gives
\[
              \Pr(X_a=0\mid U,O)
                      =\frac{d}{1-q}\exp(-|v_a|^2/(1-q))+o_{L^1}(1).
\]
After Haar rotation of the unread block, $|v_a|^2$ has the law of $q$ times a scaled sphere coordinate square, tending to $q$ times a unit exponential in the Gaussian comparison. Taking the expected binary divergence, (10) and bounded continuity give the equation
\[
                          F_f=\phi(F_g) .                        \tag{11}
\]
This holds almost everywhere in the open triangle, since Lipschitz functions are differentiable almost everywhere. In particular the proof needed positive heterodyne fraction for two-sided derivative control. No assumption of a Gaussian conditional amplitude law at zero heterodyne fraction was used.


## 4. The initial curve

When $i=0$ the actual heterodyne density on the measured $j$ modes is Gaussian. Let $C_U$ be its real covariance in coordinates scaled further by $\sqrt2$ so the scalar reference has covariance identity. By the vacuum identity in [cycles.md](cycles.md), or the single-mode squeezed Gaussian in that proof, the eigenvalues of $C_U$ are bounded above and away from zero uniformly at fixed squeezing. It is the compression of the covariance conjugated by the realified $U$. The Haar mean trace term cancels in the Gaussian divergence, and thus
\[
           F_m(0,j/m)=\mathbb E_U Z,\qquad
                 Z=-\tfrac1{2m}\log\det C_U .
\]
As a function of $U$, $Z$ is $O(m^{-1/2})$-Lipschitz. Differentiate on the line between positive covariances using the uniform lower bound and a Frobenius trace inequality, then telescope the two unitary factors. Hence
\[
                  m^{-1}\log\mathbb E e^{mZ}=\mathbb E Z+O(1/m)
\]
by the Haar concentration bound in separation.md applied to $m(Z-\mathbb E Z)$ and integration of its Gaussian upper tail. But $e^{mZ}$ is $(1+\rho_m)^j$ times the probability of vacuum in the measured set. Averaging over Haar makes the occupations uniform given their total. Consequently
\[
              \mathbb E e^{mZ}=(1+\rho_m)^j
                       \sum_{n\ {\rm even}}\pi(n)
                                      \frac{D_n(m-j)}{D_n(m)}
\]
where $\pi$ is the negative binomial pair law in sampler.md, with $D_n(0)=\mathbf1_{n=0}$. For $j/m\to z<1$ Stirling and the largest-term bound give (1). Indeed on each bounded interval of $n/m=x$ the log summand divided by $m$ has the indicated uniform entropy expansion. Outside a sufficiently large interval use an exponential tail of the total with fixed positive tilt and the ratio at most one, compared to the vacuum term of size at least $e^{-Cm}$. At $z=1$ use the exact all-vacuum probability for $j=m$ and continuity. In particular $F(0,g)=K(g)$.

Differentiating the objective in $x$ yields the equation in (2). Its left side starts at infinity for $z<1$, ends at one, and its derivative has sign given by
\[
               (2z-\alpha)x^2+\alpha(3z-2)x-\alpha(1-z).
\]
If $2z\le\alpha$ this is negative. Otherwise it has a single positive root and the function increases thereafter to one. Since the target is greater than one there is exactly one solution, with negative derivative. This also proves the maximum assertion. At $z=1$ the left side is $x(x+\alpha)/(1+x)^2<1$, giving the maximum at zero. As $z\uparrow1$ the solution tends to zero and $x(z)=O((1-z)^2)$ by the equation (use $x\le C(1-z+x)^2$ near zero). Differentiation in $z$ at the maximizer gives (2) and the derivative at one by continuity. The curve $K$ is convex by the entropy increment argument in Section 2. Direct substitution and differentiation give $x(0)=\rho$, $x'(0)=-2\rho(1+s)/(1+\rho)$ and $K''(0)=\rho\beta$. Its derivative is continuous and ranges from zero to $-\log d$.

## 5. Solving the equation

For $0<u<-\log d$ put $r_0=e^u-1$, $a=d e^u$. Differentiating $\phi$ and integrating by parts gives
\[
       \phi'(u)= r_0 \int_0^\infty t e^{-t}
                  \frac{a e^{-r_0 t}}{1-a e^{-r_0t}}\,dt
                =\sum_{l\ge1}\frac{r_0 d^l(1+r_0)^l}{(1+l r_0)^2}.
                                                               \tag{12}
\]
Indeed the derivative of $e^{-t}a e^{-r_0t}$ with respect to $u$ equals the $t$ derivative of $t e^{-t}a e^{-r_0t}$. Apply this to the binary log odds in the differentiated integral. Each summand is increasing, since after multiplication by positive factors the derivative in $r_0$ has numerator $1+r_0+l(l-1)r_0^2$. Thus $\phi$ is convex, and $0\le\phi'\le1$ since $a\le1$ and $r_0 t/(e^{r_0t}-1)\le1$. Continuity at both endpoints follows from the integral, and near zero the series is geometrically dominated including its fixed derivatives, giving $\phi(0)=\phi'(0)=0$ and $\phi''(0)=d/(1-d)=1/\rho$.

We claim the unique Lipschitz solution of (11) with the stated initial curve, convex in $g$ and with $0\le F_g\le-\log d$ almost everywhere, is
\[
       F_*(f,g)=\max_{0\le z\le1}
          [K(z)+(g-z)K'(z)+f\phi(K'(z))].                         \tag{13}
\]
The maximum of these affine functions is Lipschitz, convex, and has initial curve $K$ by its tangent inequalities. At a differentiability point any maximizing affine function has the gradient of the maximum, so the equation holds there. The derivative bounds are immediate.

For uniqueness let $E=F-F_*$. Then $E_f=B E_g$ almost everywhere, where $B$ is the secant slope of $\phi$ on the two $g$ derivatives, using its derivative when equal. Equivalently integrate $\phi'$ along the segment. Thus $0\le B\le1$, and for almost every $f$ we can choose $B$ nondecreasing in $g$ by convexity in $g$ of both functions and monotonicity of $\phi'$. Differentiate the Lipschitz integral
\[
                     \int_0^{1-f} E(f,g)^2\,dg
\]
for almost every $f$. Its derivative is $-E(f,1-f)^2+\int_0^{1-f} B\partial_g(E^2)\,dg\le0$ by integration by parts against the nonnegative measure $d_g B$ and the endpoint bounds on $B$. This integral starts at zero, so the two continuous functions agree everywhere. All subsequential limits are therefore (13) on the closed triangle. This proof uses no choice of branch at a possible nondifferentiability.

## 6. Removing the auxiliary measurements

Set $g=0$ by continuity in (13). This gives (3) at every $0\le f\le1$, including the corner $f=1$. To replace the product Bernoulli reference by the Haar-mean prefix law, its relative entropy to the product is $o(m)$. Indeed its click fraction tends to $p$ by the total and uniform composition laws, and at fixed count its locations are uniform. The conditional entropy $\log\binom{\lfloor fm\rfloor}{h}$ thus has the same leading mean as the cross entropy to the product. The count adds at most $O(\log m)$ entropy. The negative part of a log density under its own law has mean at most $1/e$, so the log reference ratio divided by $m$ tends to zero in $L^1$. This proves the first two claims in (4) by (5). The normalized negative log of the product reference tends to $f[-p\log p-d\log d]$ in $L^1$ by the count law. Subtract the log likelihood per mode and take conditional expectation given $U$ for the last claim of (4).

For every $f$ with $\mathcal I(f)>0$ and fixed $0<\epsilon<\mathcal I(f)$, a choice among at most $\exp(m(\mathcal I(f)-\epsilon))$ candidates generated independently of $U$ gives TV error tending to one in Haar probability. Use the event that the likelihood exceeds $\exp(m(\mathcal I(f)-\epsilon/2))$. Its true probability tends to one by (4) and for every fixed prefix its Haar probability is at most the reciprocal threshold, since the likelihood has Haar mean one. Apply the union bound. Conversely, with unrestricted computation of the point probabilities, $\exp(m(\mathcal I(f)+\epsilon))$ proposals suffice by clipping the likelihood at $\exp(m(\mathcal I(f)+\epsilon/2))$, since true mass above this cap tends to zero by (4). Use the same normalization and timeout proof as in Section 5 of [containment.md](containment.md). This gives the exact exponential rate in that restricted model. The converse here is a statement about the number of proposals with unrestricted computation. It does not establish a polynomial likelihood evaluator.

For clarity about the zero region in (3), one may already infer $\mathcal I(f)=0$ at $f\beta\le1$ by (4) and the second-moment bounds on typical windows in [fraction.md](fraction.md) or [rates.md](rates.md) with count tails as in forecast.md. Those proofs use integer certificates. The variational formula itself, and the strict positivity result above, are independent of these comparisons.

