# The likelihood at the orientation crossover

**Proved with the first integer certificate, through [window.md](window.md).** There is a second lognormal law, now with the containment tilt as reference. It gives an explicit correction to the determinant sampler. This section concerns parameters approaching the positive critical point with
\[
                  m^{1/4}\Delta_m\to a_0\in(0,\infty).
\]
Use the notation of window.md, $p=\rho/(1+\rho)$, and set
\[
 d_0=\frac{a_0}{\rho(\rho+2)^2},\qquad
 L=\frac{2\rho+1}{\rho^2(\rho+1)^2(\rho+2)^2},\qquad
 \theta=\frac{p^{3/2}}{\rho}\left(\frac{2d_0}{L(\rho+p)}\right)^2 .
\]
For the top Takagi direction $y$ in the $h$ clicked rows of $(RR^t)_{SS}$ put
\[
                 X=\frac{\sqrt h}{2}\left(2-h\sum_{i\in S}|y_i|^4\right).
\]
Use an equivariant choice as in [orientation.md](orientation.md) and put $X=0$ if $h=0$. This is a function of $U,S$ alone. Let $\mathsf R$ be the reference experiment drawing the hidden $n=2s$ and mask as under the Haar mean, then drawing the circuit with density $T_s$ of window.md. Thus $d\mathsf P/d\mathsf R=L_{\rm in}$ with $n$ retained, including value one for vacuum.

We have
\[
          \mathbb E_{\mathsf R}\left|L_{\rm in}
                        -\exp(\theta X-\theta^2/2)\right|\to0 .  \tag{1}
\]
Under $\mathsf R$, $X$ converges to a standard normal. Under the true joint law it converges to a unit-variance normal with mean $\theta$. Consequently
\[
         d_{\rm TV}(\mathsf P,\mathsf R)\longrightarrow 2\Phi(\theta/2)-1
\]
both with and **without** the hidden total, since (1) contracts upon conditioning down and the approximant ignores $n$. These are joint comparisons. There is no assumption that $\mathsf R$ has a Haar circuit marginal after the orientation is ignored. The mean information in the orientation conditional on the subspace and the total as in (12) of window.md tends to $\theta^2/2$ nats.

## 1. One direction carries the leading occupation

Fix counts on the central windows of Section 4 of window.md. Then $\eta=F''(r)\sim d_0 m^{-1/4}$ by (18) there. Use its finite-ratio definitions of $x_*,x_-$ and put $b_*=\exp(2F'(x_*))$. By (8) and (11) there, under the tilted plane
\[
 \log(\lambda_1/b_*)=(1/L+o_P(1))\eta^2,
 \qquad
 (N_1+N_2)/(m\eta)\to 2/L .                                    \tag{2}
\]
Here the $N_i$ are occupations in the pre-orientation state $\sigma$. We prove the needed sharper version of the second singular value estimate,
\[
                       \lambda_2\le b_*+o_P(\eta^2).             \tag{3}
\]

First under unweighted Haar the **largest** squared singular value obeys this upper bound. Indeed couple the Haar plane as $W'$ to a tilted plane of dimension larger by one, using (4)–(5) of window.md with auxiliary density $2j/m=x_*+O(1/m)$ and step $l=\lceil m t_m\rceil$. By interlacing, the top is at most the tilted top. The bound on its log is $2F'(x_*)+O(t_m^2+1/m)$ since $F''(x_*)=0$. Bounded changes of $h,k,m$ can be absorbed in this error by smoothness of the inflection point and ratios. This proves the Haar bound.

For later use, under this unweighted law a vanishing fraction of the singular values lie in any shrinking neighborhood of the limiting upper edge. Indeed at the limiting critical ratios the trace argument in Section 1 of [spectrum.md](spectrum.md) is unchanged on the decreasing branch $0<x<\rho$. For each fixed $z$ above the limiting squared edge the normalized sum of $\lambda_i/(z-\lambda_i)$ converges in probability to the inverse on this branch, bounded by $\rho$. This uses the auxiliary second moment strictly before the inflection as in separation.md. Taking $z$ sufficiently close to the limiting squared edge shows the vanishing fraction by the positivity of the summands. The edge is positive and below one by the formula for $F'$ and its strictly positive curvature after the inflection.

We now use the Schur argument of Section 3 of spectrum.md and give the modifications for the closing gap. Fix any $\epsilon>0$ and put $t=\sqrt{b_*+\epsilon\eta^2}$. Use its realification, full sphere pilot $u$ of the tilt and independent complex Gaussian columns of $Z$ spanning $W'$, with entry variance $1/m$. Put $B=A-t\mathbf1$ where $A$ is active conjugation, and take $D$ the six real rows on two active and one inactive coordinate supporting the pilot after symmetry. Write
\[
       H_0=-Z_{D^c}^t B_{D^c} Z_{D^c},\qquad
       M=Z_D H_0^{-1} Z_D^t .
\]
Here transposes are in real coordinates. By the unweighted bound and the Gaussian singular value bounds proved there, $H_0$ and $-Z^t B Z$ are positive with smallest eigenvalue at least $c_\epsilon\eta^2$ with high probability. Moreover
\[
                         m^{-2}\operatorname{tr}H_0^{-2}\to0
                                      \quad\text{in probability}.
\]
Indeed only $o_P(m)$ eigenvalues lie in a shrinking neighborhood of zero, by the vanishing fraction just proved and the singular-value bounds for $Z_{D^c}$, using the variational principle under congruence. Their individual inverse squares are $O(\eta^{-4})=O(m)$ on the good event. One can use a neighborhood of width $m^{-1/8}$, bounding the other terms by $m^{1/4}$. Thus $M=c_m\mathbf1+o_P(1)$ for the **random** scalar $c_m=\operatorname{tr}(H_0^{-1})/(2m)$ by the conditional Gaussian quadratic-form variance bound in spectrum.md. The scalar is bounded below by a positive constant on the norm event.

The Schur matrix on $D$ after maximizing over the span of $Z$ is
\[
               T=B_D+B_D(M^{-1}-B_D)^{-1}B_D .
\]
Here $M^{-1}-B_D$ is positive definite on the good event by $H_0-Z_D^t B_D Z_D>0$ and nonsingularity of $M$. This gives $c_m\le(1-t)^{-1}+o_P(1)$. In fact the upper bound has a fixed positive gap with high probability. To see this, use a uniform pilot with the same law of $Z$ in the chosen basis. The whole plane is then Haar, so its form $B$ is negative by the unweighted bound. Let $v$ be the unit direction of the projection of this pilot onto the $+1$ sector within $D$. Its projected length tends to $\sqrt{\alpha/2}$ where $\alpha=2/(3+\rho)$. In the added positive term of the Schur form on this pilot use the lower bound
\[
        \frac{|(v,B_D u)|^2}{(v,(M^{-1}-B_D)v)} ,
\]
by Cauchy–Schwarz. The numerator stays bounded below while the first term of $T$ has norm at most two. Thus $1/c_m-(1-t)$ is bounded below by a positive constant with high probability. This transfers to the tilted construction since the law of $Z$ is unchanged.

Consequently $T$ equals the diagonal operator with entries $(a-t)/(1-c_m(a-t))$ on $a=+1,-1,0$ up to $o_P(1)$, exactly as in spectrum.md. The average with weights $\alpha/2,\alpha/2,1-\alpha$ is at most $o_P(1)$ by the uniform pilot comparison. With the tilted pilot its value on $iu$ is smaller by a positive constant with high probability, since the weights on $+1,-1$ move strictly down and up respectively, and the three entries stay strictly separated. At most one real eigenvalue can exceed $t$ by inertia. This proves (3) for arbitrary $\epsilon$.

## 2. The spin in the projected state

In probability under the tilted plane, $\lambda_1-\lambda_2\ge c\eta^2$ for some $c>0$. On this event each bulk occupation $N_i$, $i\ge2$, has $j$th moment at most $C_j\eta^{-2j}$ for fixed $j\ge1$. To check this, given the sum of the pair numbers in modes 1 and $i$, say $M_0$, the pair count $l$ on $i$ has weights
\[
          c_l c_{M_0-l} z^l,\quad
          c_l=\binom{2l}l/4^l,\quad z=\lambda_i/\lambda_1 .
\]
Write $R_0=(1-z)^{-1}$. For $M_0\le 2R_0$ the bound is immediate. Otherwise the denominator is at least $c\sqrt{R_0/M_0}$ by summing through $\lfloor R_0/2\rfloor$, using $c_l\asymp(l+1)^{-1/2}$ and keeping just $l=0$ for $R_0<2$. For $l\le M_0/2$ the $j$th moment numerator is $O_j(M_0^{-1/2} R_0^{j+1/2})$ by $z^l\le e^{-l/R_0}$. The other half costs at most $M_0^j e^{-M_0/(2R_0)}$ since $\sum c_l c_{M_0-l}=1$. This proves the stated moment bound after doubling the pair number.

Consequently $N_1/(m\eta)\to 2/L$ in conditional moments of every fixed order, in probability over the tilted plane. Indeed (11) of window.md gives the assertion in moments for $N_1+N_2$ by its arbitrary polynomial accuracy and the bound $n=O(m)$. For $N_2$ use the uniform estimate above and $m\eta^3\to\infty$ on the gap event.

Writing $\nu_i=\mathbb E[N_i\mid W_s]$, we also have
\[
                             \sum_{i\ge2}\nu_i^2=o_P(m^2\eta^2).
                                                                  \tag{4}
\]
For any fixed $z$ above the limiting squared edge, and with high tilted probability $\lambda_1<z$, the means $\nu_i$, $i\ge2$, dominate $\lambda_i/(z-\lambda_i)$ up to a uniform error tending to zero. Here is a proof. Given $M_0$ in the two-mode calculation, decrease $z$ there (the pair weight parameter) to $\lambda_i/z$ using monotonicity of the mean under power tilt. This new parameter is bounded away from one by a constant. The conditional means in photon units at this parameter tend uniformly to $\lambda_i/(z-\lambda_i)$ as $M_0\to\infty$, by the binomial series and $c_{M_0-l}/c_{M_0}\to1$ at fixed $l$, with uniformly geometric tails up to a polynomial factor by the same half splitting. Also $M_0\ge N_1/2$ and $N_1$ diverges in conditional probability on typical sequences.

The normalized sum of these comparison means tends under the tilt to the decreasing-branch inverse at $z$, by the capped trace proof of spectrum.md at the critical parameters. Capping between the limiting edge and $z$ does not affect the sum with high probability by (2). As $z$ decreases to the edge that inverse tends to $\rho$. Thus for any $\delta>0$ we can write the $\nu_i$ for $i\ge2$ as a bounded part (bound depending on $\delta$) plus nonnegative remainders of total at most $\delta m$ with high probability, since their sum is at most $n$. Their maximum on the gap event is $O(\eta^{-2})$. Since $\eta\asymp m^{-1/4}$, this proves (4) by letting $\delta$ decrease.

Let $J$ have the two-copy spin law $p_W$ of the projected state. We claim
\[
                        J/(m\eta)\to 2/L                        \tag{5}
\]
in conditional probability on typical planes. In both copies combined, the spin on the top mode is half the total occupation there, because the colors on a single spatial mode are a symmetric power. Its concentration follows by the preceding number bounds on two copies. The squared angular momentum in the rest has expectation
\[
                   \tfrac12\operatorname{Var}(N_1)
                                +\sum_{i\ge2}(\nu_i+\nu_i^2).
\]
Indeed its third component is half the difference of bulk numbers, and its raising operator is $\sum_{i\ge2} a_{i,1}^\dagger a_{i,2}$ in the two colors. Use the product state of the copies, diagonal one-particle matrix and the bosonic commutation rule in the two orders. This expectation is $o_P(m^2\eta^2)$ by (4) and the top moment convergence. The partial spins and total spin have commuting Casimirs, and $J$ differs from the top spin by at most the bulk spin by the angular momentum addition rule. This proves (5).


## 3. Second moment on typical planes

At the finite ratio $d=n/h$ the positive and flat site transforms of [twocopy.md](twocopy.md) in the clicked dimension have the same optimized quadratic coefficient $d(d+1)/4$ per site. The quartic coefficient for positive occupations exceeds the flat one by $d^2/16$. Here are details to verify this algebra. Use $u=\cosh(z/2)$ and put
\[
 H_F(t,u)=(1-2tu+t^2)^{-1},\qquad
 H_M(t,u)=H_F(t,u)-2/(1-tu)+1 .
\]
For $G=\log H$ the quartic coefficient of the optimized transform $G(t,u)-2d\log t$ is
\[
       \frac{G_u}{384}+
          \frac{G_{uu}-(\partial_{\log t}G_u)^2/
                                \partial^2_{\log t}G}{128}
\]
at $u=1$ and $t=d/(d+1)$ for flat or $t=(d-1)/d$ for positive. Indeed the derivative in $\log t$ vanishes in the objective, leaving the Schur complement for its optimized second derivative in $u$. Substituting gives respectively
\[
        -\frac{d(d+1)(3d^2+3d+1)}{96},\qquad
        -\frac{d(3d^3+6d^2-2d+1)}{96}.
\]
The Legendre transform has quartic coefficient equal to minus this coefficient divided by $(d(d+1)/2)^4$. Thus by the prefactors in [rates.md](rates.md) and Section 2 of containment.md,
\[
                  \log B_J=\frac{J^4}{h^3 d^2(d+1)^4}+o(1)
                         \qquad (0\le J\le K m^{3/4})             \tag{6}
\]
for each fixed $K$. This uses the local limit for bounded $J/\sqrt h$ and the tilted inversion for larger $J$, with a uniform $O(h(J/h)^6)$ rate remainder.

On typical planes (5)–(6) now give
\[
                         \mathbb E_V L_{\rm in}^2 \to e^{\theta^2}
                          \quad\text{in tilted probability}.     \tag{7}
\]
Indeed choose a sufficiently large fixed $K$ so the range above $K m^{3/4}$ contributes $o_P(1)$ by (15)–(16) and the high-tail identity in Section 3 of window.md. Inside the range $B_J$ is uniformly bounded and its limiting log at $J/(m\eta)=2/L$ equals $\theta^2$ by substitution of $d\to\rho/p$. This proves (7). We do not assert convergence of the untruncated second moment after averaging over the tilted planes.

## 4. The Gaussian shift in the fourth moment

Under the uniform orientation, $y$ is uniform on the complex sphere, so $X\Rightarrow N(0,1)$ in all moments. Indeed for independent unit exponentials $E_i$, $h\sum |y_i|^4$ has the law of the empirical mean of $E_i^2$ divided by the square of that of $E_i$. Expanding to first order gives the centered summands $-(E_i^2-4E_i+2)/2$ of variance one in $X$. The error in each fixed moment tends to zero by the centered sum bounds of order $O(h^{-1/2})$ in every fixed $L^k$ for the empirical means, with the event of a denominator below $1/4$ exponentially small by Chernoff and the original statistic polynomially bounded. Also
\[
                \Pr(X>u)\le C\exp(-c u^2)\quad (u\ge0)
\]
uniformly. For $0<u\le\sqrt h$ take a small absolute multiple of $u/\sqrt h$ as the allowance above one for the empirical mean of the $E_i$. Use Chernoff on this mean and a negative tilt on the empirical mean of $E_i^2$ as in (1) of orientation.md. Larger $u$ are impossible.

For the **true** orientation, condition on the input plane and use the one-direction mixture at top occupation $l$ in Section 5 of spectrum.md. We show convergence of the moments of $X$ to those of $N(\theta,1)$ in probability over the tilted plane. It is important here to control fluctuations of the empirical average, in addition to the fixed-site moments. We give a polynomial interpolation argument to do so.

First use the coherent replacement with a deterministic unit $u$ whose scaled coordinates $Z_i=\sqrt h\,u_i$ are bounded by a fixed constant. Given $l$, the direction up to phase has the representation
\[
            y=\sqrt T\,u+\sqrt{1-T}\,\xi,\qquad
            T\sim{\rm Beta}(l+1,n-l+h-1),\qquad
            \xi\ \text{uniform on }u^\perp .
\]
For $l/(m\eta)\to 2/L$ we have, in all fixed $L^k$,
\[
            \sqrt h\,T^2\longrightarrow
                    b_0=\sqrt p\,\left(\frac{2d_0}{L(\rho+p)}\right)^2
\]
by beta moments. Write $P_j=h^{-1}\sum_i |Z_i|^{2j}$, in particular $P_1=1$. Expanding the empirical fourth moment gives
\[
                X=X(\xi)+\frac{\sqrt h\,T^2}{2}(2-P_2)+o_{L^k}(1),
                                                               \tag{8}
\]
where $X(\xi)$ uses the same formula as $X(y)$ and has the same standard normal limit in moments as in the uniform case.

Here is a direct justification. Generate $\xi$ by projecting independent standard complex normals $G_i$ off $u$, then normalizing. Before normalization the coordinate corrections are $-Z_i\langle u,G\rangle/\sqrt h$. Their effect on the empirical fourth moment is $O(1/h)$ in fixed $L^k$: the linear term uses the empirical average of centered independent variables $|G_i|^2\bar G_i Z_i$ of order $O(h^{-1/2})$ in every such norm, times a factor of order $h^{-1/2}$. Higher terms cost $O(1/h)$ by the bounded $Z_i$ and Gaussian moments. The change in the empirical second moment is $-|\langle u,G\rangle|^2/h$. Normalization therefore preserves the fourth-moment comparison to order $O(1/h)$ by the same gamma lower tail argument as above. For any mixed term in the expansion of (8) with at least one $Z$ and one noise factor the empirical mean can be replaced by its independent Gaussian expectation at cost $O(h^{-1/2})$ in fixed $L^k$. This follows by the same projection and normalization, for which the crude bound $O(h^{-1/2})$ suffices here, and the independent centered sum estimate. All these errors have an additional coefficient $O(\sqrt T)$ or smaller in the fourth moment. Only the mixed expectation $4T(1-T)P_1$ survives. Combining with $(1-T)^2 h\sum|\xi_i|^4$ and $T^2P_2$ gives (8).

For a fixed moment order $j$, the coherent average of $X^j$ is a symmetric polynomial of bounded degree in the $|Z_i|^2$ on $P_1=1$. Indeed integrate the noise by the sphere moment formula, using the projection $1-uu^\dagger$ and then the beta moments. Row phase and permutation invariance give the indicated symmetry. It can be expressed in $P_2,\ldots,P_D$ of bounded weighted degree with $D$ independent of $h$ (sums over distinct indices reduce to products of power sums by subtracting identifications). By (8), whenever $l/(m\eta)\to2/L$, these polynomial coefficients converge to the coefficients of the $j$th moment of
\[
                         N\big(b_0(2-P_2)/2,\,1\big).
\]
To see coefficient convergence, choose a finite determining set of limiting moment vectors realized by bounded nonnegative variables of mean one. Such vectors contain an open set in the space of moments $2,\ldots,D$: choose $D+1$ distinct positive support points straddling one and vary strictly positive masses with the first two constraints on total mass and mean. The Vandermonde matrix is invertible. Choose points with invertible evaluation on the finite polynomial space, approximate their masses by integer frequencies over $h$ and rescale to exact mean one. The corresponding bounded coordinates in (8) yield convergence of all evaluations and hence the coefficients. This proof also applies when the polynomial space consists of constants.

For averaging over $l$ we record a uniform bound. The absolute values of these coefficients are at most $C_j(1+(l/(m\eta))^{2j})$. At the same determining points, the expansion proving (8) bounds the $j$th absolute moment by $C_j(1+h^{j/2}\mathbb E T^{2j})$ for all $l$, since mixed empirical errors times $\sqrt h$ have bounded moments even if $T$ is one. Use the beta moments and the uniformly bounded inverse evaluation matrices. This proves the bound. Thus convergence holds also for the average coefficients over the $l$ law on typical tilted planes by the conditional moment convergence in Section 2.

Finally substitute the actual positive-composition operator in place of the coherent one. The moment substitution in Section 2 of orientation.md sends any fixed monomial in the $P_j$ to the product of the limiting moments $j!p^{j-1}$, up to $o(1)$. Indeed equal-label contributions are an $O(1/h)$ fraction with bounded fixed moments. The substitution is exact at finite size with the factorial formulas there, since the bounded-degree symbol determines the measured expectation and $P_1=1$ is respected. Thus $P_2$ is replaced in the limiting polynomial by $2p$. Since $b_0(1-p)=\theta$, this proves the claimed shift.

## 5. Exhaustion and the crossover sampler

For any sequence of planes satisfying (7) and the true moment limits, anti-concentration issues from the unbounded exponential can be avoided by first using bounded continuous test functions. Under the uniform orientation $\exp(\theta X-\theta^2/2)$ has all fixed positive moments bounded by Section 4. Its squared mean in the sense of second moment tends to $e^{\theta^2}$. Its expectation against $L_{\rm in}$ tends to the same constant by the true normal limit and truncation using (7) and the uniform Gaussian upper tail for $X$ under the unweighted orientation. Expanding the squared difference proves convergence in conditional $L^2$. The conditional statements hold in probability by subsequences. The conditional mean absolute error is uniformly bounded by one plus the Haar expectation of the exponential, uniformly bounded even for atypical counts. This proves (1) by averaging. The TV formula follows by splitting the normal integral at $X=\theta/2$.

The conditional relative entropies converge in probability to $\theta^2/2$ by the same conditional convergence, since the bounded conditional second moments on these sequences imply uniform integrability of $L_{\rm in}\log L_{\rm in}$. In (12) of window.md the argument bounds the conditional entropy by a constant on good planes in this regime, up to exceptions of probability $O(m^{-8})+e^{-\Omega(m)}$ by (13) and the high-spin estimate there. The entropy on central counts is always $O(m)$. Applying the count tail bound in that file proves convergence also of their mean.

**Algorithmic consequence.** At this crossover the log number of circuit-independent proposals sufficient for vanishing Haar-mean TV, to leading order, is $C_\rho m\Delta_m^3$. More precisely, for any fixed $\epsilon>0$ a cap and trial bound with log at most $(C_\rho+\epsilon)m\Delta_m^3$ suffice asymptotically, with polynomial work per trial. The same statement holds if $t_m\ll\Delta_m\ll m^{-1/4}$, omitting the exponential correction. The lower bound is (1) of window.md. This result is subexponential in the indicated varying-parameter regimes. It does **not** give the requested polynomial cost for fixed $\beta>1$.

To see sufficiency, propose the usual total and uniform composition, rejecting totals over $m^2$. At the crossover use weight
\[
                         f=T_s\exp(\theta X-\theta^2/2).
\]
This is close to $L_{n,S}$ in reference mean absolute error by (1). Cap it at $M$ with $\log M=(C_\rho+\epsilon/2)m\Delta_m^3+O(1)$, then accept with probability $\min(f,M)/M$. Under the true law $X$ is tight and $\log T_s/(m\Delta_m^3)\to C_\rho$ by (7) of window.md. Thus the mass lost to the cap vanishes by (1), or by bounding the new mean absolute error by the old one plus true mass above the cap. Use $\lceil mM\rceil$ trials and the normalization argument of containment.md, with vanishing timeout and rounding error. Below the crossover use $f=T_s$ and (12) of window.md. Integer dyadic caps can be obtained with a smaller fixed amount of slack in the exponent. It suffices to approximate fixed constants by convergent sequences with the indicated strict slack for the cap.

For precision at crossover, use the correction one when the top squared gap is below $m^{-1}$, with a transition zone up to $2m^{-1}$ where either the correction or one may be used. This changes mean absolute error by $o(1)$ since (2)–(3) give a gap of order at least $m^{-1/2}$ with high tilted probability, and the conditional mean of either multiplier is bounded. Approximate the eigenvalues to absolute error $o(m^{-1})$ and the top eigendirection where needed to inverse-polynomial error small enough for $o(1)$ error in $X$. For example use bisection by inertia for the symmetric real compression squared on complex output coordinates, and a column of its approximate top spectral projection, computed by sufficiently high polynomial powers on the gap event. Equivalently use the Hermitian matrix $D D^\dagger$ of containment.md and its one-dimensional top eigenspace. Testing all coordinate starts ensures one overlap at least $1/\sqrt m$. The inverse-polynomial gap allows polynomial powers and polynomial-bit arithmetic, with normalization or extra guard bits. Take a relative $o(1)$ error for the elementary exponential, whose log is at most polynomial in magnitude. Its mean cost is then $o(1)$ by the same Gaussian tail bound. The determinant and proposal calculations can use the tensor perturbation and rational rounding bounds of containment.md, with enough polynomial bits for the additional multiplier and number of trials since $\log M=O(m)$. These choices give the stated vanishing implementation cost in TV.

