# A finite-size test of the fifth-order signal

**Proved analytically.** We construct an observable with an explicit Gaussian shift on the $m^{-1/5}$ scale. Its exponent above this scale agrees with the fifth-order coefficient of [layers.md](layers.md). The comparison here lets a model keep the entire clicked subspace and its top direction with **arbitrary joint weighting**, and tests whether the rest of the clicked frame is conditionally uniform. The Gaussian test gives a lower bound on information and TV distance. The matching likelihood and TV converse is proved separately in [residual.md](residual.md).

Use the full-mask varying-parameter conventions of [window.md](window.md). Suppose $\Delta_m=\beta_m-1\to0$ with $\Delta_m>0$ and
\[
          \liminf_m m^{1/5}\Delta_m>0,\quad
          a=\frac{2\rho(1+\rho)^2}{(\rho+2)(2\rho+1)},\qquad
          C_5=\frac{2(1+\rho)^2a^6}{\rho^5}.
\]
Use $h$ for the number of clicked sites. Write a Takagi decomposition of the compressed pair matrix as $V\operatorname{diag}(\sqrt{\lambda_i})V^t$, with unit columns $v_i$ and $y=v_1$. Use the following real quadratic statistic on the remaining columns:
\[
 \begin{split}
   b_i&=\frac{\lambda_i}{\lambda_1-\lambda_i}\quad(i\ge2),
       \qquad D_j=\sum_{i\ge2} b_i^j,\qquad d_*=2(h-1),\\
   u_i&=h|y_i|^2 y_i,\qquad u_\perp=(I-yy^\dagger)u,\qquad
      T=\sum_{i\ge2} b_i\,(\operatorname{Re} v_i^\dagger u)^2,\\
   X&=\frac{d_*}{\|u_\perp\|^2\sqrt{2D_2}}\left(
                T-\|u_\perp\|^2\frac{D_1}{d_*}\right).
 \end{split}                                                      \tag{1}
\]
On ties at the top, zero denominators, or $h<3$, take $X=0$ and set a regularity flag to false. There is no dependence on a top sign or a choice of Takagi basis at positive repeated bulk values, since the latter basis changes are real orthogonal. The flag may be further restricted by the spectral tests in Section 2. The statistic does not use the hidden total.

* Under the true experiment, if $m\Delta_m^5\to b\in(0,\infty)$ then
\[
                         X\ \Rightarrow\ N(\sqrt{2 C_5 b},1).
                                                                    \tag{2}
\]
For the experiment that resamples the remaining clicked frame uniformly, keeping all other data including $y$ with their actual joint law, the limit is $N(0,1)$. This gives a lower bound $2\Phi(\sqrt{2 C_5 b}/2)-1$ on limiting TV in the sense of liminf. The conditional information lost by erasing the remaining frame has liminf at least $C_5 b$ nats.
* Under the true experiment, if $m\Delta_m^5\to\infty$, then $X/\sqrt{2C_5 m\Delta_m^5}\to1$ in probability. There is a true high-probability test with false-positive probability at most $\exp(-(C_5-o(1))m\Delta_m^5)$ against any such uniform-completion model, even one with arbitrarily different laws of the plane and top vector. In particular the conditional information lost is at least $(C_5-o(1))m\Delta_m^5$ nats. This statement is for the joint experiment. A circuit-dependent normalization which changes the conditional distribution of the remaining basis is outside the comparison.

The information bounds also hold with the photon total retained. In the comparison without it use the joint law of the physical mask and interferometer, keeping the basis on unclicked rows as well as the clicked subspace and $y$. Under the reference with independent circuit and mask, the conditional law of the rest of the clicked frame is Haar on the complement. Thus the information in this frame is its conditional relative entropy against that law, averaged over retained data.

## 1. Resolvent at a moving edge

Use the notation $r=n/m$, $F,x_*,L,\eta=F''(r)$ of window.md with the actual total and count. On the central windows there $\eta\sim \Delta_m/[\rho(\rho+2)^2]$. Set $b_*=\exp(2F'(x_*))$, and define $z(t)=b_* e^{t\eta^2}$ for fixed $t>0$. In probability for the tilted plane, we have
\[
 \begin{split}
   \log(\lambda_1/b_*)&=(1/L+o_P(1))\eta^2,\quad
                \lambda_2\le b_*+o_P(\eta^2),\\
       m^{-1}D_1&=x_*-\eta/L+o_P(\eta),\qquad
                 D_2=(1+o_P(1))m/(2\eta).
 \end{split}                                                       \tag{3}
\]
The first line is (7)–(11) of window.md and Section 1 of crossover.md. For the second-edge argument there the only scale requirements are $t_m=o(\eta)$ and $\eta^{-4}=O(m)$, both satisfied here. In detail the unweighted bound at any positive multiple of $\eta^2$ above the edge follows from (5) of window.md at $x_*$. In the Schur proof the squared inverse trace divided by $m^2$ vanishes by these requirements and the absence of a limiting atom at the edge. The remaining sign and inertia argument is unchanged.

We supply the moving-edge trace estimates. First take the unweighted $(h-1)$-plane $W'$ coupled to the tilted plane as in (4) of window.md, with squared singular values $\mu_i$. Then
\[
 -\frac1{2m}\sum_i\log(1-\mu_i/z(t))
       =F(x_*)-\frac{x_*}2\log z(t)
                     +\eta^3\frac{t^{3/2}}{3\sqrt L}+o_P(\eta^3).
                                                                    \tag{4}
\]
Here and below formulas at arguments above the edge need only hold with probability tending to one. To prove (4), let $x_t<x_*$ solve $2F'(x_t)=\log z(t)$. Taylor expansion gives $x_t=x_*-\eta\sqrt{t/L}+o(\eta)$, and
\[
               H_t=F(x_t)-\tfrac12 x_t\log z(t)
\]
is the displayed deterministic right side through order $\eta^3$. In the coefficient series of the left side before taking logs, $g_i(W')z(t)^{-i}$ has log at most $m[F(x)-\tfrac12 x\log z(t)]+O(\log m)$ for $x=2i/m\le x_*$ by (5) of window.md. The maximum in this interval is $H_t$.

For a lower bound couple the same $W'$ to $W_j$ at $2j/m=x_t+O(1/m)$. The last line of (5) there with step $\lceil m t_m\rceil$ gives $\log\lambda(W_j)\le\log z(t)+o(\eta^2)$ because $F''$ is of order $\eta$ there. By (4)–(5) there some $i\le j$ satisfies
\[
  \log g_i(W')\ge mF(2j/m)
                     -(j-i)(\log z(t)+o(\eta^2))-O(\log m).
\]
Comparison to the upper bound forces $2i/m=x_t+o(\eta)$, since $F''\le-c_t\eta$ on $(0,2j/m]$ for a constant $c_t>0$ and $\log m/m=o(\eta^3)$. This gives a term of log $m H_t-o(m\eta^3)$.

To bound the infinite tail, let $k$ be the last integer with $2k/m\le x_*$. The gap between $H_t$ and the upper bound in rate units at $k$ is of order $\eta^3$, with $k-i$ of order $m\eta$. Replace $g_l$ by the log-concave upper coefficients of (4) in containment.md, at a multiplicative cost at most $2l+1$ at $i,k$ only. The same log gap holds between the two weighted coefficients. Log-concavity then bounds each subsequent ratio for the weighted upper coefficients by $\exp(-c_t'\eta^2)$. Thus the logarithmic cost of summing the tail is $O(\log m)$, proving (4).

The same expansion holds on replacing the list by $\lambda_i$, $i\ge2$, by interlacing with shift at most two and a total $O(\log(1/\eta))$ change in the sum, by the first line of (3). After subtracting the affine part and dividing by $\eta^3$, the left side is convex in $t$, with nonincreasing second derivative, by the positive log series in $1/z(t)$. Convergence of values to the smooth function in (4) gives convergence of first derivatives by neighboring secants, and then of second derivatives by the same argument on the first derivatives. These squeezes hold in probability by using finitely many fixed arguments at a time. They also hold at random $t\to1/L$ by monotonicity of the derivatives. At $z(t)=\lambda_1$ the first derivative of the rescaled difference is $(x_*-D_1/m)/(2\eta)$ and the second is $\eta(D_1+D_2)/(2m)$. The derivatives of $t^{3/2}/(3\sqrt L)$ at $1/L$ are $1/(2L)$ and $1/4$. This proves (3).

In particular, on typical spectral sequences
\[
    b_{\max}=O(\eta^{-2}),\qquad
    D_j\le b_{\max}^{j-2}D_2\ (j\ge2),\qquad
                   b_{\max}/\sqrt{D_2}=O((m\eta^3)^{-1/2}).      \tag{5}
\]
We may work on these sequences throughout by taking subsequences, since the statistics of the plane under the true experiment have exactly the tilted law.


## 2. Uniform completion

When $y$ and the plane are fixed, the normalized coordinates of $V^\dagger u$ in the complement are a uniform complex unit vector, i.e. uniform on the real sphere of dimension $d_*-1$. In (1) this gives
\[
         X=\frac{\sum_{i\ge2} b_i(G_i^2-1)
                          -(D_1/d_*)(\sum_{j=1}^{d_*}G_j^2-d_*)}
                    {\sqrt{2D_2}\,(d_*^{-1}\sum_{j=1}^{d_*}G_j^2)}
                                                                    \tag{6}
\]
with independent standard real normals and the first sum using the real axes. Since $D_1^2/(d_* D_2)=O(\eta)$ and (5) holds, the limit is standard normal by the weighted independent central limit theorem. For explicit moment justification the centered $k$th cumulant of the numerator normalized by $\sqrt{2D_2}$ is a constant times the sum of the $k$th powers of its normalized weights for $k\ge2$, by the Gaussian square generating function. It tends to zero for $k>2$ by (5), and the variance tends to one. The denominator factor concentrates in every fixed moment, with exponentially small lower tail below $1/2$. The sphere statistic is at most polynomial in the dimension in absolute value, giving convergence in all fixed moments.

For fixed or varying retained data impose the regularity tests (5) with a sufficiently large fixed constant, $h/m\in[p/2,(1+p)/2]$, and $D_1^2/(d_*D_2)\le C\Delta_m$, using $\Delta_m$ in place of $\eta$ throughout these tests. The probability of the restrictions tends to one under the true experiment by (3), (5) and the continuous frame laws. The event used for separation requires them. If $u_m\to\infty$ and $u_m=O(\sqrt{m\Delta_m^5})$, then uniformly on these tests,
\[
               \Pr(X\ge u_m)\le \exp(-(1-o(1))u_m^2/2).           \tag{7}
\]
Indeed the normalized numerator in (6) has centered log generating function at $u_m$ bounded by $(1+o(1))u_m^2/2$ by the log series for the Gaussian square and $u_m b_{\max}/\sqrt{D_2}=O(\Delta_m)$. Restrict the denominator factor to be at least $1-\Delta_m$. The complementary probability is $e^{-\Omega(m\Delta_m^2)}$ by the chi-square Chernoff bound, and Markov for the numerator proves (7).

## 3. The nearly aligned bulk quadratures

In this proof $q$ denotes the small top occupation fraction
\[
                  q=\frac{2m\eta}{L(n+h)}\sim \frac a p\Delta_m .
\]
Use the projected pair state $\tau$ on the $h$-plane at fixed total $n$, in the Takagi basis. Let $\omega$ be a unit vector with its coherent-state sphere law $D_n(h)\langle\omega^n|\tau|\omega^n\rangle$. Put $A=\omega_1$, $t=|A|^2$, and $\varphi=\arg A$ (arbitrary at zero). We prove in all conditional fixed moments on the typical spectral sequences
\[
 \frac{t}{q}\to1,\qquad
 \sum_{i\ge2} b_i(\operatorname{Re}(e^{-i\varphi}\omega_i))^2
                  \ \sim\ \frac{D_2}{n+h},\qquad
      \sum_{i\ge2} b_i^2|\omega_i|^2=O_{L^k}(\eta^{-3}).          \tag{8}
\]
The equivalence in moments means the ratio tends to one in every fixed $L^k$.

For detail, first take independent bulk occupations $N_i$ twice negative-binomial counts with generating function proportional to $(1-(\lambda_i/\lambda_1)z)^{-1/2}$ for $N_i/2$. Their means are $b_i$ and their variances $2b_i(1+b_i)$. The actual bulk law in $\tau$ multiplies this law by $\mathbf1_{\sum N_i\le n}\,c_{(n-\sum N_i)/2}$ and normalizes, by the pair coefficients in crossover.md. The independent sum has mean $D_1=n-(2/L+o(1))m\eta$ by (3) and (8) of window.md. Its fixed relative deviations on scale $m\eta$ have probability at most $2\exp(-c m\eta^3)$. This follows from the centered log generating function bound $C v^2(D_1+D_2)$ for $|v|\le c'\eta^2$, by differentiating twice and using (5). Take a sufficiently small fixed multiple of $\eta^2$ in the required direction. On the resulting typical range the weight is comparable to $(m\eta)^{-1/2}$ by the central binomial bounds. The normalization is of this order as well, so the upper density ratio is bounded there and at most polynomial elsewhere. Thus $N_1=n-\sum_{i\ge2}N_i$ is asymptotic to $2m\eta/L$ in fixed moments in the actual state.

The sphere law can be generated by the Husimi law followed by radial normalization. On ignoring phases, take occupations in $\tau$ and independent unit-rate gammas of shapes $N_i+1$ divided by their sum. This proves $t/q\to1$ in fixed moments and
\[
                         U_b=\sum_{i\ge2} b_i|\omega_i|^2
                            \sim D_2/(n+h)
\]
in the same sense. Here are moment estimates for the latter assertion. Before bulk reweighting the weighted sum of the bulk gammas has mean $D_1+D_2$, variance $O(D_1+D_2+D_3+D_4)=O(m/\eta^5)$ and all fixed $k$th moments bounded by $C_k(D_1+D_2)^k$ by the triangle inequality and factorial moments of the counts. Thus it concentrates relatively in all fixed moments since $m\eta^3\to\infty$. Reweighting preserves this by the typical ratio and the exponentially small tail with higher moments. The total gamma sum in the actual law is gamma of shape $n+h$, and concentrates with exponentially small lower tail. The same estimates without the gammas give $\sum b_i N_i\sim D_2$ in moments. The last bound in (8) follows already from $b_{\max} U_b$.

To see the real-quadrature assertion, the identity in Section 1 of [feedback.md](feedback.md) gives, with $s_i=\sqrt{\lambda_i}$,
\[
  \mathbb E\left[A^2\sum_{i\ge2} b_i\bar\omega_i^{\,2}\right]
       =\frac{\mathbb E[(N_1+1)\sum_{i\ge2,\,s_i>0}
                      b_i(s_1/s_i)N_i]}{(n+h)(n+h+1)} .
\]
This also follows mode by mode by moving two photons in the pair amplitudes. The right side is real and bounded below by $(1-o(1))q D_2/(n+h)$ since $s_1/s_i\ge1$. The left side in absolute value is at most $\mathbb E t U_b\sim qD_2/(n+h)$. The nonnegative difference $t U_b-\operatorname{Re}(A^2\sum b_i\bar\omega_i^{\,2})$ is thus negligible relative to that scale in $L^1$, hence in every fixed moment by the higher moment bounds. Using $t/q\to1$ and $0\le\sum b_i(\operatorname{Im}(e^{-i\varphi}\omega_i))^2\le U_b$ gives (8).


## 4. The shifted statistic under a true mask

To work with polynomial symbols replace only the **outer** $\|u_\perp\|^2$ in (1) by $2$ and call the statistic $\widetilde X$. Let
\[
              k_m=\frac{d_*}{2\sqrt{2D_2}}\,q^3\frac{D_2}{n+h}.
\]
Then $4(1-p)^2 k_m\sim\sqrt{2C_5 m\Delta_m^5}$ by (3), $q\sim a\Delta_m/p$, and $\eta\sim\Delta_m/[\rho(\rho+2)^2]$.

First replace the measurement $M$ on the clicked modes by a coherent power at a fixed unit vector $z$, with $Z_i=\sqrt h\,z_i$ bounded by a fixed constant, and write $P_2=h^{-1}\sum |Z_i|^4$. Conditional on $\omega$ of Section 3, take a uniform unitary $V$ mapping $\omega$ to $z$, as in feedback.md. Then
\[
          y=\bar A z+\sqrt{1-t}\,\xi
\]
where $\xi$ is uniform on $z^\perp$. Given $y$ and $z$, the coordinates of $V^\dagger u$ on the bulk in the input frame have the form
\[
                \kappa\,\omega_{\rm bulk}+\ell\,\zeta,\quad
       \kappa=\frac{z^\dagger u-\bar A y^\dagger u}{1-t},\qquad
       \ell^2=\|u_\perp\|^2-|\kappa|^2(1-t),                       \tag{9}
\]
where $\zeta$ is a uniform unit vector on the complex orthogonal complement of $\omega_{\rm bulk}$ in the bulk and $\ell\ge0$. This is projection on the second fixed direction after $y$. We can ignore $t>1/2$ below with errors vanishing in all fixed moments, since its probability is smaller than every inverse power by the count and gamma tails. For example the count exceeding a fixed multiple of $m$ at the top requires a deviation of the bulk count of order $m$ and is exponentially unlikely by Section 3. All polynomial tests and the normalized statistic on the sphere are bounded by fixed powers of $m$ on the spectral sequences (5).

Projection and normalization of independent circular normals as in Section 4 of crossover.md give, uniformly for $t\le1/2$, in every fixed $L^j$ over $\xi$,
\[
 \begin{split}
     z^\dagger u&=\bar A[2(1-t)+P_2 t]+O_{L^j}(h^{-1/2}),\\
     y^\dagger u&=2+(P_2-2)t^2+O_{L^j}(h^{-1/2}),\\
     \kappa&=\bar A\,t(P_2-2)+O_{L^j}(h^{-1/2}),\\
     \|u_\perp\|^2&\to2,\qquad \ell^2\to2
                     \quad\text{in joint fixed moments}.
 \end{split}                                                       \tag{10}
\]
For the first two identities use the empirical cubic and fourth polynomials and replace $\sqrt h\,\xi_i$ by independent circular normals. Empirical centered errors are $O_{L^j}(h^{-1/2})$ by the repeated-index expansion with bounded deterministic coefficients. Projecting off $z$ and scaling to sphere radius costs the same order by Hölder and concentration of the gamma radius. The last line also uses the sixth empirical moment tending to $6$ as $t\to0$, so $\|u\|^2-|y^\dagger u|^2\to6-4$. The error in $\kappa$ is $o(q^{3/2})$ by $m\eta^3\to\infty$.

In the real coordinates on the bulk let $D$ be diagonal with entries $b_i$ on the real axes and zero on the imaginary axes. Its trace is $D_1$, squared trace norm in the Hilbert–Schmidt sense $D_2$. Apply its real quadratic form to (9).

* The pure fixed-vector term is $(P_2-2)^2 q^3 D_2/(n+h)$ up to $o(q^3 D_2/(n+h))$ in all fixed moments, by (8) and (10). For errors in $\kappa$ use the upper bound $U_b$ on the quadratic form on any phase of $\omega_{\rm bulk}$. The centering associated to this part, $|\kappa|^2(1-t)D_1/d_*$, is of lower order by $D_2/(n+h)\asymp1/\eta$.
* The cross term multiplied by $d_*/(2\sqrt{2D_2})$ tends to zero in all fixed moments. By the real sphere moment formula its $L^j$ norm at fixed previous variables is bounded by
\[
      C_j\sqrt{h/D_2}\,|\kappa|\ell
                         \left(\sum b_i^2|\omega_i|^2\right)^{1/2}.
\]
The norm of this bound is $O(\sqrt\eta)$ by (8), (10) and Hölder.
* For the pure $\zeta$ term use (6) on the real subspace of codimension two, diagonalizing the compression of $D$. Its trace differs by $O(b_{\max})$ and its squared Hilbert–Schmidt norm by $O(b_{\max}^2)$, by interlacing. The normalized change in centering is $O((b_{\max}+D_1/d_*)/\sqrt{D_2})=o(1)$ before the factor $\ell^2$. Thus this centered part, scaled by the same factor as the cross term, converges to $N(0,1)$ in moments by Section 2 and $\ell^2\to2$. All bounds are uniform in the removed direction by (5).

Consequently on any subsequence with $k_m\to k_0<\infty$ the moments of $\widetilde X$ in the coherent calculation approach those of $N((P_2-2)^2 k_0,1)$, in the sense of errors tending to zero at each bounded deterministic array. If $k_m\to\infty$, the moments of $\widetilde X/k_m$ approach those of the constant $(P_2-2)^2$.

To return to the physical measurement, use the polynomial substitution from Section 4 of crossover.md. For clarity, after integrating over $\omega$ and the uniform isometry taking $\omega$ to $z$, each fixed moment of the polynomial statistic is a polynomial of bounded degree in $Z_i,\bar Z_i$ on $\sum|Z_i|^2=h$. This follows by the unitary moment rule with the two complementary projections, or directly by the successive sphere projections in (9). There are no singular denominators depending on $z$ in this representation. Row phases and permutation invariance make it a symmetric polynomial in $|Z_i|^2$, of bounded weighted degree in the normalized power sums $P_j=h^{-1}\sum_i |Z_i|^{2j}$ with $P_1=1$. Its coefficients converge to those of the displayed limiting moment polynomials. Indeed evaluate at a finite determining set of arrays approximating probability laws of bounded nonnegative variables with mean one. Their higher moment vectors through any fixed degree contain an open set by varying positive masses on distinct support points straddling one and using Vandermonde invertibility, exactly as in crossover.md. The evaluation matrices have bounded inverses for large $h$.

The actual linear substitution sends every fixed monomial in $P_j$ to the product of the limits $j!p^{j-1}$. This follows by the positive-composition factorial moments and neglecting repeated sites as in crossover.md. It is exact before taking limits because the balanced fixed-degree polynomial represents the measurement symbol on the sphere and can be homogenized using $\|z\|^2=1$ to the particle number $n$. In particular $P_2$ is replaced by $2p$. The same substitution gives $\|u_\perp\|^2\to2$ in probability under the true measurement, by its first two moments in (10). The moment limits therefore prove (2) and the stated convergence above the window after restoring the outer denominator. The limiting distributions are determinate. Conditional convergence on every typical spectral sequence gives the unconditional conclusions by bounded continuous tests and subsequences.

## 5. Information consequences

In the window use the event $X>\sqrt{2 C_5 b}/2$ for TV, and for relative entropy use the variational bound $\mathbb E_P f-\log\mathbb E_Q e^f$ for bounded continuous tests of $X$. Take $f$ to be $\sqrt{2C_5 b}\,X$ truncated to a symmetric interval, pass to the two normal limits, then remove truncation by Gaussian integrability. The resulting bound is $C_5 b$. Above the window require spectral regularity and $X\ge(1-\epsilon)\sqrt{2C_5 m\Delta_m^5}$ for any fixed $\epsilon>0$. By (7) the false-positive exponent is at least $(1-\epsilon)^2 C_5$ in units of $m\Delta_m^5$. The true probability tends to one. Binary data processing for this test proves the entropy bound by letting $\epsilon\downarrow0$. A sufficiently slow diagonal choice of $\epsilon\to0$ gives the test formulation with $o(1)$ in the exponent. No sign certificate or second-moment exhaustion for the full orientation likelihood was used here.

