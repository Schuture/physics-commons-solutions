# Predicting the next click

**Proved.** This file concerns the original experiment when only a fraction $0<f<1$ of the mask has been revealed. Write $X_i$ for the click bit at a fixed next, unread location and $p=\rho/(1+\rho)$. The order of revelation is fixed independently of $U$. Define the optimal mean square improvement
\[
   A_m(f)=\mathbb E\left(\mathbb E[X_i\mid U,\text{prefix}]-p\right)^2
\]
over the joint experiment. This is the decrease in squared prediction risk relative to the constant $p$. We prove a sharp transition.

1. For $f\beta\le1$, $A_m(f)\to0$. This direction uses the two integer certificates through [fraction.md](fraction.md).
2. For $f\beta>1$, $\liminf A_m(f)>0$. There is a predictor with improvement bounded away from zero using $O(\log m)$ matrix-vector products with $U,U^\dagger$ and polynomial computation. Also the prefix admits the exponential separation and linear mutual information lower bound of [separation.md](separation.md). These directions are analytic.
3. For any $f<1$ and all sufficiently small constants $c>0$, no predictor in $[0,1]$ using at most $c\log m$ such products, even adaptively with exact answers and unrestricted other computation, has a nonvanishing improvement.

Here $\beta=[1+(2-\alpha)\sinh^2 r]/(1+\rho)^2$. In particular positive improvement is attainable for some fixed $f<1$ precisely in the region $\beta>1$ where the full sampler uses a nonlinear field. Producing a forecast with positive advantage is a weaker problem than computing the true conditional probabilities to the accuracy required for TV sampling.

## 1. The two no-advantage statements

Let $D_j$ be the expected relative entropy from $\operatorname{Bernoulli}(p)$ of the conditional law of the $j$th bit given $U$ and the preceding bits. These numbers are nondecreasing by conditional Jensen and permutation symmetry after Haar averaging. In fact one can keep the predicted location fixed and successively reveal more other locations. Their sum up to $\lfloor gm\rfloor$ is
\[
 I(U;\text{prefix of fraction }g)+o(m)
\]
for every fixed $0<g<1$ by the chain rule. The additional term is the divergence of the Haar-average prefix from independent Bernoulli bits. It is $o(m)$ by concentration of its click fraction at $p$ and uniformity given its count. Indeed the entropy conditional on the count $h$ is $\log\binom{\lfloor gm\rfloor}{h}$, giving the same leading term as cross entropy to the product law.

The mutual information is bounded above by the information when additionally keeping the totals in [fraction.md](fraction.md). At fixed totals and mask the posterior relative entropy to Haar is at most $\log\mathbb E_{\rm Haar} L^2$, by Jensen, and the full information is the average of these posterior divergences. On every sequence with the typical ratios, the limiting upper bound for the latter log divided by $m$ is
\[
       \max_{0\le x\le\rho}
       \left(I_1^{\rm flat}(x)-I_\alpha^{\rm flat}(x)/2-I_g(x)\right),
 \tag{1}
\]
by the spin estimates of fraction.md and the largest-term bound. Atypical ratios cost $o(m)$ in information: $L\le D_n(m)\le 2^{m+n}$ and the total has second moment $O(m^2)$, so use Cauchy–Schwarz outside shrinking typical windows. The bound (1) vanishes for $g\beta\le1$. At a critical $f<1$ and $g=f+\eta$ it is $O(\eta^2)$ for small $\eta>0$. In detail, at $f$ the gap in (2) of fraction.md is strictly positive off zero, and the lower bound stays positive away from zero by compactness and lower semicontinuity of the transform in the joint parameters (supremum of continuous functions). Near zero the gap is at least $c x^4-C\eta x^2$ by the positive critical quartic coefficient and smooth even dependence.

Thus $D_{\lfloor fm\rfloor+1}\to0$ for $f\beta<1$ by using $g>f$ with $g\beta<1$. At equality its limsup is $O(\eta)$ for every sufficiently small $\eta>0$ by using the next $\eta m$ terms. The bound of squared difference by half the binary divergence proves statement 1.

For statement 3 apply the transcript result of [adaptive.md](adaptive.md) even giving the *full* mask to the distinguishing test, while the predictor still sees only the prefix. Under independent Haar and mask, the conditional expectation of the next bit given the prefix tends to $p$ in $L^1$, by exchangeability and concentration of the click fraction in the entire unread block. Therefore every bounded predictor has $o(1)$ correlation with $X_i-p$ under independence, hence also under the true law by the transcript bound. Expanding squared loss proves statement 3.

## 2. Unweighted edge for the weighted determinant

Suppose henceforth that $f\beta>1$. Use $B,C,b,h,w,W,g_t(w),G_t(w),F$ from Section 3 of fraction.md. In this file $D_W=W^{1/2}RR^t W^{1/2}$ with $R$ the active columns, and $\lambda_1\ge\lambda_2\ge\cdots$ are its squared singular values. By (5) there, $F''$ vanishes at a unique $x_*\in(0,\rho)$, is negative before and positive after. Define
\[
 \mathfrak b(x)=\exp(2F'(x))=(1+\alpha/x)
                   \left(\frac{x}{(1+x)z(x)}\right)^2,\qquad
 b_*=\mathfrak b(x_*),\qquad b_+=\mathfrak b(\rho),
\]
where $z(x)$ is the minimizing fugacity of (3) there. Then $0<b_*<b_+<1$ since $\mathfrak b$ tends to one at infinity. Write $x_-(z_0)$ for the inverse on the decreasing branch for $z_0>b_*$.

We first prove for **unweighted Haar** at a fixed proposed prefix that whenever $2t/m\to x\in(0,x_*)$,
\[
            m^{-1}\log g_t(w)\to F(x) \tag{2}
\]
with exponentially small probabilities of fixed positive deviations. For the lower bound retain only the split summand nearest the optimum in (3) of fraction.md. Its Haar mean has log $mF(x)+o(m)$ by the optimization there. Its normalized likelihood for Haar $U$ has second moment $\exp(o(m))$, as follows.

At this split the measurement in the spin sum is the product of two flat groups of densities $d_C,d_B$ and limiting size fractions $c=f p,\ e=1-f$. For a flat group at density $d$ the derivative of the optimized log spin transform per site at argument $v>0$ is
\[
                 X(d,v)=\frac{\sqrt{1+4t_0^2 d(1+d)}-1}{2t_0},
                  \qquad t_0=\tanh(v/2).
\]
This is the inverse of the derivative of the flat rate $I_1^{\rm flat}$ taken at density $d$, by (1) of fraction.md and the formula for the derivative in twocopy.md. As a function of $d$, $X/d$ is concave: $X(0,v)=0$ and $X''(d,v)=2t_0(1-t_0^2)/(1+4t_0^2 d(1+d))^{3/2}$ is decreasing, so integrate $X'(td,v)$ over $0\le t\le1$. Weighting by $c d_C/x,e d_B/x$ gives
\[
        c X(d_C,v)+e X(d_B,v)\le X(x\chi,v)/\chi ,
        \qquad \chi=(c d_C^2+e d_B^2)/x^2 .
\]
Integrate from zero. The log transform of the split is thus bounded by that of a single flat group of size fraction $1/\chi$ and total density $x$ in ambient units. Its spin rate lower bound is consequently $I_{1/\chi}^{\rm flat}$ at density $x$. The inequality $F''(x)<0$ in (5) of fraction.md is precisely the hypothesis of the convex chord argument in Section 1 of separation.md with $1/\chi$ in place of its set fraction. We obtain a nonpositive logarithmic rate for every spin summand. This proves the second moment assertion.

Paley–Zygmund now bounds the probability that $g_t(w)\ge \exp(m F(x)-o(m))$ from below by $\exp(-o(m))$. The Lipschitz concentration argument of Section 2 of separation.md applies to $D_W$, since $\|W\|\le1$ and its norm is bounded below with exponentially high probability by the norm on the clicked principal block, of positive limiting fraction. Use at most $m$ eigenvalues in the gradient bound. This gives the lower tail of (2), and the Haar mean gives the upper tail. All arguments persist with the actual block sizes tending to their limits.

As in Section 1 of [spectrum.md](spectrum.md), pairing ordered singular values gives the following consequences of (2):
\[
 \Pr_{\rm Haar}(\lambda_1>b_*+\eta)\le e^{-\Omega_\eta(m)},\qquad
 \frac1m\sum_i\frac{\lambda_i\wedge a}{z_0-(\lambda_i\wedge a)}
                          \to x_-(z_0)
             \quad (b_*<a<z_0). \tag{3}
\]
The first uses two arguments just below $x_*$. The second uses the geometric sum with odd indices at fugacity $1/z_0$, whose log-concave mass concentrates near the maximum of $F(x)-x\log z_0/2$ on the decreasing branch of $\mathfrak b$. The second limit also holds in probability under every weighting with density at most $e^{O(m)}$, since the capped trace has Lipschitz constant $O(1/\sqrt m)$ and deviations of probability $e^{-\Omega(m^2)}$. These are exactly the estimates proved in that section with (2) here as the input.


The curvature argument also gives the exponential distinction for the prefix. At $n=2s$ with $n/m\to\rho$ use (2) and the Markov upper bound at two totals just below $x_*$, then extrapolate by approximate log-concavity as in Section 3 of separation.md. The tangent at $x_*$ lies strictly below $F(\rho)$. Therefore
\[
       \Pr_{\rm Haar}\{g_s(w)/G_s(w)>e^{-c_1m}\}\le e^{-c_2m}
\]
for some positive constants. These constants can be taken uniform on sufficiently small fixed neighborhoods of the typical ratios by preserving the strict gap and $F''(x)<0$ at the two smaller arguments, as in that proof. To pass to the true prefix, condition on the total, split and mask. On statistics invariant under rotations within $C$ the likelihood is $L_0=g^0/G^0$ in fraction.md. When the counts are in sufficiently small fixed neighborhoods,
\[
               L_0\le \frac{G_s(w)}{w^{n_b}G^0}\frac{g_s(w)}{G_s(w)}
                          \le e^{c_1 m/2}\frac{g_s(w)}{G_s(w)} .
\]
This follows by continuity of the split entropy gap in (3) of fraction.md, zero at the typical ratios. Thus the true failure probability is exponentially small, including atypical counts by Section 1 there. Take the union over totals in the neighborhood and require $h/m$ near $fp$. This is the claimed exponential test for each fixed prefix mask, with the same polynomial evaluation and mutual information consequence as in separation.md.

## 3. The tilted spectrum and participation in unread modes

Use the probability weighting $T=g_s(w)/G_s(w)$ of Haar for fixed prefix mask and total $n=2s$. This is an auxiliary tilt, before prescribing the split and imposing positive occupations in $C$. It has density at most exponential by the dimension formula and $\lambda_i\le1$. Under this tilt $\lambda_1\to b_+$ in probability. For completeness, the coefficient bound $g_{s+l}\ge\lambda_1^l g_s/(2l+1)$, with $w$ suppressed, gives the upper bound by Markov applied to $g_{s+l}/g_s$ with expectation $G_{s+l}/G_s$. Take $l/m$ a small fixed positive constant. For $b_*<a<z_0<b_+$, on $\lambda_1\le a$ the odd-index geometric sum at fugacity $1/z_0$ has twice its mean divided by $m$ tending to $x_-(z_0)<\rho$ in the sense of (3). Its variance is $O(m)$ due to the gap $a<z_0$. Log-concavity then gives $g_s/g_{s-l}\le(2s+1)z_0^l$ for small fixed $l/m>0$ except on a set of tilted probability $o(1)$, as in Section 2 of spectrum.md. This contradicts the tilted mean $G_{s-l}/G_s$ of the inverse ratio outside a set of vanishing probability, since $z_0^l G_{s-l}/G_s$ is exponentially small. This proves the limit.

Only a bounded number of singular directions can be separated. More precisely, under $T$,
\[
                  \Pr_T(\lambda_5>b_*+\eta)=o(1),\qquad \eta>0. \tag{4}
\]
To see this, choose a uniform complex unit vector $u$ in the supported output space $C\oplus B$ and consider the joint weighting of $(u,U)$ by
$|u^\dagger D_W\bar u|^{2s}$ up to normalization. The marginal on $U$ is $T$ by the sphere resolution of identity in the $n$-particle symmetric power. Given $u$, the weight depends only on the inverse image under $U$ of the single unit direction $y=W^{1/2}u/\|W^{1/2}u\|$. Given that inverse image $v$ as well, the remaining isometry is Haar. Thus, after sampling $(u,v)$ from their joint marginal, take an independent Haar matrix $U_0$ and left multiply by a unitary mapping $U_0v$ to $y$ and equal to identity off their span. The resulting $U$ has the required law: the multiplier depends only on the initial image, so the complement remains Haar. Its difference from $U_0$ has rank at most two and the pair matrices differ by rank at most four, also after weighting. Singular-value interlacing by the variational principle and (3) prove (4).

Fix constants
\[
              b_*<a_0<a_1<a_2<b_+<a_3<1 .
\]
With tilted probability tending to one, every unit Takagi vector $v$ of $D_W$ with $\lambda\in[a_2,a_3]$ has $\|P_B v\|\ge\delta_0$ for some fixed $\delta_0>0$. We give details as this conclusion need not follow just from a separation in eigenvalue. Write $G=RR^t$. The real self-adjoint map $v\mapsto G\bar v$ has eigenvalues among $0,1,-1$ by unitarity. For $\sigma=\sqrt\lambda$ in the specified compact interval and $u=P_C v$,
\[
       \|G\bar u-\sigma u\|\ge c_0\|u\|.
\]
If $\|P_B v\|<\delta$, the equation $D_W\bar v=\sigma v$ implies
\[
 \|G_{CC}\bar u-\sigma u\|\le\delta,\qquad
                     \|P_B G\bar u\|\le C_0\delta
\]
since $w>0$ is fixed. Here $u$ is identified with its extension by zero. Project $u$ onto the left singular subspace of $G_{CC}$ above $\sqrt{a_0}$. Its discarded norm is at most $\delta/(\sqrt{a_2}-\sqrt{a_0})$ by realifying the Takagi equation, including both signs of each singular value. This subspace has complex dimension at most four with high tilted probability by (4) and compression. Thus the proposed small projection on $B$ implies that the columns of this subspace contain a unit combination $u'$ with
\[
       \|P_{C^c}G\bar u'\|\ge c_0/2,\qquad
                        \|P_B G\bar u'\|\le C_1\delta
\]
for sufficiently small $\delta$, by normalization and the preceding inequalities.

Under **unweighted** Haar, an independent left rotation on $C^c$ preserves $G_{CC}$ and rotates every leaked vector $P_{C^c}G\bar u'$ uniformly. Take a $\delta$-net of the possible unit combinations in the subspace when its dimension is at most four, of size at most $(1+2/\delta)^8$. At one net point with leakage at least $c_0/3$, the chance of projected norm at most $(C_1+1)\delta$ is at most $2^m(C_2\delta)^{2b}$. This follows by integrating the beta density for a uniform complex sphere direction in $m-h$ dimensions projected to $b$ dimensions, or by the binomial formula for its cdf. The union bound therefore decays at an arbitrarily large exponential rate by choosing $\delta$ a sufficiently small constant since $b/m\to1-f>0$. It survives the at-most-exponential tilt. This proves the claimed lower bound.

In the normalized projected pair state $\tau$ with matrix $D_W$ at total $n$, the mean number of particles in directions with $\lambda_i\ge a_2$ is at least $c_3 m$ with tilted probability tending to one. To prove this, given the spectrum take the independent bulk pair counts on $\lambda_i<a_2$ with generating factors
\[
           \left(\frac{1-\lambda_i/\lambda_1}{1-t\lambda_i/\lambda_1}\right)^{1/2}.
\]
By (3), (4) and $\lambda_1\to b_+$ their total $N$ has $2\mathbb E[N\mid U]/m\to x_-(b_+)<\rho$ in tilted probability, using a cap at $a_2$ and accounting for at most four excluded indices. Conditional deviations of order $m$ have exponentially small probabilities uniformly when the top eigenvalue is in a sufficiently small fixed neighborhood of $b_+$. To obtain the distribution of $N$ in $\tau$, reweight by the coefficient at $s-N$ of the corresponding generating product on $\lambda_i\ge a_2$, omitting the normalizing numerators and using zero for negative indices. The weight is at most polynomial since there are at most four factors with parameters at most one. It is at least $1/(2s+1)$ for $N\le s$ by the term using only the top. Thus concentration survives, proving the assertion. In the Takagi basis the one-particle matrix is diagonal since only even occupations occur.


## 4. An efficient score and its correlation

The following random positive operator $Q$ on the unread block uses only the prefix, the supplied network and private randomness. With $Z$ an $m$-by-4 matrix of independent standard circular Gaussian entries, let
\[
    j=\lceil C_4\log m\rceil,\qquad
    X=P_B (D_W D_W^\dagger)^j Z,\qquad
    Q=X(X^\dagger X+m^{-C_5}\mathbf1)^{-1}X^\dagger .
\]
Use large enough fixed $C_4$, then $C_5$. Thus $0\le Q\le1$ and $\operatorname{tr}Q\le4$. In the tilted law with probability tending to one, for every Takagi basis vector $v_i$ with $\lambda_i\ge a_2$,
\[
            \langle P_Bv_i,Q P_Bv_i\rangle\ge\delta_0^2/2 . \tag{5}
\]
Indeed at most four eigenvalues exceed $a_1$ by (4). The Gaussian coordinates of $Z$ in those directions have a right inverse of norm at most $m$ with probability tending to one, since in each possible fixed dimension they have full row rank almost surely. Also $\|Z\|\le m$ with high probability. Choose a four-vector $q$ of norm at most $m a_2^{-j}$ giving exactly the required coordinates of $v_i$ there after powering. The other coordinates have norm bounded by $m^2(a_1/a_2)^j=o(1)$. Therefore $\|P_Bv_i-Xq\|^2+m^{-C_5}\|q\|^2=o(1)$. The minimum of this expression is $\langle P_Bv_i,(1-Q)P_Bv_i\rangle$ by completing the square. Apply Section 3 including the upper bound $\lambda_1<a_3$ with high probability. In particular the mean occupation of $Q$ in $\tau$, denoted by $N_Q(\tau)=\operatorname{tr}(\tau\sum_{uv}Q_{uv}a_u^\dagger a_v)$ with indices in $B$, satisfies
\[
                         \mathbb E_{T,Z} N_Q(\tau)\ge c_6m . \tag{6}
\]
The bound is uniform in central windows for $n,h$ of any fixed multiple of $\sqrt m$.

To interpret (6) in the true experiment, rotate jointly within $C$ and within $B$, transforming also the Gaussian starts. The score operator is equivariant under these changes of frame. In particular it is unaffected by the rotation inside $C$ when the starts rotate too. The prefix measurement can therefore be twirled over the frame inside $C$ when computing this averaged number or other unread observables transformed in this way. At a given split and fixed mask, the joint law for that calculation uses density $L_0=g^0/G^0$ on $U$, then the state $\tau$ projected to the split and normalized, traced over $C$. Indeed the rotation replaces the positive projector by a constant multiple of the flat projector on $C$ at total $n_c$. Projection onto the split removes the weight $w^{n_b}$ on normalization. This averaging also applies to a product of the score with a next-click outcome.

There are two different mixtures over the split. Under $T$ the average in (6) uses weights proportional to
\[
             D_{n_c}(h)D_{n_b}(b) w^{n_b};
\]
under the true law given $n,h,C$ they are proportional to
\[
             \binom{n_c-1}{h-1}D_{n_b}(b).
\]
The first identity follows by decomposing $\tau$ into splits since $N_Q$ preserves the split, multiplying by $T$ and integrating. In both cases the conditional experiment per split is exactly the preceding one. On central $n,h$ windows, both split distributions are tight within $O(\sqrt m)$ of $(1-f)\rho m$ in $n_b$, and on any such fixed central window the probabilities are between positive constant multiples of $m^{-1/2}$. For the first, use the stationary independent geometrics of Section 3 of fraction.md conditioned on their total $n$. For the second subtract one photon from each of $h$ clicked modes and use independent geometrics of mean $(n-h)/(b+h)$ conditioned on total $n-h$. In both constructions the two group means are within $O(\sqrt m)$ of the desired centers. Stirling gives the two-sided estimates at each central point and the order $m^{-1/2}$ for the total probability at its mean (for the unequal means use convolution, summing on a central window for the lower bound). Tightness follows by Chebyshev on one block times the maximal point bound $O(m^{-1/2})$ on the other, divided by that total probability.

Since $0\le N_Q\le n$ in expectation here, keep a sufficiently wide split window retaining at least half the lower bound in (6). On that window transfer by the bounded ratio of the two mixture weights. This proves a lower bound of order $m$ on the true averaged unread occupation of $Q$ for central $n,h$, after the rotation inside $C$.

Finally estimate the bit $X_i$ using the score
\[
                      Y=b Q_{ii}-\operatorname{tr} Q .
\]
We calculate its correlation by the remaining Haar rotation in $B$. For a fixed state $\sigma$ on $N=n_b$ particles there and a fixed $Q$, rotate both jointly by a Haar unitary. Then $\mathbb E Y=0$ and
\[
             \mathbb E [Y\,\mathbf1_{\{X_i=0\}}]
               =\frac{N\operatorname{tr}Q-b N_Q(\sigma)}
                       {(b+N)(b+N-1)}. \tag{7}
\]
Indeed first take $\sigma$ a pure power of the unit vector $v$. In the original frame the tested direction $z$ is uniform, and the vacuum probability is $(1-|\langle z,v\rangle|^2)^N$. Its average is $(b-1)/(b+N-1)$. Under this weighting the squared overlap has mean $1/(b+N)$ by the beta integral. Average $\langle z,Q z\rangle$ by keeping the component on $v$ and spreading the rest uniformly over $v^\perp$, obtaining (7). The formula for every $\sigma$ follows by linearity and uniqueness of the symmetric tensor symbol. The equivariance above permits exactly this additional independent rotation in the true calculation. Also $\mathbb E Y^2\le16$ by the second moment of a uniform sphere direction and $\operatorname{tr}Q\le4$.

Equation (7) gives $\liminf\mathbb E[Y(X_i-p)]>0$. Indeed central windows for $n,h$ of some fixed widths have probability bounded below, $b$ is linear, and there the term from $N_Q$ has a positive lower bound on average after division. At every split, even outside those windows, the negative contribution to the click correlation is at worst $O(1/b)$ since $\operatorname{tr}Q\le4$. Clip $Y$ to $[-K,K]$ with a sufficiently large fixed $K$, changing the correlation by at most $16/K$. Add a sufficiently small positive constant times the clipped score to $p$, keeping the result in $[0,1]$. Expansion of squared loss gives a fixed positive improvement, proving statement 2.

The powers require $O(\log m)$ forward or adjoint products since transposition uses conjugation and an adjoint. The positive regularizer makes the whole score stable to inverse-polynomial input error. More explicitly, on $\|Z\|\le m$ all power products have norm at most $m$ before perturbation, and a perturbation of operator norm $\xi$ in the multiplied matrix changes the power by at most $j\xi(1+\xi)^{j-1}$. Both $4$-by-$4$ inverses have norm at most $m^{C_5}$, so use the resolvent identity and polynomially many guard bits. Gaussian starts can be rounded on a polynomially fine mesh after a tail cutoff with vanishing error in the bounded score. For example truncate the real coordinates at magnitude $m$, integrate their elementary densities on an inverse-polynomial grid to inverse-polynomial total TV accuracy and couple to the corresponding rounded coordinates. The constants can all be fixed with strict slack. This is a polynomial-time predictor with vanishing implementation error, with no claim of being the optimal conditional mean.

