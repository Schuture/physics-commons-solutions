# What a typical set of clicked rows reveals

**Proved analytically.** Here is a spectral form of the signal below the sampling boundary. It identifies one direction that a circuit-dependent proposal would need to reproduce. The comparison is between a uniform set and the observed set of the same size. All limits in this file are for the joint experiment, including the Haar draw.

Use fixed $n=2s$ and $h$ with $n/m\to\rho>0,\ h/m\to p=\rho/(1+\rho),\ k/m\to\alpha>0$ and $\alpha(3+\rho)<2$. Write $S$ for the observed set and let $\lambda_1\ge\lambda_2\ge\cdots$ be the squared singular values of $(RR^t)_{S,S}$, $R$ the active columns of $U$. With $F$ and its unique positive inflection point $x_*$ as in [separation.md](separation.md), set
\[
 b(x)=e^{2F'(x)}=(1+\alpha/x)\left(\frac{p+x}{1+x}\right)^2,\qquad b_*=b(x_*),\qquad b_+=b(\rho).
\]
Then $0<b_*<b_+<1$, since $b$ decreases to its minimum then increases to one. Write $x_-(b)$ for the solution on the decreasing branch for $b>b_*$. The following limits are in probability unless a distribution is specified.

1. With fixed $S$ and unweighted Haar $U$, $\lambda_1\to b_*$.
2. Conditional on the true $n,h$ (and even on a particular exact $S$ of that size), $\lambda_1\to b_+$ and $\lambda_2\to b_*$. In fact, let $b_m$ be the same function using $p_m=h/m,\ \alpha_m=k/m$. Then
\[
 \sqrt m\,[\log\lambda_1-\log b_m(n/m)]
                 \ \Rightarrow\ N(0,4F''(\rho)). \tag{1}
\]
3. The top Takagi direction has a macroscopic occupation in the state projected onto the proposed subspace before the test of full support. Its occupation divided by $m$ converges to $\rho-x_-(b_+)>0$ in the corresponding number measurement.

The projection is a mathematical conditioning step. The actual click measurement does not measure the occupation in that direction. The spectral limits use only the subspace, so conditioning on the exact mask tilts the original Haar measure by $g_s/G_s$ for their purposes. This is the conditional-rotation identity in [containment.md](containment.md). We call this the tilted law. Given its subspace, the further rotation in the proposal need not be Haar under the true experiment.

## 1. The edge and the trace below the edge of convergence

Continue to use the coefficients $g_t,G_t,H_t$ of containment.md. For every fixed $0<x<x_*$ and $2t/m\to x$,
\[
 m^{-1}\log H_t\to F(x)
\]
under Haar, with exponentially small probability of fixed positive deviations. This follows from the second moment and concentration proof in Sections 1–2 of separation.md, which applies to any such $x$, the upper Markov bound, and $g_t\le H_t\le(2t+1)g_t$. In this section the same argument works if $h,m,k$ change by bounded integers. It uses only the limiting fractions, and does not require a relationship of the set size to the auxiliary index $t$.

Since $H_{t+l}\ge\lambda_1^l H_t$, two nearby arguments $x<x'<x_*$ give $\log\lambda_1\le 2(F(x')-F(x))/(x'-x)+o_P(1)$. Taking both close enough to $x_*$ gives $\lambda_1\le b_*+\eta$ except with exponentially small probability for any fixed $\eta>0$.

For fixed $z>b_*$, the following trace converges under Haar:
\[
 \frac1m\sum_i\frac{\lambda_i}{z-\lambda_i}\ \to\ x_-(z) . \tag{2}
\]
One can cap $\lambda_i$ at any fixed $a\in(b_*,z)$ here, without changing the limit. To see this, use the weights proportional to $H_t z^{-t}$ for all integers $t\ge0$ on the event $\lambda_1\le a$. They are the probabilities of a sum of independent geometrics, with mean $\sum_{i\ {\rm odd}}\lambda_i/(z-\lambda_i)$. At fixed arguments $x=2t/m<x_*$ their unnormalized log weights divided by $m$ converge to $F(x)-(x/2)\log z$. This function has a strict maximum on that interval at $x_-(z)$. Compare one point at this maximum to two points a small fixed distance either side within the interval. With probability tending to one the two outer weights are exponentially smaller, and beyond each the successive ratios outwards are bounded away from one by log-concavity and the slope of the chord. Hence twice the mean divided by $m$ tends to $x_-(z)$, including the tail by the geometric bound. Twice the odd sum differs from the full sum by $O(1)$ by monotonicity and boundedness of the summands.

For the capped sum the same convergence holds under the tilted law, or any tilt with density bounded by $\exp(O(m))$. Indeed the normalized trace has Lipschitz constant $O(m^{-1/2})$ by the singular-value Hoffman–Wielandt inequality, the Frobenius Lipschitz bound on the compression and Cauchy–Schwarz over $h$ terms. Equivalently apply the Hermitian eigenvalue inequality to the off-diagonal Hermitian dilation of the compressed matrix. The function of each singular value after capping has bounded slope. Thus Haar concentration as in separation.md gives $\exp(-\Omega(m^2))$ probability for any fixed positive deviation from the mean, and that mean converges by boundedness. The tilts $g_s/G_s$ in question are at most exponential by $\lambda_i\le1$ and the factorial formula for $G_s$.

This also proves the required edge lower bounds. The derivative of $x_-(z)$ is unbounded as $z\downarrow b_*$ since $b'(x_*)=0$. If all but at most one eigenvalue were $\le b_*-\eta$, the difference quotient of (2) between any two fixed $z$ values just above $b_*$ would be bounded by $1/\eta^2+o(1)$ in absolute value after capping at a common point between $b_*$ and the smaller $z$. Choose the two values to violate that bound for their limiting traces. Thus with probability tending to one at least two eigenvalues exceed $b_*-\eta$, under either law.

## 2. Top eigenvalue under the tilt

For $l\ge1$, $g_{s+l}\ge c_l\lambda_1^l g_s$ with $c_l=\binom{2l}l/4^l\ge1/(2l+1)$. Increment the exponent of the largest eigenvalue by $l$ and use $c_{i+l}/c_i\ge c_l$. Since the tilted expectation of $g_{s+l}/g_s$ is $G_{s+l}/G_s$, Markov and a sufficiently small fixed positive $2l/m$ yield $\lambda_1\le b_++\eta$ with probability tending to one for any $\eta>0$.

For the converse take $b_*<a<z<b_+$. If $\lambda_1\le a$, then (2) with cap $a$ gives, except on a set of tilted probability $o(1)$, a mean of the geometric sum with weights $H_t z^{-t}$ less than $mx_*/2$. Indeed $x_-(z)<x_*$. Its variance is $O(m)$ because all geometric parameters are at most $a/z<1$. Take $l$ a small fixed fraction of $m$ so that $s-l>mx_*/2+\Omega(m)$. The weights are decreasing beyond $s-l$: for example the geometric sum has an exponentially small upper tail at $s-l$ by Chernoff (uniform exponential moments near zero), and some earlier point has at least inverse polynomial mass, so use log-concavity. Therefore $g_s/g_{s-l}\le(2s+1)z^l$. Yet under the tilt
\[
 \mathbb E_{\rm tilt}[g_{s-l}/g_s]=G_{s-l}/G_s.
\]
For a sufficiently small positive fraction $l/m$, $z^l G_{s-l}/G_s$ is exponentially small because $\log z<2F'(\rho)$. This proves $\lambda_1\to b_+$.

## 3. Why there is only one separated singular value

We give details because the compression is symmetric and involves the **same** unitary on the two sides.

Represent the row subspace, conjugating rows as needed, as a complex $h$-plane $W\subset\mathbb C^m$. If $w$ is a unit vector uniform in it, the conditional average of $|\sum_{i\le k} w_i^2|^{2s}$ is proportional to $g_s(W)$ by the resolution of identity on $\operatorname{Sym}^{2s}W$. Thus one generates the tilted plane by first choosing $w$ on the whole sphere with this density up to normalization, then choosing a uniform plane containing $w$. Equivalently take $W=\operatorname{span}_{\mathbb C}(W',w)$ with an independent Haar $(h-1)$-plane $W'$, by invariance under the stabilizer of $w$.

Write $\tau=\sum_{i\le k}|w_i|^2,\ \kappa=|\sum_{i\le k}w_i^2|$. Under the tilt,
\[
 \tau\ \to\ \frac{\alpha+\rho}{1+\rho},
 \qquad \kappa/\tau\ \to\ \sqrt{\frac{\rho}{\alpha+\rho}} .
\]
Indeed before tilting $\tau,\kappa^2/\tau^2$ are independent beta variables of parameters $(k,m-k)$ and $(1,(k-1)/2)$. The first follows by complex Gaussian normalization, and for the second the $l$th moment is $4^l l!(k/2)_l/(k)_{2l}$ by expanding the even Gaussian moments, as in [#10746](https://github.com/OpenRSI-Foundation/physics-commons/issues/10746). The tilt increases the first beta parameters by $2s$ and $s$ respectively. In particular $\tau-\kappa<\alpha$ and $\tau+\kappa>\alpha$ with probability tending to one, since $\sqrt{\rho(\alpha+\rho)}>(1-\alpha)\rho$.

Realify $\mathbb C^m$ with the Euclidean metric. The symmetric real operator $A$ sending a vector to its complex conjugate on the active modes and zero on the others has diagonal values $+1,-1$ on the two real quadratures of an active mode, zero on inactive modes. Its compression to the realification of $W$ has positive eigenvalues equal to the nonzero singular values in question, and their negatives as well, by Takagi factorization. Fix $\sqrt{b_*}<t<1$ and set $B=A-t\mathbf1$. Represent $W'$ by the columns of a realification $Z$ of an $m\times(h-1)$ complex Gaussian matrix of independent circular entries of variance $1/m$. By phase choice and the $O(k)\times U(m-k)$ symmetry, we can take $w$ supported on two active and one inactive coordinates. Its active real and imaginary parts have disjoint supports and squared norms $(\tau+\kappa)/2,(\tau-\kappa)/2$, and the inactive part is real. This leaves $Z$ independent. Use these three coordinates as a block $D$ of six real rows.

With probability tending to one, $-Z^t BZ$ and $-Z_{D^c}^t B_{D^c} Z_{D^c}$ are positive definite with inverses bounded in operator norm. In fact their column spaces have the unweighted edge upper bound of Section 1 with a fixed gap below $t$, and both rectangular Gaussian matrices have smallest singular value bounded away from zero. For the latter elementary fact, the operator norm is bounded with high probability by a fixed net of unit input vectors and the Gaussian upper tail. Given that bound $K$, a net of mesh $\epsilon/K$ has at most $(1+2K/\epsilon)^{2(h-1)}$ elements. At each element the probability of image norm $\le 2\epsilon$ is at most $(C\epsilon)^{2(m-3)}$ for small $\epsilon$, by the Gaussian density and ball volume, using at least $m-3$ complex rows. Since $h/m\to p<1$, a sufficiently small constant $\epsilon$ suffices.

Eliminate the negative definite block on $Z$ by a Schur complement. For any added vector supported on $D$ the effective quadratic form on that block is the matrix
\[
 T=B_D+B_D Z_D(-Z^t B Z)^{-1}Z_D^t B_D
   =B_D(\mathbf1-M B_D)^{-1},\quad
 M=Z_D(-Z_{D^c}^t B_{D^c} Z_{D^c})^{-1} Z_D^t .
\]
Conditional on $Z_{D^c}$, $M=c\mathbf1+o_P(1)$ in the six-dimensional space where $c$ is the trace of the middle inverse divided by $2m$, nonnegative and bounded with high probability. Each of the three complex Gaussian rows gives a real Gaussian row and its fixed orthogonal complex-structure rotation. Their cross expectation through any symmetric matrix is zero since the rotation is skew symmetric. All quadratic and bilinear fluctuations have variance $O(1/m)$ by Gaussian pairing. Also $1-c(1-t)$ is bounded away from zero with high probability. To see this, write $K_0=-Z_{D^c}^t B_{D^c} Z_{D^c}$. The matrix $\mathbf1-K_0^{-1/2}Z_D^t B_D Z_D K_0^{-1/2}$ is uniformly positive since $-Z^t B Z$ is and $\|K_0\|$ is bounded. The subtracted matrix has the same nonzero spectrum as $M^{1/2} B_D M^{1/2}$, whose largest eigenvalue is $c(1-t)+o_P(1)$. This proves the gap. Consequently $T$ is within $o_P(1)$ of the diagonal matrix with entries
\[
              f_c(a)=\frac{a-t}{1-c(a-t)},\qquad a=1,-1,0.
\]
These entries are increasing in $a$.

The quantity $T_{\rm flat}=\frac\alpha2[f_c(1)+f_c(-1)]+(1-\alpha) f_c(0)$ is negative by a fixed margin with probability tending to one. Indeed repeat the same construction with $w$ uniform instead of tilted, so $\tau\to\alpha,\kappa\to0$, and $W$ is itself Haar. Then the Schur complement on $w$ equals $T_{\rm flat}+o_P(1)$ and is at most minus a constant times $\operatorname{dist}(w,W')^2$ by the edge upper bound on $W$ (maximize the negative quadratic form over additions from $W'$). This squared distance converges to $1-p$ by sphere concentration. The random $c$ has the same law in both constructions. For tilted $w$, the form on the direction $iw$ has less weight on $+1$ and more on $-1$ than in $T_{\rm flat}$, by the two inequalities for $\tau\pm\kappa$, with the remaining weight on zero. It is therefore negative with high probability. Of the two real directions added to $Z$, at most one can give a positive eigenvalue of the Schur complement. By inertia there is at most one singular value greater than $t$, proving $\lambda_2\to b_*$ with Section 1.

## 4. Condensate and top fluctuations

On an event of tilted probability tending to one, $\lambda_1$ lies in a fixed compact interval about $b_+$ with its lower endpoint strictly above $\lambda_2$, separated by a constant. On this event form an independent sum $N$ over $i\ge2$ of pair counts with probability generating factors
\[
 \left(\frac{1-\lambda_i/\lambda_1}{1-t\lambda_i/\lambda_1}\right)^{1/2}.
\]
Its conditional mean is $\frac12\sum_{i\ge2}\lambda_i/(\lambda_1-\lambda_i)$, so twice this mean divided by $m$ tends to $x_-(b_+)$ by (2) with a cap between $b_*$ and $b_+$, using also $\lambda_1\to b_+$. Its variance is $O(m)$, and deviations by any fixed multiple of $m$ have exponentially small probability uniformly by the fixed gap. For any $j\ge0$ we have
\[
 g_j=\lambda_1^j\prod_{i\ge2}(1-\lambda_i/\lambda_1)^{-1/2}
 \mathbb E\,[c_{j-N}\mathbf1_{\{N\le j\}}\mid W],
 \quad c_t=\binom{2t}t/4^t .
\]
This follows by multiplying the series. In the normalized projected state at $j=s$ the bulk pair count has exactly this $N$ law reweighted by $c_{s-N}\mathbf1_{\{N\le s\}}$, by the Takagi-basis expansion. Since $2s/m\to\rho>x_-(b_+)$ the normalizer is at least of order $m^{-1/2}$ and the concentration survives. This proves the asserted macroscopic occupation.

In particular choose a common event $G$ requiring a fixed top gap, top eigenvalue bounded below, and $s-\mathbb E[N\mid W]\ge\eta m$ for sufficiently small fixed $\eta>0$. By the preceding proof its probability tends to one under **all** tilts $g_{s+d}/G_{s+d}$ with $|d|=O(\sqrt m)$. On this event, uniformly over these $d$,
\[
          g_{s+d}/g_s=(1+o(1))\lambda_1^d .
\]
Indeed $c_{s+d-N}/c_{s-N}\to1$ uniformly where $s-N\ge\eta m/2$, by the binomial ratios, and the other part costs exponentially little. Under the original tilt this gives
\[
 \mathbb E_{\rm tilt}[\mathbf1_G (\lambda_1/b_m(n/m))^d]
  =(1+o(1)) b_m(n/m)^{-d} G_{s+d}/G_s \to e^{2F''(\rho)u^2}
\]
for $d/\sqrt m\to u$. The last limit follows by multiplying consecutive $G$ ratios, whose logs at $j=s+O(\sqrt m)$ equal $\log b_m(2j/m)+O(1/m)$ by their factorial formula, and Taylor expanding. Integer rounding of $u\sqrt m$ in the left side has negligible effect: the difference in the exponent is $o_P(1)$ since $\lambda_1/b_m(n/m)\to1$, and uniform integrability on $G$ follows from the bound for $2d$ and boundedness of the log ratio there. Conditioning on $G$ thus gives convergence of moment generating functions to those of the normal in (1), and $\Pr_{\rm tilt}(G)\to1$ completes the proof.

## 5. Why knowing the subspace alone loses information

There is a further measurable distinction between the true law and the normalized containment tilt in the strict region of this file. Given the top gap, let $y$ be a top left singular vector in the $h$ output coordinates, of norm one (any phase). For the true exact mask we have
\[
 h\sum_{i\in S}|y_i|^4\ \to\ 2\big(1-(1-p)q^2\big),\qquad
 q=\frac{\rho-x_-(b_+)}{\rho+p}>0. \tag{3}
\]
For the containment tilt alone this limit is $2$. In fact, for **any** subspace reweighting retaining a uniform orientation within the proposed set, a simple top vector has the uniform sphere law. Requiring a top gap as well as the statistic in (3) separates the true distribution from these reweightings. Thus $L$ and $L_0$ have mean absolute difference tending to two below the boundary. This comparison is between joint densities under the reference experiment, before any extra normalization depending on the entire circuit. It does not assert that every adaptive use of a containment evaluator must fail.

Here is a proof. Fix the subspace $W$ and a frame with the leading input direction inside the compressed system equal to its first coordinate. Denote by $a_l$ the projected state's photon-number law in that direction. Let $\Pi_l(y)$ be the projector in $\operatorname{Sym}^n\mathbb C^h$ onto $l$ photons along $y$, and $M$ the normalized projector onto positive compositions in the $h$ modes. Under the rotation $V$ within the frame $y=V e_1$. After tilting by $L_{\rm in}$ the density of the direction against the uniform sphere is the mixture with weights $a_l$ of
\[
         \frac{D_n(h)}{D_{n-l}(h-1)}\operatorname{tr}(M\Pi_l(y)).
\]
Indeed on fixing the first column the Haar twirl on its complement kills coherences between different $l$ and makes the complement state uniform in each sector. The displayed density integrates to one for each $l$ by irreducibility. By Section 4 it suffices to consider $l/(n+h)\to q$.

For any density $M$ these moments of $y$ depend linearly on $M$. First evaluate for $M=|w^n\rangle\langle w^n|$ with $w$ a complex unit vector. The trace in the formula is then $\binom nl|\langle w,y\rangle|^{2l}(1-|\langle w,y\rangle|^2)^{n-l}$. Thus up to overall phase
\[
 y=\sqrt{T}w+\sqrt{1-T}\,\xi,\qquad
 T\sim{\rm Beta}(l+1,n-l+h-1),
\]
where $\xi$ is an independent uniform unit vector orthogonal to $w$. For moments of any fixed degree of $\sqrt h\, y_i$ on a fixed number of sites, balanced between vectors and conjugates, this formula gives a polynomial in $z_i=\sqrt h\,w_i$ and their conjugates. Its coefficients converge to those obtained by replacing $T$ by $q$ and $\sqrt h\,\xi_i$ by independent standard circular complex normals. Indeed $T\to q$ in moments and the complex sphere formula pairs the $\xi$ entries with factors $\delta_{ij}-z_i\bar z_j/h$ and overall scale $h^d/(h-1)_d$ for $d$ pairs. Only finitely many terms enter.

To recover expectations for the actual diagonal $M$, monomials in $z$ unbalanced at any site contribute zero by phase invariance. As in Section 3 of sources.md, replace $\prod |z_i|^{2r_i}$ by the expectation under $M$ of $h^{\sum r_i}\prod X_i^{\underline{r_i}}/n^{\underline{\sum r_i}}$ for occupation vector $X$, by uniqueness of the symbol. For each fixed set of nonzero exponents this converges to $\prod_i r_i!p^{r_i-1}$ by the positive composition binomial formula in queries.md, since $(n-h)/n\to p$. Hence fixed absolute moments factor across different sites. In one site the limiting fourth moment is
\[
 2(1-q)^2+4q(1-q)+2p q^2.
\]
The eighth moment is bounded. Exchangeability and factorization of the two-site fourth moments now give (3) in probability by the second moment method. Under a uniform rotation the analogous limit is two by Gaussian sphere normalization. This proves the distinction including the orientation of the singular vector.


In fact, the empirical distribution of the $h|y_i|^2$ converges weakly in probability to
\[
  \frac1p E_{1-(1-p)q}-\frac{1-p}p E_{1-q},
\]
where $E_v$ denotes the exponential distribution of mean $v$. It is nonnegative since the density is nonnegative at the origin by $q\le 1/(2-p)$, and the negative term has the faster decay. To see the limit, the substituted $z_i$ moments are those of a signed mixture of circular normals of variance $p$ and a point mass at zero with coefficients $1/p$ and $-(1-p)/p$. Adding the independent Gaussian noise as above gives the stated moments for each squared modulus. By the factorization at two sites, every empirical moment converges in probability. The limit has an exponential moment near zero and hence is moment determinate. Applying the method of moments on almost surely convergent subsequences of the empirical moments gives weak convergence in probability.

