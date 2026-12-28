# Likelihood, TV and the sampler

**Proved.** We use the notation of [cycles.md](cycles.md). The proof uses the [two-copy estimate](twocopy.md), including its integer sign check. Write $\Phi$ for the standard normal distribution function.

## 1. Reference law and the typical window

A single squeezed input has pair-count generating function $(1+s-sx)^{-1/2}$, by expanding its pair exponential. Hence the total $n=2l$ has mass
\[
 \pi(2l)=(1+s)^{-k/2}\frac{(k/2)_l}{l!}\left(\frac{s}{1+s}\right)^l .
\]
Number-conserving detection ignores coherences between sectors. In a sector the input is as in the two-copy calculation. By irreducibility of $\operatorname{Sym}^n$ its Haar-mean number law is uniform over the $D_n(m)$ weak compositions. Thus a mask $S$ with $h$ clicks has conditional probability $\binom{n-1}{h-1}/D_n(m)$ when $1\le h\le\min(m,n)$. For $n=0$ the mask is empty. This gives the independent reference $\mathsf Q$ on $(U,n,S)$ and the density of $\mathsf P$ is $L=L_{n,S}(U)$, equal to one in the vacuum sector. Write $\ell(U,S)=P_U(S)/\overline P(S)$ for its conditional expectation given $U,S$ under $\mathsf Q$.

Take
\[
 \mathcal W=\{n>0,\ |n-ks|\le m^{2/3},\ |h-mp_m|\le m^{2/3}\}.
\]
The mass $\omega$ of the complement under either joint law is smaller than every inverse power of $m$. Indeed the centered total has log moment generating function $O(m t^2)$ for small $t$, uniformly over $s$ in a compact subset of $(0,\infty)$. A Chernoff bound at $|t|=c m^{-1/3}$ proves the claim even for half the width. Conditional on such a total, uniform compositions are independent geometrics of mean $n/m$ conditioned on their sum, at cost $O(\sqrt m)$ by Stirling. The unconditioned $h$ is binomial with mean $mn/(m+n)$ within half the width of $mp_m$, by the derivative bound. The same Chernoff argument applies.

## 2. Exhaustion of the second moment

Put $V_K=\sum_{j\le K}v_j$ and $X_K=\sum_{j\le K} T_j$. If $\beta<1$, equivalently $\alpha(3+\rho)>2$, then
\[
 V=\sum_{j=1}^\infty v_j=-\tfrac12\log[(1-\beta)(1+d)]<\infty.
\]
The two-copy result, uniformly throughout $\mathcal W$, gives
\[
 \mathbb E_{\mathsf Q}(\mathbf1_{\mathcal W}L)^2\longrightarrow
 \frac{B/C}{\sqrt{1-2A(1/B-1/C)}}=e^V . \tag{1}
\]
The last equality follows by substituting $A=\rho(1+s), B=\rho(1+\rho), C=\rho(2+\rho)$.

For fixed $K,D$ use the polynomial
\[
 g(U,S)=\sum_{l=0}^D [t^l]\exp(t X_K-t^2 V_K/2).
\]
The cycle theorem gives
\[
 \mathbb E_{\mathsf Q}g^2\longrightarrow F_D(V_K),
 \qquad
 \mathbb E_{\mathsf P}(\mathbf1_{\mathcal W}g)\longrightarrow F_D(V_K),\qquad
 F_D(v)=\sum_{l=0}^D v^l/l! .
\]
Indeed the two-variable generating function under $N(0,V_K)$ for the second moment is $\exp(tuV_K)$, and the single generating function under $N(V_K,V_K)$ is $\exp(tV_K)$. The window costs $o(1)$ by the higher moment bounds. Consequently
\[
 \mathbb E_{\mathsf Q}(\mathbf1_{\mathcal W}L-g)^2
     \longrightarrow e^V-F_D(V_K),\qquad
 \mathbb E_{\mathsf Q}|L-g|\le \omega+
       \sqrt{\mathbb E_{\mathsf Q}(\mathbf1_{\mathcal W}L-g)^2}. \tag{2}
\]
The last bound applies also to $\ell$ by conditioning. Both $K$ and $D$ can be chosen independently of $m$ for an arbitrarily small fixed error. This is a polynomial version of the Gaussian cycle conditioning method (compare [Banerjee and Ma, Proposition 1](https://arxiv.org/pdf/1804.00567)). The argument here explicitly controls a polynomial approximant, and discards only a window complement in $L^1$.

**Limiting law and TV.** Under $\mathsf Q$, $\ell$ converges in distribution to $\exp(Z-V/2)$, $Z\sim N(0,V)$. For fixed $K,D$, $g$ has the polynomial Gaussian limit. As $D\to\infty$ this converges in Gaussian $L^2$ to $\exp(Z_K-V_K/2)$, $Z_K\sim N(0,V_K)$, by the same second moment calculation. Let $K\to\infty$ and use (2) on bounded Lipschitz tests. The same argument works for Lipschitz tests of linear growth by uniform integrability for the fixed polynomials. In particular
\[
 d_{\rm TV}(P_U,\overline P)\xrightarrow{\Pr_U} 2\Phi(\sqrt V/2)-1 . \tag{3}
\]
To see concentration over $U$, first replace $\ell$ inside $\tfrac12\mathbb E_{\overline P}|\ell-1|$ by $g$. Its two-mask version in the cycle theorem and uniform integrability from fourth moments imply vanishing variance over $U$ of the replacement. The approximation error in Haar mean goes to zero in the iterated limits by (2). The constant is the half absolute first centered moment of the lognormal, obtained by splitting the Gaussian integral at $Z=V/2$. One can likewise obtain weak convergence of the conditional likelihood law in Haar probability using each bounded Lipschitz test.

## 3. The other side, including equality

If $\beta\ge1$ then $V_K\to\infty$, also at equality because of the harmonic sum. At each fixed $K$ with $V_K>0$, the event $E_K=\{X_K>V_K/2\}$ has limiting probabilities
\[
 \mathsf Q(E_K)\to\Phi(-\sqrt{V_K}/2),\qquad
 \mathsf P(E_K)\to\Phi(\sqrt{V_K}/2).
\]
Use the cycle theorem and then let $K\to\infty$. In particular the Haar mean of $d_{\rm TV}(P_U,\overline P)$ tends to one, hence it also tends to one in Haar probability. The event uses the supplied network and only the mask. The same separation holds against **any** family $Q_U$ with
\[
 \sup_m \mathbb E_U\sum_S Q_U(S)^2/\overline P(S)<\infty, \tag{4}
\]
since the joint probability of $E_K$ is at most the square root of the product of this bound and $\mathsf Q(E_K)$. It also holds if the joint laws are within $o(1)$ TV of such families. More generally it holds against laws contiguous to $\mathsf Q$, by taking a diagonal sequence $K\to\infty$ sufficiently slowly. For each *fixed* testing error the test above is polynomial to evaluate. Separation from this reference places no general bound on the power of polynomial-time samplers.

## 4. Sampling when $\beta<1$

Use the model in the question, with the active count provided and efficiently specified physical parameters. Choose a rational $0<\tau<\epsilon\delta/20$. Take $K,D$ so the right side of the first limit in (2) is below $\tau^2/16$. In $g$ we may use the finite-size $V_{K,m}$ in place of $V_K$, which leaves all limits unchanged. The following describes the algorithm for large sizes. Section 5 gives a test with a finite fallback, so no unspecified crossover size is needed.

Round $s$ to a positive rational $\widehat s$ tending to $s$, close enough that the sector law changes by at most $\tau$ in TV. For instance on a known compact positive interval containing both, differentiating the single-mode mass shows the score is $(l-s/2)/(s(1+s))$ at $l$ pairs, of bounded mean absolute value. A telescoping product bound makes $O(\tau/m)$ absolute precision sufficient with an interval-dependent constant. Conditional vectors are unchanged. All arguments above also hold for $\widehat s\to s$, since the proofs allow such sequences. Use this rounded model throughout the finite computation.

* Propose a total by the displayed negative binomial law keeping only the window totals. If the total is discarded, count this as a rejected proposal. Otherwise propose a uniform weak composition by stars and bars, keeping its mask only when the window holds.
* On a retained proposal accept with probability $g_+(U,S)/M_m$ where $g_+=\max(0,g)$ and $M_m\ge1$ is a deterministic polynomial bound on $|g|$. Such a bound follows by using $|H_{ij}|,|G_{ij}|\le1$, bounded $Y_i$ and counting at most $m^j$ terms in each statistic. Take the triangle inequality through the finite polynomial for $g$. This costs $m^{O(KD+1)}$ arithmetic operations or less.
* Cap the number of trials at $\lceil 2M_m\log(1/\tau)\rceil$ (or a larger polynomial integer) and return an arbitrary mask on timeout.

For the analysis before rounding $U$, put $f=\mathbf1_{\mathcal W}g_+$ and $e_U=\mathbb E_{\mathsf Q}(|L-f|\mid U)$. It satisfies
\[
 \mathbb E_U e_U\le \omega+\sqrt{\mathbb E_{\mathsf Q}(\mathbf1_{\mathcal W}L-g)^2}.
\]
For $e_U<1/2$ the acceptance probability is at least $1/(2M_m)$, the timeout chance is at most $\tau$ and the normalized accepted law has TV error at most $e_U$, since the mass discrepancy is at most $e_U$. For $e_U\ge1/2$ use the trivial bound $1\le2e_U$. The mean TV error is thus at most $2\mathbb E_U e_U+\tau$.

All operations have polynomial bit cost. There is no need for an oracle returning exact real probabilities. Each trace term in (1) of cycles.md uses an even number of off-diagonal color changes, and $Y_i$ is either $1/\sqrt{\rho_m}$ or $-\sqrt{\rho_m}$. The square roots from the edge factors and the $Y$ factors cancel to integer powers. For rational complex entries, statistics and the polynomial with finite-size variances can therefore be evaluated rationally. On a bounded neighborhood of the unitary entries their Lipschitz constants in entrywise maximum norm are polynomial in $m$ by expanding the fixed-degree formulas and bounding each monomial by the product rule. Clip approximate acceptance probabilities to $[0,1]$. Inverse-polynomial entry error with sufficiently large fixed exponent makes the sum of the per-trial errors at most $\tau$ by coupling. The sector probabilities use a scalar recurrence with at most one square root in their common normalization. Stars and bars can use a uniform rank in a set of size $D_n(m)$ and combinatorial unranking. Round finite choices (including acceptance coins) using a bounded number of random bits so their accumulated TV error over the cap is at most $\tau$, e.g. by rounding cumulative probabilities to dyadics with error per boundary at most $\tau$ divided by the total number of possible boundaries across trials. Their logarithmic sizes are polynomial. All these bounds hold in worst-case time. Taking $\mathbb E_U e_U\le 2\tau$ gives total mean error at most $8\tau$ including the change of $s$, hence the Haar failure fraction is below $\delta$ by Markov.

## 5. An effective finite-size test

This section gives one way to avoid using an unknown finite-size threshold as advice. All of its work is polynomial for fixed parameters except a direct fallback at finitely many sizes. The costs can be very large.

Use the test $\omega\le\tau$ and
\[
 \mathbb E_{\mathsf Q}(\mathbf1_{\mathcal W}L-g)^2\le\tau^2 .
\]
Use the following computable **upper bound** for the second test. It exceeds its left side by $o(1)$. All comparisons can use rational arithmetic and the common sector normalization, or outward rounding with additional slack tending to zero. It suffices to use $K,D$ chosen by the strict limiting inequality, which can also be found by strict comparisons with increasing precision.

1. Compute $\omega$ by summing window masses. Compute $\mathbb E_{\mathsf Q}(\mathbf1_{\mathcal W}L^2)$ exactly for the rounded model by (2) of twocopy.md. For each retained $n,h$, compute the polynomials $f_I,f_M$ there using (4), (7) truncated in the site variables at $n$. In (4) take the constant Laurent term in the phase. In (7) multiply $h$ copies of the site series keeping both occupation sums through $n$. All powers of $d$ are even and powers of $c$ in the required coefficient are even, so the result is polynomial in the Legendre variable. Triangular change to the Legendre basis gives $p_I,p_M$. The tables have bounded numbers of variables of degree $O(m)$ and polynomial size. Factorials, multinomial expansions and products of $O(m)$ such series have polynomial-bit coefficients (clear common powers of two and factorial denominators first). The rational triangular system also has polynomial bit cost by fraction-free elimination. Use the direct fallback for $m<2$.
2. Compute $\mathbb E_{\mathsf Q}g^2$ as follows. Expand $g^2$ as a polynomial in the bits, reducing powers of bits. Each monomial depends on a fixed number of specified sites. Their mask inclusion probabilities given $n$ are ratios of composition counts, with $l$ required clicks having probability $D_{n-l}(m)/D_n(m)$, zero if $l>n$. Sum over the retained window **totals** only, without restricting $h$, and add $M_m^2\omega$ as an upper allowance for omitted totals.
3. For $\mathbb E_{\mathsf P}(\mathbf1_{\mathcal W}g)$ take a lower bound for $\mathbb E_{\mathsf P}g$ and subtract $M_m\omega$. Expand $g$ in products of no-click indicators by substituting $1-\mathbf1_{i\notin S}$ for the bits. For each term $a_D(U)\mathbf1_{D\cap S=\varnothing}$ use (2) of cycles.md. The empty set needs no approximation. In the other terms put $\Delta=\sqrt{\rho_m}Z_{DD}$, $l=|D|$. Expand $\det(\mathbf 1+t\Delta)^{-1/2}$ about zero through order $2R-1$ and use $t=1$. Its error in absolute value is bounded by
\[
 c_*^{-l-2R}\binom{l+2R-1}{2R}
       (\operatorname{tr}\Delta^2)^R .
\]
Indeed $\mathbf1+t\Delta$ on $0\le t\le1$ is bounded below by $c_*\mathbf1$ with $c_*=[2(1+\rho_m)]^{-1}$, since $1+s-\sqrt{s(1+s)}\ge1/2$ on the active modes before compression. Bound the Taylor coefficient of degree $2R$ about each point by factoring out the determinant there, using the eigenvalues of $\Delta(\mathbf1+t\Delta)^{-1}$ and the binomial series. Taylor's remainder gives the bound. By the fixed-entry estimates the Haar expectation of $(\operatorname{tr}\Delta^2)^R$ is $O(m^{-R})$. Multiply the computed Haar mean of the bound by a triangle bound on $|a_D|$, sum the errors and subtract them from the Taylor estimate, including the prefactor from the vacuum identity. The sum of all coefficient sup bounds is $O(m^{KD})$ by construction, so $R=KD+2$ suffices.

All Haar integrals in steps 2 and 3 are of explicit bounded-degree polynomials in $U,\overline U$. For example, unbalanced monomials integrate to zero by a common phase. For $q$ entries and $q$ conjugates the Haar tensor integral is the orthogonal projector onto the invariant tensors. By Schur–Weyl duality these are spanned by the vectorized permutations on $q$ tensor factors. Use any independent subfamily (Gram entries $m^{\#\text{ cycles of }\pi^{-1}\sigma}$) and its rational inverse Gram matrix to evaluate entries of the projector. This works also for $m<q$. The color traces in the determinant Taylor coefficients have even numbers of color changes as in Section 4. Thus bounded-degree expansion and these integrals involve only polynomially many rational operations with polynomial bit lengths. The only nonrational common sector constant can be handled by squaring after a sign check. Counting all terms of the test, the excess in the upper bound is $O(M_m^2\omega+M_m\omega)+o(1)=o(1)$.

By (2) the tests pass eventually. On failure one may truncate at total larger than $ks/\tau$ using Markov's inequality, then explicitly propagate the normalized pair polynomial in each sector and enumerate all occupations to form the mask probabilities. Use exact rational calculations with the original normalization for rounded $U$ and dyadic probability rounding. To bound the effect of changing $U$ in operator norm by $\xi$, the change of the tensor power in sector $n$ is at most $n\xi(1+\xi)^{n-1}$ by telescoping. The resulting occupation law changes in $\ell^1$ by at most this times $1+(1+\xi)^n$ by Cauchy–Schwarz. Normalizing adds at most the mass discrepancy. Choose $\xi$ and probability rounding small enough to spend at most another $2\tau$, which takes polynomial bit precision. Since the fallback size set is finite for the fixed parameters, its maximum runtime is a constant for the polynomial bound. This argument establishes existence for every $m$ and explicitly gives a terminating procedure.

