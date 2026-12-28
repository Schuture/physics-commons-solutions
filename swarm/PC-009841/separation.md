# Exponential separation below the sampling boundary

**Proved analytically.** Suppose $\alpha(3+\rho)<2$, with $\rho=\alpha\sinh^2 r$. There are constants $c>0$ and events $E_m$ depending on the supplied network and the observed mask alone such that for all large $m$
\[
       \Pr_{\mathsf P}(E_m^c)\le e^{-cm},\qquad
       \sup_S\Pr_{U\ {\rm Haar}}((U,S)\in E_m)\le e^{-cm}. \tag{1}
\]
The tests can be evaluated in polynomial time. The key fact is a mismatch between curvature for a fixed network and curvature after Haar averaging. This proof needs only the elementary two-copy twirl and the coefficient comparison (4) of [containment.md](containment.md). In particular, it does not need the asymptotic mask spin calculations.

## 1. Containment likelihoods at different photon totals

Fix a candidate set $S$ of size $h$ with $h/m\to p=\rho/(1+\rho)$. Keep this same set while varying the number of pairs $t$. Take $g_t,G_t,H_t$ as in containment.md. Using natural logarithms, for $2t/m\to x>0$,
\[
 \frac1m\log G_t\to F(x),\quad
 F(x)=\tfrac12 D(\alpha,x)+D(p,x)-D(1,x),
 \qquad D(a,x)=(a+x)\log(a+x)-a\log a-x\log x .
\]
We have
\[
 F''(x)=-\frac{\alpha}{2x(\alpha+x)}
                +\frac{1-p}{(p+x)(1+x)}.
\]
Under the hypothesis $F''(\rho)>0$. The numerator after multiplying by $2x(\alpha+x)(p+x)(1+x)$ is
\[
 (2-2p-\alpha)x^2+\alpha(1-3p)x-\alpha p.
\]
The leading coefficient is positive since $\alpha<2/(3+\rho)<2/(1+\rho)$. Thus $F''$ has a unique positive zero $x_*<\rho$, is negative to its left and positive to its right. Choose **fixed** $0<x_1<x_2<x_*$ sufficiently close to $x_*$ that
\[
 F(\rho)>F(x_2)+\frac{\rho-x_2}{x_2-x_1}\big(F(x_2)-F(x_1)\big). \tag{2}
\]
Indeed the right side tends to the tangent extrapolated from $x_*$, strictly below $F(\rho)$.

We first show for $2t_1/m\to x_1$ that
\[
 \mathbb E (g_{t_1}/G_{t_1})^2=\exp(o(m)). \tag{3}
\]
Apply (2) of twocopy.md with the measurement the flat state on $h$ modes at $n'=2t_1$, extended by vacuum. The moment is $\sum_J p_I(J)p_{F_h}(J)/p_{F_m}(J)$. By (5) there, a summand with $J/m\to z\in[0,x_1]$ has upper logarithmic rate $-I_\alpha(z)/2-I_p(z)+I_1(z)$ where $I_a(z)=2D(a,x_1)-D(a,x_1+z)-D(a,x_1-z)$. We check that this rate is nonpositive. Set $q_a=x_1/(x_1+a)$. Since $F''(x_1)<0$ we have $2q_p+q_\alpha<1+2q_1$. The three numbers $q_p,q_p,q_\alpha$ lie in $[q_1,1]$. For $0<u<1$ bound the increasing convex function $f(t)=\operatorname{atanh}(tu)$ by its chord on this interval. This gives $2f(q_p)+f(q_\alpha)\le f(1)+2f(q_1)$. Taking $u=z/x_1$ shows by differentiation that $I_\alpha/2+I_p-I_1$ is nondecreasing from zero. Continuity covers the endpoint. Thus (3) follows by the largest-term bound and Jensen.

## 2. A lower tail for a smaller photon total

For every fixed $\eta>0$,
\[
             \Pr(\log g_{t_1}<\log G_{t_1}-\eta m)
                    \le e^{-c_\eta m}. \tag{4}
\]
Here is the concentration argument. Let $D_S$ denote the compressed pair matrix, $R$ the active columns of $U$, and $\lambda_i$ its decreasing squared singular values as in containment.md. The norm $\|D_S\|_{\rm op}$ is $2$-Lipschitz in the Frobenius metric on $U(m)$ by telescoping $RR^t$, and bounded by one. Its mean stays bounded below: at $t=1$ the coefficient is half the squared Frobenius norm, so
\[
 \mathbb E\|D_S\|_{\rm op}\ge
 \mathbb E\|D_S\|_{\rm op}^2\ge 2G_1/h=k(h+1)/(m(m+1))\to\alpha p>0 .
\]
Choose $b>0$ smaller than half this limit. By Haar concentration the event $\lambda_1<b^2$ has exponentially small probability. We use the standard inequality for an $L$-Lipschitz real function $f$ with the Frobenius metric,
\[
        \Pr(|f-\mathbb Ef|\ge u)\le 2\exp(-c_0 m u^2/L^2),
\]
for example [E. Meckes, Theorems 5.16–5.17](https://case.edu/artsci/math/mwmeckes/elizabeth/Haar_book.pdf).

Define $\widetilde g_t$ by replacing $\lambda_1$ by $\max(b^2,\lambda_1)$ in $g_t$. Then $\log\widetilde g_{t_1}$ is $O(m)$-Lipschitz. Indeed for the coefficient of $\prod(1-\lambda_i z)^{-1/2}$ all partial derivatives are nonnegative and
\[
 \sum_i\partial_{\lambda_i} g_t=(t-1+h/2)g_{t-1},\qquad
 g_t\ge (\lambda_1/2)g_{t-1}.
\]
For the identity, increment each possible exponent in a degree-$t-1$ monomial before differentiating. For the inequality increment just the first one. Thus the gradient of the log in the eigenvalue variables has $\ell^1$ norm $O(m)$ when the first variable is at least $b^2$. Use the line segment between clipped eigenvalue lists. Each ordered squared singular value is $4$-Lipschitz by the singular-value variational principle, and clipping preserves that bound.

By (3) and the second moment inequality, $g_{t_1}\ge G_{t_1}/2$ with probability at least $\exp(-o(m))$. This also holds for the larger clipped coefficient. Therefore the mean of its log is at least $\log G_{t_1}-o(m)$, since a fixed linear deficit on any subsequence would contradict the preceding concentration inequality. Applying concentration once more and then removing the clipping proves (4).

## 3. Extrapolating to the actual total

Put $t_i=\lfloor m x_i/2\rfloor$ and take any $2s/m\to\rho$. Since $\log H_t$ is concave on the integers, (4) of containment.md gives
\[
 \log g_s\le(1+a_m)(\log g_{t_2}+\log(2t_2+1))-a_m\log g_{t_1},
 \qquad a_m=\frac{s-t_2}{t_2-t_1}.
\]
Zero top singular value gives zero containment and may be ignored. By Markov $\log g_{t_2}\le\log G_{t_2}+\eta m$ except with probability $e^{-\eta m}$. Apply (4) and take $\eta$ small compared with the fixed gap in (2). There are constants $c_1,c_2>0$ such that
\[
                 \Pr_U(g_s/G_s>e^{-c_1 m})\le e^{-c_2 m}. \tag{5}
\]
The proof is uniform for $h/m$ and $2s/m$ within sufficiently small fixed neighborhoods of $p,\rho$. To see this directly, choose closed neighborhoods preserving $F''(x_1)<0$, a positive lower bound on the gap in (2) (using $2s/m$ and $h/m$ for the endpoint and set fraction), and a positive lower bound on $\alpha h/m$. Compactness gives (3) uniformly by subsequences. The Lipschitz constants and the successive choices of $\eta,c_1,c_2$ can then be made uniform as well.

Under the true law, conditional on the total **and exact mask**, the row subspace $W$ has density $L_0=g_s/G_s$ against its unweighted law. This follows from $\mathbb E_V L=L_0$ in containment.md, regardless of the sampling-side condition. Hence the true conditional probability of $g_s/G_s\le e^{-c_1 m}$ is at most $e^{-c_1 m}$. Define $E_m$ by the mask-size restriction above and the existence of an even total in the specified neighborhood with $g_s/G_s>e^{-c_1m}$. The union bound over $O(m)$ totals in (5) proves the second bound in (1). The true probability of violating either neighborhood decays exponentially by the sector generating function and the geometric conditioning argument of sampler.md, now with fixed relative widths. This proves the first bound.

Rational neighborhoods and a cutoff $2^{-\lceil a m\rceil}$ for any sufficiently small fixed rational $a>0$ work by the same argument. One may leave a factor of two slack at the cutoff, since both rate bounds permit this. The determinant series and perturbation estimate in containment.md therefore permit testing with polynomial bit precision and polynomial time.

## 4. Consequences

With true joint probability $1-e^{-\Omega(m)}$ we have $\log(P_U(S)/\overline P(S))\ge cm/2$, by restricting to $E_m$ and changing measure. In particular $I(U;S)=\Theta(m)$, by binary relative entropy on the event and the upper bound $m\log2$. Each class below has TV error tending to one in Haar probability.

* A sampler selecting from $\exp(o(m))$ candidates generated independently of $U$, with arbitrary dependence among candidates and arbitrary selection using $U$. Use a union bound in (1). This includes polynomially capped rejection from any circuit-independent proposal.
* A sampler with $I(U;S_{\rm out})=o(m)$. Indeed (1) also applies against the product of Haar and its own output marginal. Binary relative entropy forces the event to have vanishing candidate probability. In particular $o(m)$ bits about $U$, even read adaptively with independent private coins, cannot suffice.
* A law with point probabilities polynomial of degree $L=o(m)$ in entries of $U,\overline U$. In fact for any such polynomial $f$, $\|f\|_2/\|f\|_1\le\exp(O(L(1+L/m)))$ when nonzero, as proved below. Apply Cauchy–Schwarz at each fixed mask to its point probability on $E_m$, then sum its Haar mean over the masks. This also rules out $L^1$ approximation by signed point probabilities of these degrees with bounded joint $L^1$ norm, by using absolute values in the same bound.
* The clipped angular sampler in [prior.md](prior.md) even for cutoffs $L=o(m)$. Its signed likelihood before clipping is a polynomial in $U$ and its conjugates of degree at most $2L$ by the particle reductions. Alternatively, on typical total sectors the diagonal reproducing kernel at degree $j$ is at most $\binom nj^2/N_j$ by extending the orthonormal coefficient basis there to all coefficients and using $\sum_\gamma\phi_\gamma(x)^2\le(\sum_\gamma\phi_\gamma(x))^2=\binom nj^2$. Through degree $L$ this bounds the entire kernel by $\exp(o(m))$, also off the diagonal by Cauchy–Schwarz, since $N_j\ge\exp(-O(j))$ by its factorial formula and $\log\binom nj=o(m)$ uniformly for $j\le L$. Integration against the true occupation law, mask conditioning, clipping and normalization thus produce a density bounded by $\exp(o(m))$ against the reference, as the unclipped integral is one. Apply (1) and discard atypical totals at vanishing cost.

In each case the joint TV tends to one and equals the Haar mean of conditional TV. This gives convergence in Haar probability. These restrictions do not cover all classical polynomial-time samplers.

### Proof of the polynomial norm estimate

Use the Frobenius metric and the log-Sobolev inequality on $U(m)$ with constant $O(1/m)$ ([Meckes, Theorem 5.16](https://case.edu/artsci/math/mwmeckes/elizabeth/Haar_book.pdf)). Normalize $\|f\|_2=1$. Then
\[
 -2\log\|f\|_1\le \int |f|^2\log |f|^2
 \le (C/m)\int|\nabla f|^2
 \le (C/m)L(m+L-1).
\]
The first inequality is Jensen applied to $|f|^{-1}$ under the probability $|f|^2\,dU$. The second uses the inequality for $|f|$ (or a smooth regularization). For the last, a polynomial is a sum of matrix coefficients of tensor representations with at most $L$ fundamental or conjugate factors. On each such space minus the group Laplacian acts through the negative sum of squares of the representation derivatives on a real Frobenius-orthonormal skew-Hermitian basis $X_i$, by differentiating along the geodesics $e^{tX_i}U$. On $l$ factors the diagonal contributions give $lm$ times identity. Each ordered pair of distinct factors contributes an operator bounded above by identity. Indeed $-\sum_i X_i\otimes X_i$ is the flip, as is its conjugate, while $-\sum_i X_i\otimes\bar X_i$ is the negative outer product of $\sum_a e_a\otimes e_a$ with itself. These identities follow at once by taking imaginary diagonal units and, for $a<b$, $(E_{ab}-E_{ba})/\sqrt2,\ i(E_{ab}+E_{ba})/\sqrt2$. Thus these spaces are spanned by eigenfunctions with eigenvalue at most $l(m+l-1)$. Integration by parts gives the claimed energy bound.

