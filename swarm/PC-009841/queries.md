# Adaptive forward queries at weak squeezing

**Proved analytically.** This is a consequence of [separation.md](separation.md), restricted to a black-box model. It places no lower bound beyond polynomial on the time to process an explicit matrix. Write $s=\sinh^2 r$, $\rho=\alpha s$, $p=\rho/(1+\rho)$, $u=\rho(1-\log p)$. Suppose
\[
 \alpha(3+\rho)<2,\qquad
 \frac{e(1+\rho)}{\rho}\tanh r\,\frac{u}{1+u}<1 . \tag{1}
\]
For example, for every fixed $0<\alpha<2/3$ these conditions hold for sufficiently small fixed $r>0$ since $r|\log r|\to0$. Every classical procedure accessing $U$ only through $o(m)$ adaptive forward products $x\mapsto Ux$, with unrestricted precision and postprocessing, has TV error tending to **one** in Haar probability. Its queries may be randomized. A procedure given the whole matrix can of course obtain every column in $m$ products.

## 1. A rare event defined by the likelihood

Let $c>0$ be the constant in (1) of separation.md. Use the total band $\mathcal B=\{n:|n-ks|\le \sqrt{m\log m}\}$ and require $|h-pm|\le 2m^{2/3}$. The discarded probabilities vanish by the reference marginals and Chebyshev. Let
\[
 \ell_{\mathcal B}=\frac{\sum_{n\in\mathcal B}\pi(n)P_{U,n}(S)}{\overline P(S)} .
\]
The true joint law with the hidden total restricted to $\mathcal B$ has this density with respect to $\mathsf Q$. Thus with true probability tending to one the mask has the required size and $\ell_{\mathcal B}>\exp(cm/2)$. Indeed on the event in (1) of separation.md the part of the restricted law below the threshold has mass at most $\exp(-cm/2)$. We show that a forward-query algorithm almost never reaches this threshold.

## 2. Conditional Haar bound

Fix the private randomness. By orthogonalizing and padding the queries we can assume that $q=o(m)$ orthonormal columns $X$ are queried, with known images $Y=UX$. The columns of $Y$ have the Haar frame law and, given the transcript, the action between the complements is Haar. This follows inductively: for each history the next new unit vector is fixed in the remaining input space, so its image is uniform in the remaining output space, leaving a Haar isometry on the complements. Queries in the previous span need no new answer. We consider measurable procedures.

At fixed total $n$, put $D=D_n(m)$ and $M$ the normalized mask projector from twocopy.md. The number $l$ of bosons in the queried input space has some law $a_l$ for the true input. For state $M$ let $b_l$ be the corresponding law in the image space $Y$. The complement twirl removes cross terms between different $l$, by its scalar phase, and replaces each complement factor by identity divided by $D_{n-l}(m-q)$ by irreducibility. On the known $l$-particle space the two positive reduced operators have traces $a_l,b_l$, and their overlap is at most $a_l b_l$. Therefore
\[
 \mathbb E[L_{n,S}\mid\text{transcript}]\le
 \sum_{l=0}^n\frac{D}{D_{n-l}(m-q)}\,a_l b_l . \tag{2}
\]
This holds for **any** mask selected as a function of the transcript. We bound the factors uniformly on the bands under consideration.

* First, $D/D_n(m-q)\le C^q$ by reducing $m$ one by one. Also
\[
 D_n(m-q)/D_{n-l}(m-q)
 \le(m+n)^l/n^{\underline l}\le[e(m+n)/n]^l,
\]
since the geometric mean of the largest $l$ integers among $1,\ldots,n$ is at least $(n!)^{1/n}\ge n/e$.
* For any fixed $1<z<1/\tanh r$ we have $a_l\le C_z^q z^{-l}/\pi(n)$ for even $n$. Indeed enlarge the queried space on the active inputs by taking the real span of the real and imaginary parts of the active pieces of its columns and complexifying. Include also the entire inactive space. The enlarged active dimension is at most $2q$, and the active enlargement is a real rotation of coordinate modes. The true unconditioned state is invariant under such rotations. It has the product squeezed law on those modes and vacuum outside the active space, so the exponential moment of their total is at most $[1+s-s z^2]^{-q}$. Number in the original subspace is dominated by number in the enlargement, since the projections are nested. Conditioning on total $n$ costs at most $1/\pi(n)$. On the specified band Stirling in the sector law gives $\pi(n)\ge m^{-C}$ for even $n$. Equivalently the centered log mass loses $O(\log m)$ by Taylor expansion of the entropy.
* Let $R_S=\|Y^\dagger P_S Y\|_{\rm op}$, where $P_S$ is the coordinate projection. For each unit $y$ in the image space, in state $M$ the $j$th binomial moment of occupation along $y$ is at most $[(n/h)R_S]^j$. Indeed for a fixed occupation vector $x$ the moment is
\[
 \sum_{|\lambda|=j}\binom j\lambda
 \prod_i |y_i|^{2\lambda_i}\binom{x_i}{\lambda_i}
\]
by expanding the creation and annihilation operators. On averaging over positive compositions on $S$ the binomial product is zero for support outside $S$ and otherwise equals $\binom{n+d-1}{h+j-1}/\binom{n-1}{h-1}$, where $d$ is the number of nonzero $\lambda_i$. This follows by the ordinary binomial generating series. The ratio is at most $(n)_j/(h)_j\le(n/h)^j$, by $d\le j$. Averaging over directions $y$ in the $q$-space gives
\[
 \sum_l b_l \binom lj\le D_j(q)[(n/h)R_S]^j
\]
by the uniform sphere resolution of identity in the $j$-particle symmetric power (or first selecting $j$ of the $l$ particles). Hence for any $z'>1$ with $(z'-1)(n/h)R_S<1$,
\[
 b_l\le (z')^{-l}\big[1-(z'-1)(n/h)R_S\big]^{-q}
\]
by the binomial series.

## 3. Uniform capture by the queried columns

With probability tending to one, simultaneously on all masks of the required size,
\[
 R_S\le p(1-\log p)+\eta
\]
for any fixed $\eta>0$. Indeed, for any fixed unit vector $v$ in $\mathbb C^q$, $Yv$ is Haar on the sphere, so its squared moduli are independent unit exponentials divided by their sum. The sum of the largest $h$ of the unnormalized exponentials $E_i$ is at most $h t+\sum_i(E_i-t)_+$ with $t=-\log p$ and $\mathbb E(E_i-t)_+=p$. Fixed positive deviations of the empirical means have exponentially small probabilities by Chernoff. A fixed sufficiently fine net of the unit sphere in $\mathbb C^q$ has size $\exp(O_\eta(q))$ by volume comparison. Use the union bound and the $2$-Lipschitz property of $\|P_S Yv\|^2$ on unit vectors, uniformly in $S$.

By (1) choose $z<1/\tanh r$, $z'<1+1/u$ and then $\eta$ with strict slack both in $(z'-1)(n/h)R_S<1$ and in $e(m+n)/(nzz')<1$. Equation (2) is therefore bounded by $m^C C_2^q=\exp(o(cm))$ on the good transcript event, for every retained even $n$ and mask size. The density $\ell_{\mathcal B}$ is a subconvex combination of these sector likelihoods at the selected mask, with coefficients independent of $U$ given that mask. Conditional Markov at the threshold in Section 1 proves the desired vanishing probability. Averaging the private coins preserves the bound, proving separation in Haar-mean TV and hence in Haar probability.


## 4. Reverse queries alone

For **only** reverse queries $y\mapsto U^\dagger y$, the linear lower bound holds everywhere that $\alpha(3+\rho)<2$, without the second condition of (1). In this case $X$ is the random Haar frame even for adaptive queries, and $Y$ can be arbitrary subject to the transcript rule. At any fixed $n$ the mean of $a_l$ in (2) is
\[
               D_l(q) D_{n-l}(m-q)/D_n(m),
\]
by Haar averaging the state on the whole symmetric power and counting dimensions. For $1\le q=o(m)$, $\max_{l\le n}D_l(q)=\exp(o(m))$ uniformly over the total band by the binomial bound. With probability tending to one all the values $a_l$ for all those totals are at most $m^4$ times their means by Markov and a union bound. Equation (2) therefore bounds the conditional likelihood by $\exp(o(m))$ for **every** mask in the band, since $\sum_l b_l=1$. Apply Section 1 as for forward queries. Padding to at least one queried direction covers the empty transcript.

This reverse-only proof and the weak-squeezing proof above use the random frame on one side. The full forward-only theorem, with no weak-squeezing condition, is proved by a different argument in [forward.md](forward.md).

