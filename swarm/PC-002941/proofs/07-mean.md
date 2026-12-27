# 7. Mean transmitted power and the coherent wave

**Proved.** In each of (6.3), (6.5) and (6.7), use the corresponding scale $\epsilon=k,k^3,\lambda^2$. For all sufficiently small values of the parameter being sent to zero there are constants $c,C>0$, independent of this parameter and of slab length, such that
$$
        |\mathbb E t_N|^2\ \le\ \mathbb E|t_N|^2
        \ \le\ C \tau^{-q}\exp(-c\epsilon^2 N),\qquad 0<q<1 .
 \tag{7.1}
$$
Here $\tau$ is one for normal incidence. In (6.5) the constants are uniform in $s$ if $m$ stays bounded below. In particular (7.1) is a lower bound on coherent amplitude extinction per length, $-\limsup_N N^{-1}\log|\mathbb E t_N|\ge c\epsilon^2/2$. There is no need for a coherent wavenumber pole or any interchange between averaging and an almost sure logarithm. The rate for mean power is of order $\epsilon^2$ also from the other side, since Jensen gives $\log\mathbb E|t_N|^2\ge\mathbb E\log|t_N|^2$ and the normalized expected log converges to $-2\gamma$.

Almost sure growth alone would leave a problem with rare events. We give a proof of (7.1) adapted to the small parameter. The change to past-dependent coordinates follows the idea used in Titov, [products, Section 2](https://github.com/DTitovAI/physics-commons-research/blob/d1ca6ff0335ab8d21f741bb3a25c419cb82e315c/pc-1333-stealthy-disk-stack/products.md). The quantitative block estimates are given below.

## 7.1 Dependence on the past

Use real normalized occupied transfers $A$ in the basis just before passage to traveling coordinates in (4.9). Thus $A=R(\theta)+O(\epsilon)$ with exponentially local fluctuations of size $\epsilon$. Let $\mathcal F_j$ be the labels through time $j$ and $\mathcal T$ denote the shift of the sequence one step left, local to this section. For sequences $x,y$ sharing the entire past at indices $<0$, let $P_x(-n,0)$ carry data at zero backwards to $-n$. Define
$$
 H(x,y)=\lim_{n\to\infty} P_y(-n,0)^{-1} P_x(-n,0).
$$
Successive differences are bounded by $C\epsilon e^{-\delta n}(1+C\epsilon)^{2n+1}$ as in Section 5.4. The maps are $1+O(\epsilon)$, compose by cancellation, and satisfy $H(\mathcal T x,\mathcal T y)=A(y)H(x,y)A(x)^{-1}$ when the sequences agree also at zero. Let $r(x)$ retain the strict past with future and present fixed to zeros, $C(x)=H(x,r(x))$, and
$$
                 A'(x)=C(\mathcal T x) A(x) C(x)^{-1}.
$$
If $x,y$ agree through zero then $C(x)=C(y)H(x,y)$ and similarly after shifting. Thus $A'$ is measurable through the current bit. These changes are real of determinant one.

In addition, $C(x)-1$ is exponentially local of size $O(\epsilon)$. For agreement on a radius $l$ truncate the holonomy definition to $n=\lfloor l/2\rfloor$. The discarded tail costs $O(\epsilon e^{-\delta' l})$ by the displayed successive bounds. The two finite products and their inverses differ at most by $C n\epsilon e^{-\delta(l-n)}(1+C\epsilon)^{2n}$ in the resulting ratio by telescoping. Shrinking $\delta'>0$ gives the assertion, and hence the same locality for $A'-R(\theta)$. For comparisons of pasts one can take identical futures since $A'$ ignores them.

We can normalize the new mean by a further constant conjugation $1+O(\epsilon)$ and use (4.9) again. To verify this even for small $\theta$, write $C=1+V$ with $V=O(\epsilon)$. Then
$$
  \mathbb E A'=\mathbb E A+[\mathbb E V,R(\theta)]+O(\epsilon^2)
             =\mathbb E A+O(\epsilon|\sin\theta|+\epsilon^2).
$$
Here $|\sin\theta|\gtrsim\epsilon$ and the mean trace changes by $O(\epsilon^2)$. In the construction of Section 4.3 the normalized traceless part is within $O(\epsilon)$ of $J$. More explicitly, with $P$ the new traceless part, $P=\sin\theta\,(J+O(\epsilon))$ and the new sine, after determinant scaling, is $\sin\theta\,(1+O(\epsilon))$. The sign is positive in our regimes. When the angle is near $\pi/2$ in (6.7), $|\cos\theta|\asymp|\lambda|$ and its change is $O(\epsilon^2)$. Thus the nonresonance bound of (4.9) persists. We keep the names $\theta,b,h$ for the new quantities. The coefficient $\mathcal S_b(2\theta)/2$ is bounded away from zero for small parameters. Indeed apply (4.10) in both gauges to the same norm exponent (bounded endpoint changes). The new past dependence makes the required truncation immediate for real directions. The two coefficients therefore differ by $o(1)$, and Section 6 supplies the strict limit.

## 7.2 Uniform positive drift on a finite block

Start from any fixed past and any real unit direction and draw fresh future bits including bit zero. Write the new log stretches as $G_j$ and take $n=\lceil\epsilon^{-2}\rceil$. In this conditional experiment,
$$
      \mathbb E\sum_{j=0}^{n-1}G_j
                =n\epsilon^2\big(\mathcal S_b(2\theta)/2+o(1)\big)\ \ge c_1>0 .
 \tag{7.2}
$$
Here the spectral density is for the *stationary* coefficients. To check uniformity of (7.2), revisit the finite sums in (4.11). Ignore the first $2L$ terms when using independence, at cost $O(\epsilon L)$ in total stretch. For $j\ge2L$ truncate the coefficients in that proof to the last $\lfloor L/10\rfloor$ bits. Their joint laws for indices in $[j-L,j]$ are then independent of the prescribed past and equal the corresponding stationary laws, up to the uniform $O(\epsilon^5)$ truncation error. The direction at $j-L$ depends only on earlier bits, giving the same factorizations. For mean moments the endpoint error in the recursion is $O(1/n)$ before division by $|1-e^{2im\theta}|$, with another $O(\epsilon L/n)$ contribution from early centered terms. Thus the moments for $m=1,2$ are $O(\epsilon L+1/(n\epsilon))$ and replacing a mean by one shifted by $L$ indices costs $O(L/n)$. Inserting these bounds into the iterated formula gives (7.2), since $\epsilon L^2=o(1)$. All estimates are uniform over the initial conditions.

## 7.3 Uniform exponential moment

The bound $|G_j|\le C\epsilon$ alone would give a poor estimate over $n$ steps. Put $d_j=\bar b_j$, $r_0=e^{2i\theta}$ and
$$
 V_j=\sum_{l\ge0} r_0^l \mathbb E(d_{j+l}\mid\mathcal F_{j-1}),\qquad
 D_j=d_j+r_0 V_{j+1}-V_j .
$$
These definitions use averaging over fresh bits for every past. The series is uniformly bounded by exponential locality and centering, since one can resample the entire old past, changing the term by at most $C e^{-\delta' l}$. The $D_j$ are bounded martingale differences by conditioning, and $w_j$ is measurable through time $j-1$. Since $w_{j+1}=r_0 w_j+O(\epsilon)$, summation by parts in (4.11) yields
$$
 S_n=\sum_{j<n}G_j
   =\epsilon\sum_{j<n}\operatorname{Re}(D_j w_j)+O(\epsilon+n\epsilon^2).
$$
The two endpoint terms are $O(\epsilon)$ and all intermediate $V$ terms multiply $w_{j+1}-r_0 w_j$. For any fixed real $t$, the conditional exponential moment of each leading summand with parameter $t$ is bounded by $1+C_t\epsilon^2$ by Taylor expansion and zero conditional mean. Iteration at $t=\pm2$ gives a uniform bound on $\mathbb E e^{2|S_n|}$. By (7.2) there is a fixed $0<q<1$ small enough that $\mathbb E e^{-q S_n}\le1-qc_1/2<1$, using the Taylor remainder $q^2 S_n^2 e^{|S_n|}/2$. Any shorter residual block has bounded exponential moment by the same argument.

Condition on each successive past including its starting direction. Iterating gives an inverse $q$th moment of stretch at most $C\exp(-c\epsilon^2 N)$. This bounds the inverse norm moment from above. All basis changes and the comparison to vacuum tails are bounded uniformly in the regimes claimed. Finally (3.2) and $0\le\mathcal T_N\le1$ imply $\mathcal T_N\le 2^q\tau^{-q}\|T_N\|^{-q}$ in unscaled $Z$ coordinates. Cauchy–Schwarz for the amplitude completes (7.1).

**Scope.** This proof concerns crossing the planes. A globally randomized rotation may be used to make the point law statistically isotropic, with the resulting law a mixture over orientations. For the scalar problem with positive contrast, the uniform result even permits a fixed incident laboratory direction and the sample faces following the planes (choose the incident side accordingly). Then $\tau$ is the absolute cosine with the plane normal. The exactly parallel case has probability zero, and $\tau^{-q}$ is integrable under uniform orientation, in both dimensions, because $q<1$. This option does not make the rotated ensemble translation ergodic. No oblique three-dimensional vector assertion is needed in (6.3).
