# 4U. Exponential extinction even with flat position volume

**Proved.** This strengthens the pointwise result of 4T and removes the need for the Gaussian bias in 4S. Retain the **patch restriction** in S1. In each period use physical volume there, either flat or with the weight of S1, and use the same zero-temperature limit with fixed translation coordinate. Take any subsequential weak limit, restoring the uniform origin. We do not require uniqueness of this limit or ergodicity. Write $\sigma_0^2=1/12$ for the flat prior and $\sigma_1^2=\sigma^2$ from S4 for the biased one. Let $\sigma_*^2$ stand for the applicable one. The point process and its decoration have the gap of S1. The pair law is aperiodic almost surely by (4S.5), valid for both priors as proved below.

Use the small-scattering regime (C1), fixing $q_0,C$ and the compact bound on slab contrasts, first taking $a$ small and then taking $\epsilon_0$ small at fixed $a,b$. For $0<s\le1$ put
$$
 r_s=a^2\epsilon^2 s
           \left[\frac{2-s}{4}\sigma_*^2-C_0a-o_{\epsilon}(1)\right].
                                                               \tag{4U.1}
$$
Here $C_0$ is independent of $a$ and $s$, and $o_\epsilon(1)$ tends to zero as $\epsilon_0\to0$ for fixed $s,a,b$, uniformly over the indicated frequencies and all the limits. For sufficiently small $\epsilon_0$ at such $s$,
$$
 \begin{split}
     \mathbb E |t_N|^s&\le C_1 e^{-Nr_s},\\
     \liminf_{N\to\infty}-N^{-1}\log|t_N|&\ge r_s/s
                                   \quad\text{almost surely}.
 \end{split}                                                    \tag{4U.2}
$$
Here $t_N$ is transmission through $N$ cells with identical host leads, at each prescribed energy. Bounded partial cells are permitted. $C_1$ may depend on the lead mismatch at that energy. In particular there is a rigorous positive **coherent amplitude extinction bound** from $s=1$. Mean power obeys the same bound since $|t_N|\le1$. The second inequality follows from the first by summability of the probabilities for any strictly smaller rate. The same lower bound holds for the limiting expected log norm $\gamma$ by Jensen. It gives
$$
    \liminf_{\epsilon\to0} \frac{\gamma}{a^2\epsilon^2}
                           \ge \frac{\sigma_*^2}{2}-C_0a         \tag{4U.3}
$$
by then taking $s\downarrow0$. Since $\epsilon^2=W^4/p^2$, this has quartic order in weak strength and order $k^6$ for fixed layers at low frequency. Section 4V gives exponential dynamical localization. Neither of these proofs assumes a conditionally independent future of the *positions*.

## U1. Conditional estimates on the whole free chart

We work first at period $n$ much longer than the tested word of $N$ cells, say $n>4N$. Throughout, keep the entire $Y$ sequence fixed. Its conditional distribution is immaterial. We can also condition on any complementary set of $X$ coordinates. Use the notation $\alpha=0$ for flat volume and $\alpha=1$ for the biased volume. The potential in the exponent of the density is
$$
          V_\alpha=\tfrac{\alpha}{2}(\|X\|^2+\|Z\|^2)
                                +\log\det F_c ,
             \qquad R_\alpha=V_\alpha-\tfrac{\alpha}2\|X\|^2 .
$$
These formulas follow from the same change of variables as (4S.2). The following estimates in the $X$ variables hold also with a small fixed enlargement of their box. For any fixed $m$ there are uniform bounds
$$
 \|\nabla_X R_\alpha\|_\infty\le Ca,\qquad
 |\partial_{X_i}\partial_{X_l}R_\alpha|
             \le C_m a (1+\operatorname{dist}_n(i,l))^{-m},    \tag{4U.4}
$$
with cyclic distance. In particular (4S.5) follows for both priors by the same argument as in S3.

Here are details of the off-diagonal estimate. All convolution majorants can be formed on $\mathbb Z$ and summed over translates by $n$. By Section 1 and (C4) their moments of every fixed order are bounded. Each $X_i$ derivative of $Z_j$ is majorized by $a$ times such a kernel from $i$ to $j$. Each second derivative has a sum over a joining site, with one kernel from that site to each of $i,l,j$, times $C a$. Indeed this follows by solving the twice differentiated fixed point equation, allowing an identity kernel for the direct increments of $A/a$. The kernel along the output includes the inverse $F_c^{-1}$ and a differentiated convolution series bounded by (1.4). The same argument for $(F_c)_{jk}$ uses a convolution from $k$ to $j$ and derivatives of powers at $k$. Thus a first derivative links $i$ to $k$ and a second derivative links $i,l$ to $k$ directly or through a joining site. Their factors are at most $C a,C a^2$ respectively by the scaled increments as in S2. These statements with nonnegative common majorants follow by using $5a/2$ replaced by a slightly larger multiple of $a$ in the factorial series, reducing $a$ if necessary. In the differentiated traces of $\log\det F_c$ insert the convolution majorant of $F_c^{-1}$ between the differentiated factors. Each resulting product has a connected path of such kernels between $i$ and $l$. The same is true upon differentiating $\|Z\|^2$ twice. In each product keep a tree containing that path, bound any extra kernels by their suprema, sum the branches by their masses and the path by convolution. This gives (4U.4), including after periodization.

For any conditioned subcube of free $X$ with standard intervals or common enlargement by $u\le\epsilon^6$ at both ends, one has for its normalized law
$$
     \operatorname{var} f\le C \operatorname{Lip}(f)^2,\qquad
          \operatorname{Cov}(X)=\sigma_\alpha^2 I
                                      +O_{\rm op}(a+u).       \tag{4U.5}
$$
Here and below only the free entries appear in this covariance. The constants are independent of the values of all fixed coordinates even in the fixed enlarged box. For $\alpha=1$ use (4S.4) on that cube as in S2. For $\alpha=0$ write each coordinate as a smooth monotone map of a truncated standard normal on $[-1/2,1/2]$ to the uniform law on its interval. This is the affine rescaling of the normal distribution function restricted to this domain. It has bounded first and second derivatives. The transformed potential is $\sum z_i^2/2+R_0(X(z))$ up to a constant. By (4U.4) and the chain rule its Hessian is at least $I/2$ for sufficiently small $a$. Apply (4S.4) and use the bounded Lipschitz constant of the diagonal map. For either prior the covariance follows by the integration by parts in S4. With $r=1/2+u$ use $h(x)=(r^2-x^2)/2$ when $\alpha=0$, and $h(x)=1-e^{(x^2-r^2)/2}$ when $\alpha=1$. Their base expectations differ from $\sigma_\alpha^2$ by $O(u)$, and single-coordinate conditional log ratios against the base have oscillation $O(a)$. The covariance involving $h(X_i)\partial_iR_\alpha$ has operator norm $O(a)$ by (4U.4) and the first inequality in (4U.5).

Two further consequences will be useful. Enlarging intervals by amounts $u_i\ge0$ within the fixed enlarged box increases the normalization integral by a factor at most $\exp(C\sum_i u_i)$ by the bounded log derivative, one coordinate at a time. Also, if the free sites consist of groups $J_h$, their density can be compared from above with a product of group densities, each obtained by freezing all other free groups at zero. The comparison factor is at most
$$
         \exp\left(C\sum_{h<k}\ \sum_{i\in J_h,l\in J_k}
                 \sup|\partial_i\partial_l R_\alpha|\right).  \tag{4U.6}
$$
Telescope the changes from the all-zero reference one group at a time and compare each change to the one with all other groups zero, by integration of the mixed derivatives. This bounds the discrepancy in the log density up to a constant independent of the variables. Normalize the densities, at most doubling the bound.

## U2. Removing dependence between the active parts of blocks

Use the real transformed cells $P_j$ of T1. Their construction uses (4S.1) also for finite periods. All estimates of T1, including (4T.2), apply uniformly to the finite periods and enlarged inputs with periodized majorants. At fixed $Y$ the first and second $X$ derivatives of $(P_j-R(p))/\epsilon$ have the rapid locality of A1. The added term in the gauge has zero $X$ derivatives, and (4S.1) uses the identical implicit derivatives. In particular the sum of the absolute first derivatives and the corresponding second derivative sum are bounded, with tails decreasing faster than any inverse power of the distance to a far differentiating coordinate.

Put $L=\lceil\epsilon^{-2/3}\rceil$ and $D=\lceil\epsilon^{-1/3}\rceil$. For $N\ge L$ partition the word into blocks of lengths $L_i\in[L,2L]$. Freeze the first and last $D$ sites in each block and all sites outside the word, using their conditional values. The remaining sites in each block are called active. For the **comparison product** compute each block separately, replacing all active coordinates outside that block by zero in its computation. All frozen coordinates and all $Y$ are left in place. Integrate active sites of each block independently with the corresponding group density of U1 with common enlargement $u=\epsilon^6$. The claim is that for any fixed input angle and any $0<s\le1$, the conditional expectation of the weight
$$
            \|P_{N-1}\cdots P_0 v(t)\|^{-s},\qquad
                 v(t)=(\cos t,\sin t)^T,
$$
is at most $e^{C N\epsilon^6}$ times that of the comparison product. This is a **multiplicative** estimate at arbitrary lengths.

We verify the comparison by the angular change of variables (D5)–(D7). In each block use $x_i$ equal to the first active $X$ and the other active $X$ minus that first one as the remaining coordinates. Increasing $x_i$ at fixed differences increases all active $A$ in that block at speed $a$. The diagonal estimate (D5) holds with scale $a\epsilon L$. Indeed (4T.2) gives the leading quadratic form $2 e e^T$, whose sum on the rotating real vectors of a block differs from $L_i$ by $O(1/p+\epsilon L^2)$ on unit input. To see this, each partial transfer differs from its rotation by $O(\epsilon L)$ and the sum of the doubled phases costs $O(1/p)$. The errors divided by $L$ vanish since $pL\to\infty$ and $\epsilon L\to0$. The derivative errors cost $O(a+o(1))$ in relative units by (4T.2). Omitting the $2D$ frozen sites in the block costs $O(D/L)$ in those units. Off-diagonal derivative sums and changes from comparison are smaller than every power of $\epsilon$ since other active sites are at distance at least $D$ from the block. This last assertion holds also for the **sum norm** of differences of the derivative rows at fixed angles and inputs, using the second derivative locality and the product rule with bounded partial products, which costs at most a polynomial in $L$. The log stretches have the same difference bound. All these estimates are uniform in the number of blocks. The cyclic distance to indices in the tested word agrees with ordinary distance for $n>4N$.

For specificity apply the substitution to all block exit angles simultaneously. At fixed remaining differences, its Jacobian is the determinant of the angular equations differentiated in $x$ at fixed angles, in absolute value, by triangularity of their angular derivative. The map is one-to-one by the small lift errors and strict row dominance as in D3. Interpolate the lifted equations to the comparison ones. Row dominance persists, hence the inverse has maximum row sum $O((a\epsilon L)^{-1})$. At fixed angles and differences the implicit solutions move by less than every power of $\epsilon$, so exist up to the comparison system in the enlarged intervals. The sum of changes in Jacobian entries per row stays smaller than every power by the polynomial bound on the second derivatives and the uniform displacement. Formula (D7) bounds the determinant ratio and the stretch-weight ratio by $\exp(C N\epsilon^6)$. Changes in the input density due to these shifts satisfy the same bound by (4U.4). Finally the cost of enlargement and (4U.6) is at most $\exp(C N\epsilon^6)$ since distinct active groups are separated by $2D$ and the mixed derivatives have summable rapid tails. Integrating the nonnegative weight over the enlarged image gives the claimed comparison, adjusting $C$.

## U3. Conditional covariance of a single block

Let $M$ be any one of the independent comparison block matrices, of length $l\in[L,2L]$, with $m=l-2D$ active sites. Number the sites from zero within it. All expectations in this subsection refer just to its own active variables. Use
$$
       M_0=\frac{\mathbb E M}{\sqrt{\det \mathbb E M}},
       \qquad U=M_0^{-1} M=c I_2+H,\qquad \operatorname{tr} H=0 .
$$
This is defined since $M=R(pl)+O(\epsilon L)$ uniformly. We have $\mathbb E H=0$, $\|H\|\le C\epsilon L$, and $c=\sqrt{1-\det H}>0$. Use coordinates
$$
 H=\begin{pmatrix}x&y+z\\y-z&-x\end{pmatrix}.
$$
Then with $\tau^2=a^2\epsilon^2 m\sigma_*^2$ the conditional covariance is
$$
             \mathbb E (x,y,z)^T(x,y,z)
           =\tau^2\left[\operatorname{diag}(1/2,1/2,1)
                                            +O(a)+o(1)\right] . \tag{4U.7}
$$
The error constants on $a$ are independent of $a,b$ at the first stage of the choices. The $o(1)$ is uniform as in (4U.1).

Indeed the derivative of $M$ at site index $i$ of the active **inputs**, left multiplied by $M^{-1}$, is the sum of the matrices $P_j^{-1}\partial_{X_i}P_j$ conjugated by the preceding partial products from the start of the block. By (4T.2),
$$
       \partial_{X_i}H
        = a\epsilon\big[R(-pi)L_*R(pi)+O(a)+o(1)\big] .        \tag{4U.8}
$$
Here $pi$ denotes $p$ times the integer index $i$. In fact $P_j^T J=J P_j^{-1}$ and $\partial_{X_i}=a\partial_{A_i}$. The sum over $j$ of the error majorant in (4T.2) is bounded. The partial products can be replaced by rotations at cost $O(\epsilon L)$ in the brackets. Left multiplication by $M_0^{-1}$ in place of $M^{-1}$ similarly costs $O(\epsilon L)$, and taking the traceless part preserves the leading derivative. Consequently after subtraction of the linear function in the inputs given by the leading derivatives, each entry of the remainder has Lipschitz constant at most $C a\epsilon\sqrt m (O(a)+o(1))$. Apply (4U.5) and Cauchy–Schwarz to its centered part. Thus one can compute the covariance up to error $\tau^2(O(a)+o(1))$ by using only the linear derivatives, with covariance of the inputs replaced by $\sigma_*^2 I$ by (4U.5). The coordinates of $R(-pi)L_*R(pi)$ consist of a rotating unit vector in $(x,y)$ at angle increment of magnitude $2p$, and $z=-1$, by (4T.1). Their averaged outer products over the consecutive active sites give the diagonal matrix in (4U.7) to error $O(1/(mp))$, from the two geometric sums with frequencies $2p,4p$. This tends to zero. This argument allows a completely nonstationary sequence of conditional mean matrices $M_0$.

## U4. From the covariance to a norm contraction

For a unimodular $B$ define the positive operator on the projective circle
$$
    (\mathcal A_s(B)f)(t)=\|Bv(t)\|^{-s} f(\arg Bv(t)).
$$
It is an isometry on $L^{2/s}(dt/\pi)$ by the angular Jacobian $\|Bv(t)\|^{-2}$. Also $\mathcal A_s(B_2B_1)=\mathcal A_s(B_1)\mathcal A_s(B_2)$, and its integral adjoint is $\mathcal A_{2-s}(B^{-1})$. The independence in the comparison product lets us multiply expected operators in order. The norm of $\mathbb E\mathcal A_s(M)$ equals that of $\mathbb E\mathcal A_s(U)$ by the isometry for $M_0$. We bound the latter using only row and column integrals.

For each unit real $v$, and $0\le h\le2$,
$$
  \mathbb E\|U^{\pm1}v\|^{-h}
       =1-\frac{h(2-h)}4 \tau^2
                        + h\,\tau^2(O(a)+o(1)).                \tag{4U.9}
$$
For the signs use $U^{\pm1}=c I_2\pm H$. The squared norm is
$$
   1\pm2 v^T H v + x^2+y^2-z^2+\|Hv\|^2 + O(\|H\|^3).
$$
The linear term has mean zero. To the precision $\tau^2(O(a)+o(1))$ the mean of $x^2+y^2-z^2$ is zero, of $\|Hv\|^2$ is $2\tau^2$, and of $(v^T H v)^2$ is $\tau^2/2$ by (4U.7). Also $\mathbb E\|H\|^3\le C\epsilon L\,\mathbb E\|H\|^2=o(\tau^2)$. Taylor expansion of the power $-h/2$ proves the formula, including the factor $h$ in the error by bounded derivatives.

For a positive integral operator $A$ of this form and $r=2/s$, Hölder applied to the positive kernel and then integration give
$$
       \|A\|_{r\to r}\le
        \|A1\|_\infty^{1-1/r}\,\|A^*1\|_\infty^{1/r}.
$$
Use (4U.9) with $h=s$ on the first factor and $h=2-s$ on the second. Since $1/r=s/2$, even the error from the second factor has a prefactor $s$ after taking logs. Thus
$$
 \log\|\mathbb E\mathcal A_s(M)\|_{r\to r}
      \le -s\,a^2\epsilon^2 m
                    \left[\frac{2-s}{4}\sigma_*^2-C_0 a-o(1)\right].
                                                               \tag{4U.10}
$$
In particular, arbitrary deterministic stretching by $M_0$ costs nothing in this estimate.

Take the constant one at the last output and integrate against unit angular probability at the first input. The resulting integral for the independent comparison is bounded by the product of (4U.10) in exponential form. Uniformity in the frozen data is essential. The active lengths sum to $N(1-O(D/L))$ and the comparison cost of U2 is $\exp(CN\epsilon^6)$, absorbed in $o_\epsilon(1)$ of (4U.1) at fixed $s,a$. The normalized angular integral of the inverse $s$-power stretch dominates the inverse $s$-power norm for every realization. We have therefore proved, for $N\ge L$, uniformly also for the finite conditional laws with $Y$ and all exterior $X$ fixed,
$$
      \mathbb E\|P_{N-1}\cdots P_0\|^{-s}\le e^{-N r_s}.         \tag{4U.11}
$$
The proof gives the **same** estimate for the expected angular integral itself. For smaller $N$ one can insert a bounded prefactor by the isometry or the inverse norm bound. The expectation estimate persists in every weak limit by continuity for each fixed $N$. Converting to equal leads by (3.2), the bounded gauge at the ends, the fixed derivative scaling and partial cells gives (4U.2). The proof uses no interchange of a small-contrast limit with the infinite-length exponent.

As one check on the coefficient, for the biased chart the lower constant in (4U.3) agrees to $O(a)$ with the upper and lower tested coefficients from (4S.6), both for weak strength and for fixed layers at small frequency. In the flat case (4F.2) also applies. For compactly supported nonnegative frequency tests away from zero the inequality (4U.3) and (4F.2) imply in measure
$$
         \mathcal P_{F_b^2}(dq)\ \ge\
                    4a^2(\sigma_0^2-O(a))\,dq,\qquad 0<q<q_0 .
$$
Indeed first use $s$ fixed in (4U.2), integrate the uniform bound, divide by the fourth power of the strength, pass to the weak-strength limit and then send $s$ to zero. The gap includes zero for the centered comb by S1, independent of ergodicity. This last inequality alone does not exclude singular excess spectral weight.

**Numerical.** [check_contraction.py](../scripts/check_contraction.py) and [its output](../data/check_contraction.txt) check the flat position prior, the conditional comparison, the frozen block angular substitution, the rotating frame covariance, isometry and two-sided moment bounds. The moment test simulates the leading traceless perturbation and enforces determinant one. It does not assume the true transfer is given by truncating its series.
