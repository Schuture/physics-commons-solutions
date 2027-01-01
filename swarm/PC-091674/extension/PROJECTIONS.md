# A hidden timing law at every rank and a direct receiver

**Theorem 18. Proved.** The order of the relevant timing moment can itself depend on the apparatus. We give the entire rank curve for the mixing model of [TIMING](TIMING.md) and a second, simpler attaining construction for [TRADEOFF](TRADEOFF.md). This construction improves the upper remainder to $O(m)$ in the log. It controls the sum of the absolute readout weights, needed for downstream detector errors in [PASSIVE](PASSIVE.md).

## 1. Timing moments with a measurement constraint

Use the interval or disk. Write $a=\Delta/m$, $L_0=\log(1/a)$, $L=m L_0$, $l=\lfloor m/2\rfloor$. Use the rank-$r$ cone of C4, including classical coordination across the independent pairs and erasure at arbitrary efficiency $\eta$. Set $s=\min(l,r-1)$. In the C3 experiment let $p$ be the independent fraction of tilt variance, freshly drawn, hidden, with an arbitrary known distribution on $[0,1]$. The two Gaussian tilts conditionally have common part of variance $(1-p)\sigma^2$ and independent parts of variance $p\sigma^2$ per coordinate. Put
$$
 W=\sigma/\sqrt m,\quad w_1=\max(a,W),\quad F_1=w_1^{2l},\qquad
 F_{[r]}=w_1^{2(l-s)} \max(a^{2s},W^{2s}\mathbb E p^s).             \tag{J1}
$$
At $s=0$ use $F_{[1]}=F_1$. Then
$$
 \boxed{\displaystyle
   \log n_{[r]}=2L-\log\big(\eta/F_1+\eta^2/F_{[r]}\big)+o(L).}      \tag{J2}
$$
The upper bound holds with $+Cm$ in place of $o(L)$. With $s=l$ both sides hold to $O(m)$ by C3. The upper bound with $+Cm$ holds also for C1 with the corresponding $F_{[r]}=w_1^{2(l-s)}w_2^{2s}$ in C6.

For example let $\Delta,\sigma,\eta$ be fixed positive, $s/m\to\alpha\in[0,1/2]$, and let the mean fraction be $f$. When $p=f$ always, $f=1/m$, the coefficient of $L$ is $3/2-\alpha$. For an accidental match, $p=1$ with probability $f$ and $0$ otherwise, $f=1/m$ leaves the coefficient at $3/2$. For accidents at $f=e^{-\lambda L+o(L)}$, $\lambda\ge0$, it is $3/2-\min(\alpha,\lambda)$. These comparisons hold with identical marginal states and pair covariance at matched $f$.

## 2. Lower bound for the mixture

Use the hard alternatives in A1 §3. We can assume $1\le s<l$ and $W>a$ by C3. Put $\delta=a/W$, $R=mW$. The one-member information term is the marginal bound of C3. For both survivors, we need the squared difference inequality on every rank-$r$ test $E=|v\rangle\langle v|$,
$$
    |\operatorname{tr}(S_+-S_-)E|^2
      \le \operatorname{tr}(S_- E)\operatorname{tr}(\mathcal W E),
   \qquad
    \operatorname{tr}\mathcal W\le
                e^{o(L)}a^{2m}/F_{[r]} .                         \tag{J3}
$$
Here $S_\pm$ are the true mixtures and $\mathcal W$ is positive trace class and independent of $E$. As in C6 §4, it suffices to establish this for each fixed $0<\gamma<1/20$ with $e^{C\gamma L+o_\gamma(L)}$ in place of $e^{o(L)}$, with $C$ absolute.

The bound with $F_1\delta^{2s}$ in place of $F_{[r]}$ follows by revealing $p$ and applying C6 §4 to each conditional experiment. Indeed the dominant radius there is comparable to $R$ and the residual radius is at least $\Delta$, so the price is within $e^{Cm}$ of the required inequality or better. When that proof uses an unrestricted bound, the needed positive witness comes from the independent two-photon factorization in C3 §2 and $4YY^*$ there, transported through any restored motion. Averaging the witnesses works by Cauchy–Schwarz.

For the second term, use the two-point mixture decomposition of C3 §2 with $p^s$ in place of $p^l$. Each subexperiment has the same $\mathbb E p^s$. We may prove (J3) separately on these subexperiments and average, or condition on the decomposition index. Let $p_L\le p_H$ be the two support points, with probability $f$ at $p_H$. The term $\mathbb E p^s$ is at most $p_L^s+f p_H^s$. For $F_1 p_L^s$ the preceding conditional argument applies since the residual radius is at least $R\sqrt{p_L}$. It remains to obtain (J3) with $F_1 f p_H^s$, when positive and larger than the baseline $F_1\delta^{2s}$.

Set $b=\sqrt{p_H}>\delta$ and $\rho=e^{-\gamma L_0}$. If $b>\rho$ then $p_H^l\ge e^{-\gamma L}p_H^s$. The unrestricted two-point bound (T2) of C3, including the witness as above, suffices. Take $b\le\rho$ for what follows.

### A small weight can supply the entire negative box

In mean and half-difference coordinates $(z_c,z_d)$ the actual tilts, conditional on either branch, have independent Gaussian laws of variances $\sigma^2(1-p/2)$ and $\sigma^2 p/2$. Multiply each variance by $2/3$ to form a center law $P_*$ in that branch. A point mass stays a point mass. For the true branch law $P$, $g=dP/dP_*$ satisfies $\int g^2\,dP_*\le C$ by the Gaussian density formula, since $2/3>1/2$.

For either center law, putting $z_1=z_c+z_d$, $z_2=z_c-z_d$, consider the perturbed centers
$$
       z_1+R(Y+bY_1),\qquad z_2+R(Y+bY_2)
$$
with independent uniform vectors on a small fixed centered box. Their joint law is bounded above by $e^{Cm}$ times the **high** branch tilt law. Indeed in the two coordinates each new center variance is at most $4/5$ of the corresponding high variance for large $m$, using $p_H\le\rho^2$. An added displacement is at most $C\sqrt m$ times the corresponding high standard deviation. To see uniform density domination even near zero center variance, on a fixed large box in these standardized variables of radius $C'\sqrt m$ the convolved density is bounded by a constant by the independent boxes $Y_1,Y_2$ in the difference and $Y$ in the mean. Outside, use the Gaussian tail for the center. More explicitly the added displacement has joint density bounded by $C$ in these variables, by conditioning on $Y_2$ and the triangular Jacobian of $(Y,Y_1)$. It is supported in a ball of radius $C\sqrt m$. At a standardized point $x\ne0$ the convolution is bounded by
$$
 C\Pr\{(x/|x|)\cdot {\rm center}\ge |x|-C\sqrt m\}
 \le C\exp\{- (|x|-C\sqrt m)_+^2/(2\cdot 4/5)\}
 \le e^{C'm}e^{-|x|^2/2}.
$$
This proves the assertion for all branches, including $p_L=0$.

### Apply the diagonal estimate

In C6 §4 center $T$ at $(z_1,z_2)$, and use $R$ for $R_1$, $W$ for $w_1$ and the present $b,\delta,\rho$. Take $P_0$ to be the rms of $T$ on the arguments
$$
       Y+bY_1+\delta U,\qquad Y+bY_2+\delta V
$$
with $U,V$ drawn independently from the negative object. The just-proved domination gives $\int P_0^2\,dP_*\le e^{Cm}\operatorname{tr}(S_- E)/f$. This is the only place where the box measure is compared with the negative outcome. Equations (I11)–(I13) of C6 are pointwise at any centers with these arguments. In particular $b\ge\delta$, $b\le\rho$ and $b\ge a$ give
$$
 |d(z_1,z_2)|\le e^{C\gamma L+o_\gamma(L)}
        a^m W^{-l} b^{-s}
        \langle v,(L_{z_1}\otimes L_{z_2})v\rangle^{1/2} P_0 ,
$$
where $d$ is the unaveraged contrast. Integrating with $g\,dP_*$ and using Cauchy–Schwarz proves (J3) with denominator $F_1 f p_H^s$ for the contrast of **each** branch against the same full negative probability. The positive witness is proportional to $\int g^2(L_{z_1}\otimes L_{z_2})\,dP_*$, of bounded trace before multiplication. Average the two witnesses using convexity of the square. The largest of the three denominators suffices, with a factor two for the last two terms. This proves (J3).

As usual use $2S_+-S_-+\mathcal W$ to majorize the positive probability squared divided by the negative probability. Multiply on the generating tests before extending to the closed cone, use the one-member witness on each singleton, then sum and average the erasure flags. The divergence and testing argument after (I13) proves the lower bound of (J2).


## 3. A direct projection method in both experiments

The construction works for both C1 and C3. Define
$$
          v=F_{[r]}^{1/(2l)},\qquad a\le v\le w_1\le1 .
$$
We can use a single member of each pair if $s=0$ or $v\ge e^{-S_0}$ for a sufficiently large fixed $S_0$. The single-member bound is then within $e^{Cm}$ of the asserted budget. Take $s\ge1$ and $v<e^{-S_0}$. The letter $v$ now denotes a scale, not a test vector.

Write $x_i=\Delta U_i$ for the two source positions, $x=x_1-x_2$, $y=x_1+x_2$, and $Z_i$ for the total true displacements. Keep the notation $F,D,H$ for the three transforms of C1 §3. In particular
$$
 D(z)=\mathbb E e^{z\theta\cdot x/\Delta},\qquad
 \Delta H(z)=\mathbb E(\theta\cdot y)e^{z\theta\cdot x/\Delta}.
$$
Use $T=\Delta/\sqrt v$, $b=T/m$, $\theta$ from the direction grid of C1, and put
$$
 t=\lfloor Bm/L_0\rfloor,\quad J=2l+2t,\quad
 H_0=\lfloor A m/\log(1/v)\rfloor,\quad D_0=J+H_0 .
$$
$A$ is chosen large as in C3 §3, then $S_0$ large enough and finally $B$ large to control bias. For large $m$, $D_0\le1.2m$, and the constants in the bias estimates will be independent of $B$.

For each even $j\le J$ we will estimate the two coefficients
$$
       \frac{(\theta\cdot x)^j}{j!v^{j/2}},\qquad
       (\theta\cdot y)\frac{(\theta\cdot x)^j}{j!v^{j/2}}.          \tag{J4}
$$
Their means over the source are the coefficients at $(z/T)^j$. We obtain, per target, a polynomial number of normalized projectors of rank at most $s+1$, with scalar weights $c_i$ and true probabilities $P_i$ on both surviving photons, conditional on the two pupil restrictions in C2. The weighted means have uniform point bias $\le e^{Cm}v^{-l-t}a^{J+2}$, and
$$
   \sum_i |c_i|\sqrt{P_i}\le e^{C_Bm},\qquad
   \sum_i |c_i|\le e^{Cm}v^{-l-t}\le e^{C_Bm}v^{-l}.              \tag{J5}
$$
The distinction between a projector's Schmidt rank and its ordinary operator rank is understood throughout. Each projector is onto a **single vector**.

### The moments needed

Let $X=Z_1-Z_2$, $M=|x_1+Z_1|+|x_2+Z_2|$, $D_x=|x+X|$. For $0\le u\le s$ and nonnegative integer $i$ with $i+u\le 2m$,
$$
   \left(\mathbb E D_x^{2u} M^{2i}\right)^{1/2}
           \le (C m)^{u+i} w_1^i v_u^u .                          \tag{J6}
$$
Use $v_u=w_2$ for C1. For C3 take $v_u=\max(a,W(\mathbb E p^u)^{1/(2u)})$ for $u>0$ and use $v_0^0=1$. In C1 apply Cauchy–Schwarz and the moment bounds of C6 §5. In C3 first condition on $p$. The difference has root scale at most $Cm\max(a,W\sqrt p)$ and the total at most $Cm w_1$ at the needed orders. Apply Cauchy–Schwarz conditionally and then integrate. In particular $v_s^s w_1^{l-s}=v^l$ and $v_u\le v_s\le v$ for $1\le u\le s$.

For $0\le j\le12m$ we also have
$$
                     \mathbb E|X|^j\le (C m)^j v^{\min(j,2l)} .   \tag{J7}
$$
For C1 use $w_2\le v$. For C3 the $v$ of C3 §3 is at most the present $v$, because $W^{2l}\mathbb E p^l\le w_1^{2(l-s)}W^{2s}\mathbb E p^s$ and $a^{2l}\le F_{[r]}$. This gives (J7) by (T3).

### Polynomial and base kernel

For the difference variable use the shorter rectangular solve of C3 §3 with scale $v$ and the moments (J7). To verify it also at a small fixed $v$, let $S=\log(1/v)\ge S_0$. Beyond $H_0$ and through $D_0$ the scaled moment multiplier terms are bounded by
$$
            (C e m/h)^h v^{h/4}\le e^{-Sh/8}
$$
at degree $h$, using $2l-h/2\ge h/4$ when $h>2l$ and $m/h<S/A$. Thus $2e^{-Am/8}$ suffices for the tail. The product bound (M3) has constant independent of $S_0,A,B$ under $D_0\le1.2m$, giving the same choices as there. This supplies an even polynomial $Q$ of degree $\le D_0$ whose average at $\theta\cdot(x+X)$ matches the first expression in (J4) through degree $J+1$, with
$$
     m^{2h}|[z^{2h}]Q|\le e^{Cm}v^{-h}.                            \tag{J8}
$$
Evenness supplies the last degree. Multiplication by $\theta\cdot y$ is handled below.

Use C2 §1, restricting the two pupils separately to radius $\lambda=1/4$. On the rescaled pupils synthesize two base kernels matching $1$ and $\theta\cdot y$ through degree $12m$ **after averaging a common baseline shift**. That shift is $Z$ for C1, and a common $N(0,\sigma^2 I)$ for C3. The real weighted Gram construction there gives the cutoff $g$ and coefficient sum $e^{Cm}$. By local complex polarization of each dyad before differentiation, each kernel is a real linear combination of projectors on products $f(t_1)k(t_2)$ of unnormalized functions with the C2 cutoffs. More precisely polarize separately on each rail into four signed or complex terms per dyad, then take the real part of coefficients in the Hermitian equality. Norms and monomial coefficient sums of the factors are at most $e^{Cm}$. The number of such projectors is polynomial in $m$ at fixed dimension.

For a term $[z^{2h}]Q$ multiply the response of the base kernel, before any averaging, by
$$
                      (p_1-p_2)^{2h},\qquad
             p_i=\theta\cdot(x_i+Z_i).
$$
This needs rank at most $s+1$ regardless of $h$, with the following careful choice of polynomial squares.


### Retaining rank without losing a power

Set $u=\min(h,s)$, $N=h-u$. Keep $(p_1-p_2)^{2u}$ and expand $(p_1-p_2)^{2N}$ by the binomial theorem. Every even-even monomial is a square. For an odd-odd term use
$$
 p_1^{2i+1}p_2^{2(N-i-1)+1}
 =p_1^{2i}p_2^{2(N-i-1)}
       \frac{(p_1+u p_2)^2-p_1^2-u^2p_2^2}{2u} .                 \tag{J9}
$$
Here $N>0$ ensures $u\ge1$. After including the retained factor, this represents the prescribed polynomial as a signed sum of squares $B(p_1,p_2)^2$, with total absolute scalar weights at most $e^{Cm}$. Each $B$ contains $(p_1-p_2)^u$, has degree $h$, and has at most $u+1$ nonzero monomials. Indeed in $(p_1-p_2)^u(p_1+u p_2)$ the coefficient of $p_1^u p_2$ is zero. All coefficients of $B$ are at most $e^{Cm}$.

Apply $B(\theta\cdot\nabla_{t_1},\theta\cdot\nabla_{t_2})/m^h$ to each product vector just constructed. It still has norm $\le e^{Cm}$ by the polynomial degree bounds, and has Schmidt rank at most $u+1$ by counting the monomials. Its amplitude on a plane-wave pair gains exactly the factor $B(p_1,p_2)(\pm i\lambda/m)^h$ by integration by parts, with sign depending on the inner-product convention. The cutoff kills every boundary term. Thus one measures the required square, multiplying its scalar weight by $(m/\lambda)^{2h}$. The rms of this vector's unnormalized amplitude is at most
$$
    e^{Cm} v_u^u w_1^{h-u}\le e^{Cm} v^{\min(h,l)}                \tag{J10}
$$
by (J6), since $|B|\le e^{Cm} D_x^u M^{h-u}$. For $h\le s$ use $v_u\le v$. For $s<h\le l$ use $v_s^s w_1^{h-s}=v^l w_1^{h-l}\le v^h$, and for $h>l$ use $w_1\le1$.

Upon normalizing a vector its squared norm enters the scalar weight. One factor of the norm cancels in the root probability, so that (J8) and (J10) give the first estimate of (J5), as $h-l\le t+H_0/2$ and $v^{-H_0/2}\le e^{Am/2}$. Norms alone and (J8) give the second. These bounds are uniform even at near-cancellation of a vector. Zero vectors are simply dropped. With $h=0$ the same argument applies without a derivative.

### Restoring the target mean

The whole kernel just constructed, before averaging over motion, has Hilbert–Schmidt norm at most $e^{Cm}v^{-l-t}$ by (J5). Its response averaged over baseline motion agrees through degree $12m$ with $Q(\theta\cdot x)$ or $Q(\theta\cdot x)\theta\cdot y$, since the polynomial factors depend on the difference alone. This is a statement about the sum of tests. Their individual probabilities were bounded for the **actual** motion.

For C1 now average over residual shifts $G_1,G_2$. The extra sum shift has zero conditional mean given $X$ by negation and exchange, so the two averaged polynomials match (J4) through $J+1$. For C3 use the imaginary-displacement identity of C3 §3 **on the baseline-averaged response**. Conditionally on $p$ translate the difference by $X$ and the sum by $iY'$ with $Y'$ independent of $X$ and both distributed as $N(0,2p\sigma^2 I)$. This gives the true averaged response. On each pair of real difference and sum frequencies $(\xi,\nu)$ it changes the baseline multiplier to
$$
  e^{-2\sigma^2|\nu|^2}\,
  e^{-p\sigma^2|\xi|^2+p\sigma^2|\nu|^2} ,
$$
precisely the true conditional characteristic function. This identity uses analytic continuation of the response, with the arguments in both exponential factors continued, and no physical complex displacement. Fubini holds by bounded frequencies and Gaussian exponential moments. The same two polynomials after this operation still match (J4) through $J+1$ by conditional centering.

In both experiments the actual derivative errors through $J+1$ are at most $e^{Cm}v^{l-t}$. For derivative order $i\le J+1$ take the line remainder of order $12m-i$ on the additional displacements, as in (M9). The polynomial has degree below $12m$. In C1 the moments divided by the factorial cost at most $e^{Cm}w_2^{12m-i}\le e^{Cm}v^{2l}$. In C3 the expectation of $(|X|+|Y'|)^{12m-i} e^{C|Y'|}/(12m-i)!$ costs at most $e^{Cm}v^{2l}$ by conditional Cauchy–Schwarz and (J7)'s argument, since $12m-i>2l$. Multiplying by the kernel norm and derivative frequency factors proves the error assertion.

Correct the derivatives through $J+1$ by C2's weighted Gram solve on the two pupils, now with the true characteristic multiplier. It is bounded below by a positive constant by the same second moment estimate for C1, and directly by the covariance bound for each branch of C3. Local polarization yields product projectors with coefficient sum at most $e^{Cm}v^{l-t}$, consistent with (J5). The response after correction has the desired point error by Taylor remainder at the object positions, bounded by $e^{Cm}v^{-l-t}a^{J+2}$. This completes (J4)–(J5).

## 4. Risk and readout

Every normalized projector used above can be included in a measurement of the allowed rank. In its two finite Schmidt support spaces, use their product basis off the matched indices and complete a basis in the span of the matched products. The latter span contains the projector vector and every vector there has rank at most $s+1$. Product-basis outcomes on the other subspaces complete the measurement. The pupil restriction has fixed probability $\lambda^{2d}$, and both photons survive with probability $\eta^2$. Charge failures and divide the success indicator by those factors. Split the budget among the polynomial number of settings and directions. By (J5) the observation errors for the two transform polynomials on $|z|\le4T$ obey exactly (T5) with $v,t$ replacing $w,r$.

The fit and parity proof after (T5) use only $a\le v\le1$, evenness of $D,H$, and $T=\Delta/\sqrt v$. The errors just bounded are amplified by at most $e^{Cm}a^{-m}v^l$, by (P10). Truncation of the true transforms contributes at most $e^{Cm}(1+T)b^{J+2-m}$ to root risk by keeping the two tails separate when $m$ is odd. Point bias contributes at most $e^{Cm}a^{t+1}$. Both vanish for a sufficiently large fixed $B$, since $(t+1)L_0>Bm$ and $b\le\sqrt a$. This proves the upper bounds with $+Cm$ in §1.

In particular, if each projection is instead read with the same corrected mean and variance bounded by $e^{Cm}(P_i+D_*)/\eta^2$ per attempted pair, then (J5) makes
$$
      e^{C'm}a^{-2m}(F_{[r]}+D_*)/\eta^2                          \tag{J11}
$$
sufficient, including all losses and without a bias change. This conclusion uses only a variance upper bound on the corrected observations and independent repetitions at fixed settings.

