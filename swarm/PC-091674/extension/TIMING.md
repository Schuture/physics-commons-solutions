# How often can a pairing error be tolerated?

**Theorem 10. Proved.** In the Gaussian case the pair law extends to an arbitrary mixture of nonnegative correlation coefficients. Two experiments may have identical one-photon states and **the same full covariance of the two tilts** yet require different leading log budgets. Misidentified partners produce a much stronger limitation than a small continuous differential motion. This file uses [PAIRS](PAIRS.md) and [MOTION](MOTION.md), and has no other optical noise beyond independent loss.

## 1. State, costs and comparison

For each independent, tagged pair, draw $p\in[0,1]$ from a known arbitrary probability law. The value for a particular pair is hidden. The two independent source positions are $\Delta U,\Delta V$. Add errors
$$
 Z_1=\sigma(\sqrt{1-p}\,G_0+\sqrt p\,G_1),\qquad
 Z_2=\sigma(\sqrt{1-p}\,G_0+\sqrt p\,G_2),
$$
with independent standard normal vectors in the given dimension, independent of $p,U,V$, $0\le\sigma\le1/4$. For $p\in\{0,1\}$ this means either identical tilts or an accidental pairing of independent tilts. In this model pairs remain independent across time. Losing the true partner of one photon by permuting a finite stream may introduce other correlations, which are not assumed here.

Use the same costs, classes, loss, tolerance and geometries as in Theorem 8. Define
$$
 W=\sigma/\sqrt m,\qquad
 F_1=\max(a,W)^{2l},\qquad
 F_2=\max(a^{2l}, W^{2l}\mathbb E p^l),\qquad
       a=\Delta/m,\quad l=\lfloor m/2\rfloor .
$$
Then **(P1) holds with these $F_1,F_2$**, including the same camera exponent and arbitrary variable $\eta$. This statement is uniform over the mixing law, allowing it to change with $m,\Delta$.

For a deterministic residual fraction $p=f$, $F_2=\max(a^{2l},f^l W^{2l})$. For an accidental pairing with probability $f$, $F_2=\max(a^{2l},f W^{2l})$. These are extremal among the laws with $\mathbb E p=f$ by Jensen's inequality and $p^l\le p$. All those laws have the same Gaussian marginals and cross-covariance $(1-f)\sigma^2 I$. When $W>a$ the two crossover fractions are
$$
 f_{\rm smooth}=(a/W)^2=\Delta^2/(m\sigma^2),\qquad
 f_{\rm accidental}=(a/W)^{2l}.
$$
These are equalities of scales inside $\doteq$, with the logarithmic qualification in THEORY §1. At fixed positive $\Delta,\sigma,\eta$ and $f=1/m$, the quantum coefficients are 1 and $3/2$ respectively, the separable coefficient is $3/2$ for both, and the camera coefficient is 2 for both.

## 2. Lower bounds with a hidden mixing law

As before, using one member of each pair gives the required camera and separable upper bounds. The clean-camera simulation gives the camera lower bound. Use the same hard alternatives in THEORY §3 for all remaining lower bounds.

### Separable converse

We spell out why arbitrary mixing does not spoil the product argument in PAIRS. One may even be given all $p$ values. For each both-detected pair it suffices to have a trace-class $B$ with
$$
 \frac{(\operatorname{tr}S_+ E)^2}{\operatorname{tr}S_- E}
       \le\operatorname{tr}B E,\qquad
 \operatorname{tr}B\le 1+ e^{Cm} a^{2m}/F_1                       \tag{T1}
$$
for all product tests. These inequalities tensorize before extension to the full separable cone and averaging the loss flags, as after (P6). They are preserved under averaging over common local unitaries (average $B$ and use Cauchy–Schwarz). The same is true for partial trace using the identity on a missing factor.

If $p\le1/2$ and the common motion scale exceeds $\Delta$ in radius, first remove the residual, apply (P6) for the remaining common shift, and then restore the residual by local random translations. The remaining variance is at least $\sigma^2/2$, so its scale differs by at most $e^{Cm}$ in $F_1$. Otherwise one can use two independent photons with only the independent part of the noise if $p>1/2$, or clean photons when the removed common radius for $p\le1/2$ would be at most $\Delta$. In each case the independent photon experiment has the desired scale within $e^{Cm}$. Indeed the one-photon factorization (8) in THEORY gives for a one-photon effect $E$
$$
 (\operatorname{tr}(S_+-S_-)E)^2
       \le 4\,\operatorname{tr}(S_- E)\operatorname{tr}(YY^* E),
 \qquad \operatorname{tr} YY^*\le e^{Cm}a^{2m}/F_1 .
$$
So use $2S_+-S_-+4YY^*$ per photon and tensor the bounds as in PAIRS. Restoring the removed shifts gives (T1). All constants are uniform. This proves the separable converse, also when the degrees or weights make the right side close to the clean bound.

### Joint converse

Singletons in a loss flag have the ordinary Gaussian law with scale $F_1$. For the two detections first consider a law on two values $p_L\le p_H$ with probability $f_0$ at the high value. We show that the two-photon states satisfy (8) with squared perturbation cost
$$
 \le e^{Cm} a^{2m}/\max\{a^{2l},W^{2l}p_L^l,W^{2l} f_0 p_H^l\}.    \tag{T2}
$$
For the first two terms we can add the remaining independent and common Gaussian noises as a channel to two independent photons with jitter variance $\sigma^2 p_L$. We give the direct product proof to keep the perturbation in (8) exact.

For **two independent** photons with common variance parameter $p_L$ of the independent part, use the box proof of THEORY §§3–4 in $2d$ real variables on the product pupil, with $\xi=\mu_+^{\otimes2}-\mu_-^{\otimes2}$. The two-copy input contrast annihilates all monomials of total degree below $m$ and has total variation norm at most two. The negative image dominates a product of uniform probabilities on the object balls. Hence its displaced version dominates a centered $2d$-box with mass $e^{-Cm}$ at radius $R=\max(\Delta,\sigma\sqrt{m p_L})$. All constants in (11)–(15) are unaffected except for fixed dimension and the fixed bound $\sqrt2$ on the product pupil and object radii. This proves (8) for that independent product with the first two terms of (T2). A common random-unitary channel transports the columns, integrating over its variables as in MOTION §4.

For the last term of (T2), first strip off a common Gaussian of variance $\sigma^2(1-p_H)$. It can be restored afterwards in both branches. In the high branch the remaining noise is **independent**, of variance $\sigma^2 p_H$ per component. The full negative state therefore dominates a centered product box at $R=\max(\Delta,\sigma\sqrt{m p_H})$ with mass $f_0 e^{-Cm}$. Both branches of the contrast have remaining Gaussian displacements with all moments through order $h$ bounded in root scale by $C\sigma\sqrt{h p_H}$, even with the remaining correlations in the low branch. This is all that (12)–(15) require of the contrast noise. Applying that calculation to the full contrast proves (8) at the cost of the last term whenever it dominates. Ignore the term if $f_0 p_H=0$. This proves (T2) without conditioning on the actual high or low branch in the observation law.

Finally let $q=p^l$, $c=\mathbb E q$. Every law of $q$ is a mixture of laws on at most two points, **each of mean $c$**. Indeed keep any atom at $c$. For the restrictions $\nu_-,\nu_+$ below and above $c$, define $s=\int(c-u)d\nu_-(u)=\int(v-c)d\nu_+(v)$. If positive, use mixing measure $(v-u)d\nu_-(u)d\nu_+(v)/s$ on pairs $(u,v)$, and within the pair probabilities $(v-c)/(v-u),(c-u)/(v-u)$. Integration recovers both restrictions. If $s=0$ the law is a point mass. Transfer back by $p=q^{1/l}$. We may reveal this **mixture index** to the observer. By (T2), each conditional experiment has the desired bound since $c\le p_L^l+f_0 p_H^l$. Apply the product version of (9) given the indices and the loss flags, then average as in PAIRS. Thus no number-of-scales factor is paid for the mixing law, even for superexponentially small $\Delta$.

## 3. Simultaneous attainability

Use the two-pupil transform in PAIRS §3. Write $w=F_2^{1/(2l)}$, $T=\Delta/\sqrt w$, $b=T/m$. In the same notation $x=\Delta(U-V)$, $y=\Delta(U+V)$, with relative and sum errors
$$
 X=Z_1-Z_2,\qquad Y=Z_1+Z_2 .
$$
Conditionally on $p$, they are independent centered Gaussians with per-coordinate variances $2p\sigma^2$ and $(4-2p)\sigma^2$. For $h\le12m$,
$$
 \mathbb E |X|^h\le (C m)^h w^{\min(h,2l)}.                      \tag{T3}
$$
For $h\le2l$ use Jensen on $\mathbb E p^{h/2}$, then for larger $h$ use $p^{h/2}\le p^l$ and $W\le1$. This replacement for the $12m$ moment assumption loses powers past $2l$. We will only use a small excess degree and will avoid paying for the large common error in the sum measurement.

### Shorter rectangular inversion

Write $L_0=\log(1/a)$, $s=\log(1/w)$, and take
$$
 r=\lfloor B m/L_0\rfloor,\qquad J=2l+2r,\qquad
 H_0=\lfloor A m/s\rfloor,\qquad D=J+H_0 .
$$
The positive fixed $A,B$ are chosen below. Since $w\le 1/(4\sqrt m)$ for large $m$, $s\to\infty$ uniformly and $D\le1.2m$ eventually. We estimate (P7) for even $j\le J$, retaining the full factor $w^{-j/2}$. As in PAIR_OPTICS we only need the scalar residual $X_\theta=\theta\cdot X$. Use the rectangular inversion of MOTION §2 with rows through $J$, unknowns through $D$, scaling $1/\sqrt w$ and multiplier coefficients $w^{-h/2}\mathbb E X_\theta^h/h!$. Through $2l$ the absolute values are at most $(C m\sqrt w)^h/h!$. For $2l<h\le D$ they are at most $(C m)^h w^{2l-h/2}/h!$ by (T3). Since $2l-h/2\ge h/4$ on this last range for large $m$, the entire sum beyond $H_0$ is at most $2e^{-A m/8}$, uniformly for large $m$. Indeed $m/h<s/A$ for $h>H_0$ and $(C e s/A)e^{-s/4}\le e^{-s/8}$ eventually. Choose $A$ large enough that this is below half the product lower bound (M3), whose exponential constant uses only $D\le1.2m$. This proves the required right-inverse bound, also if $H_0=0$.

Thus for $j$ even there is an even univariate polynomial $Q$ of degree $\le D$ with
$$
 m^i |[t^i]Q|\le e^{Cm} w^{-i/2}
$$
and with translated mean matching $(\theta\cdot x)^j/(j! w^{j/2})$ through degree $J$ in $\theta\cdot x$. As both polynomials are even this match extends to degree $J+1$. Here and below the norm constants can be chosen independently of $B$ once $m$ is large enough for $D\le1.2m$.

### Keeping common motion out of the variance

Synthesize $Q$ on the relative pupil by the balanced polynomial tests through pupil degree $12m$ as in (P8), with the factor $\lambda=1/4$ of PAIRS. The resulting norm bound is
$$
               e^{Cm} w^{-l-r},                                  \tag{T4}
$$
since $H_0 s\le A m$. For even degree $i$ the rms on that part of the incident wave is bounded by $e^{Cm}w^{\min(i/2,l)}$ before the coefficient factor $w^{-i/2}$ by Taylor and (T3). Thus the summed rms is at most $e^{Cm}w^{-r}$, which is at most $e^{C_Bm}$ since $s\le L_0$. The direction and scaling factors fit into the fixed exponentials.

For the center pupil, synthesize $1$ or $\theta\cdot y$ through degree $12m$ with norm $\le e^{Cm}$ as before, **then multiply its full kernel** by the reciprocal of the characteristic function for the baseline center displacement $N(0,4\sigma^2 I_d)$, in the scaled coordinates $\lambda$. This multiplier is bounded on the pupil. The resulting Hermitian test has bounded Hilbert–Schmidt norm up to $e^{Cm}$, so the full product has the same rms bound. To check the mean, condition on $p$. The true center law times this reciprocal on a frequency $\xi$ gives $\exp(p\sigma^2|\xi|^2)$, exactly evaluation averaged at an imaginary extra displacement $iY'$ with $Y'\sim N(0,2p\sigma^2 I_d)$ independent of $X$ given $p$. The mean here is extended analytically by the kernel exponential of the frequency difference, **without** complex conjugation of the displaced argument. This identity follows from the Gaussian exponential integral. It is an analysis of a real physical observable.

The undivided product test at arguments $(x,y)$ agrees through degree $12m$ with $Q(\theta\cdot x)$ or $Q(\theta\cdot x)\theta\cdot y$. Averaging these polynomials over $(X,iY')$ gives the desired two matches through degree $J+1$. For the response functions, bound the error in each derivative through $J+1$ after that averaging by the Taylor remainder of total order $h=12m-|\beta|$ on the line to $(X,iY')$, with $\beta$ the tested derivative index. In addition to the norm (T4) and $C^{12m}$, the bound uses
$$
 \frac1{h!}\mathbb E (|X|+|Y'|)^h e^{C|Y'|}
      \le e^{Cm} w^{2l}.
$$
Indeed condition on $p$ before applying Cauchy–Schwarz. The exponential moment is uniformly bounded, while the power contributes at most $(C m W)^h p^{h/2}$ before division by $h!$. Use $h>2l$ and (T3)'s argument. This is why a large center motion costs no high moments of its own.

The resulting derivative errors are at most $e^{Cm}w^{l-r}$. Correct them by the same compressed Gram solve for the **true** joint displacement as in PAIRS §3. The joint characteristic multiplier is bounded below since the conditional covariances are uniformly bounded and the frequency domain is compact. The correction norm is at most $e^{Cm}w^{l-r}$, compatible with the rms bound. Taylor expansion at the object arguments now gives point bias at most $e^{Cm} w^{-l-r} a^{J+2}$. The operator with the divided center kernel is compact and can be measured spectrally. Finite approximations in operator norm can be taken as accurate as this last bias bound for each $m,\Delta$.

### Recovery and the parity check

Form the two transform polynomials as in (P9), now through degree $J$. The root mean square observation error including point bias but **before** the transform truncation tail is at most
$$
 e^{C_B m}(n\eta^2)^{-1/2}+ e^{C m}w^{-l-r}a^{J+2}                \tag{T5}
$$
for $D(z)$ and $\Delta H(z)$, on $|z|\le4T$. Here $D(z)$ is the difference transform, distinct from the degree cutoff $D$. The tail for $D(z)$ is at most $e^{Cm} b^{J+2}$ and that for $\Delta H(z)$ at most $e^{Cm}\Delta b^{J+2}$ by evenness. To keep the different tail sizes, fit the **truncated** transform coefficients in the two polynomial sup norms, then add the two tails separately for the true and fitted objects.

If $m$ is even the bound (P10) and the direction grid amplify the errors by at most $e^{Cm}a^{-m}w^l=e^{Cm}b^{-m}$. If $m$ is odd the same (P10) amplification $e^{Cm}a^{-m}w^l$ holds for (T5). For the tails in the odd case use the sharper intermediate inequality in (P11)'s proof,
$$
 |\delta F|\le e^{Cm}\big(\sup|\delta D|+T\sup|\delta H|\big)
$$
on the inversion circle, followed by amplification $e^{Cm} b^{-m}$ for the moments. This follows by keeping the two errors separate in the derivative integration. It avoids dividing the tail of $D$ by $\sqrt w$ when $w$ is arbitrarily small. In both parities the tail cost is bounded by $e^{Cm}(1+T)b^{J+2-m}$. For the second term of (T5) the amplified bound is at most
$$
 e^{Cm}w^{-r}a^{J+2-m}\le e^{Cm} a^{r+1}.
$$
Both errors vanish by choosing $B$ sufficiently large independently of the widths, since $J+2-m\ge2r+1$, $b\le\sqrt a$ and $(r+1)L_0>B m$. All constants in the deterministic bounds were independent of this final choice. The statistical term in (T5) suffices at $n=e^{C'_B m}a^{-2m}F_2/\eta^2$. Together with using a single member per pair when cheaper this proves the theorem.

