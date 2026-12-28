# A polynomial sampler up to and including the transition

**Proved with the same integer certificate as [twocopy.md](twocopy.md).** Here is a simpler sampler which works on the closed region $\alpha(3+\rho)\ge 2$ and needs no cycle cutoff. We show that the likelihood for **exact support** is close in mean absolute error to a likelihood for **support contained in the proposed set**. Each is divided by its own Haar mean. The second event may be exponentially more likely before this normalization. The proof at equality uses a truncation of rare subspaces. The raw second moments of the two normalized likelihoods need not even agree to leading order there.

## 1. Setup and the subspace

Use fixed total $n=2s$ in this proof, so $s$ here is the number of photon pairs. Take a proposed mask $S$, $|S|=h$. As in twocopy.md, let $L$ denote the likelihood of exact support, and write $D_n(q)=\binom{q+n-1}n$. Define
\[
 L_0(U,S)=\frac{\Pr_{U,n}(\operatorname{supp}X\subseteq S)}
                       {D_n(h)/D_n(m)} .
\]
With $R$ the first $k$ columns of $U$, set $D=(RR^t)_{S,S}$ and let $\lambda_i$ be its squared singular values. Put
\[
 g_t=[z^t]\det(1-zD^\dagger D)^{-1/2},\qquad
 G_t=\mathbb E_U g_t=\frac{(k/2)_t}{t!}\frac{D_{2t}(h)}{D_{2t}(m)}.
\]
Here and below $1$ in a matrix expression denotes identity. Then $L_0=g_s/G_s$. Indeed projecting all photons into $S$ replaces the pair matrix by $D$. Its pair exponential $\exp(\sqrt z\,a^\dagger D(a^\dagger)^t/2)$ on vacuum has the squared-norm generating series in this display by Takagi factorization and the single-mode binomial series. Before projection the coefficient is $(k/2)_t/t!$. Haar twirling gives the dimension ratio.

We claim for all sequences with
\[
 k=\alpha m+O(1),\quad n=\rho m+O(\sqrt m),\quad
 h=\frac{\rho m}{1+\rho}+O(\sqrt m),\qquad \alpha(3+\rho)\ge2,
\]
that
\[
 \mathbb E_U|L-L_0|\longrightarrow0,\qquad
 \mathbb E_U L_0^2=O(m^{1/4}). \tag{1}
\]
Generate $U$ with an extra independent Haar rotation $V$ within $S$ at the output, leaving its row subspace $W$ fixed. The squared singular values and $L_0$ depend only on $W$. Conditional on placing all photons there, the normalized state is the pair state with matrix $D$, up to this rotation. Write $L=L_0 L_{\rm in}$, where $L_{\rm in}$ tests occupation of **every** one of the $h$ modes relative to the uniform $h$-mode composition probability at $n$. Thus $\mathbb E_V L_{\rm in}=1$ and $L_0=\mathbb E_V L$. Zero projected norm can be ignored under $L_0$ weighting. By Jensen, the second assertion of (1) follows from twocopy.md and [rates.md](rates.md).

Let $p_W(J)$ denote the two-copy spin weights of that normalized projected input. Write $p_{F_h},p_{F_m}$ for the flat weights in dimensions $h,m$, and use the mask weights $p_M$ of twocopy.md, unchanged by adding vacuum sites. For large sizes $h\ge2$. Put
\[
 B_J=p_M(J)/p_{F_h}(J),\qquad R_J=p_I(J)p_M(J)/p_{F_m}(J).
\]
We have the two identities
\[
 \mathbb E_V L_{\rm in}^2=\sum_J p_W(J)B_J,\qquad
 \mathbb E_W L_0^2 p_W(J) B_J=R_J . \tag{2}
\]
For the first use (2) of twocopy.md on $h$ modes, which works for any input. For the second, projecting both copies into $S$ commutes with the color action, so the spin projector restricts to precisely its $h$-mode version. Haar twirling on the ambient spin space gives expected projected spin mass equal to $p_I(J)$ times the dimension ratio $D_n(h)^2p_{F_h}(J)/(D_n(m)^2p_{F_m}(J))$. Divide by the squared Haar containment probability and multiply by $B_J$. All summands are nonnegative.

## 2. What remains to be controlled

Let $J_0=\lfloor m^{7/10}\rfloor,\ J_1=\lfloor m^{19/25}\rfloor$. The estimates of rates.md imply
\[
 \max_{J\le J_0}|B_J-1|=o(1),\qquad
 \max_{J_0<J\le J_1} B_J\le \exp(O(1+m^{1/25})),\qquad
 \sum_{J>J_1} R_J=o(1). \tag{3}
\]
To verify the first two, at bounded $J/\sqrt m$ use (9) of twocopy.md, rescaling the flat dimension to $h$, so both central constants are $C=\rho(2+\rho)$. At $J/\sqrt m\to\infty,\ J=o(m)$ use (5) of rates.md and the analogous flat Stirling estimate. The two prefactors have ratio $1+o(1)$. For $r_m=n/m,\ p_m=h/m$ the flat rate with dimension $h$ has quadratic coefficient $1/[r_m(1+r_m/p_m)]$, **identical at finite ratios** to that of $I_{M,m}$. Their difference is $O((J/m)^4)$ by evenness and smoothness, uniformly. Thus the log ratio is $o(1)+O(J^4/m^3)$. For the third assertion use the critical quartic upper bound in Section 3 of rates.md or the summable tail from Section 5 of twocopy.md on the strict sampling side. These sequence arguments give the maxima by taking subsequences.

For intermediate spins in (3), it is important to control $p_W$ on subspaces typical under the probability weighting $L_0$. A bound for its average under $L_0^2$ would charge too much for atypical subspaces.

## 3. Approximate log-concavity and a one-sided bound

Sort $\lambda_1\ge\lambda_2\ge\cdots\ge0$ and set
\[
 H_t=[z^t]\prod_{i\ {\rm odd}}(1-\lambda_i z)^{-1}.
\]
Then
\[
                 g_t\le H_t\le(2t+1)g_t. \tag{4}
\]
For the first inequality round up the eigenvalues in pairs $(1,2),(3,4),\ldots$ and duplicate the last if necessary. For a lower bound on $g_t$, keep the first eigenvalue alone, round **down** pairs $(2,3),(4,5),\ldots$, and drop the last unpaired one if necessary. This gives the same product as for $H_t$, except that the first exponent is $-1/2$ instead of $-1$. Its degree-$i$ coefficient ratio is $\binom{2i}i/4^i\ge1/(2i+1)$. All comparisons are coefficientwise. The $H_t$ are log-concave, being convolutions of geometric sequences. For example, the lower triangular Toeplitz matrix of each sequence has nonnegative minors of size two by the ratio test, and matrix multiplication preserves this by Cauchy–Binet. Adjacent minors give the conclusion.

Call $W$ good if
\[
 g_s\ge m^{-6}G_s,\qquad g_i\le m^6 G_i\quad(0\le i\le 2s).
\]
By Markov and Cauchy–Schwarz,
\[
 \mathbb E_W L_0\mathbf1_{\rm bad}
 \le m^{-6}+\left[(\textstyle\sum_J R_J)(2s+1)m^{-6}\right]^{1/2}
 =o(1). \tag{5}
\]
For $0\le l\le s$ split $l$ into $q$ positive pieces $d_i$, all equal to $d=\lceil m^{2/3}\rceil$ except possibly a final smaller piece, with no pieces for zero. Log-concavity gives $H_{s+l}/H_s\le\prod_i H_{s+d_i}/H_s$ by decreasing consecutive ratios. Thus on good subspaces
\[
 \frac{g_{s+l}g_{s-l}}{g_s^2}
 \ \le\ U_l:=[(4s+1)m^{12}]^{q+2}
      \frac{G_{s-l}}{G_s}\prod_i\frac{G_{s+d_i}}{G_s} . \tag{6}
\]
Use (4) for the increasing side and the direct good bounds for the decreasing side. In (6) only the increasing side is subdivided. This asymmetry gives a cubic suppression even at criticality.

More precisely, with constants along our sequences,
\[
       \log U_l\le -c\,l^3/m^2+
            O\big((1+l/d)\log m+l^2/m^{3/2}+ld^2/m^2\big). \tag{7}
\]
To prove it, use the entropy function $D(a,x)$ in twocopy.md and put
\[
 F_m(x)=\tfrac12 D(k/m,x)+D(h/m,x)-D(1,x).
\]
Then $\log G_t=m F_m(2t/m)+O(\log m)$ uniformly for $0\le t\le2s$, by Stirling including at zero. In the limit, writing $p=\rho/(1+\rho)$,
\[
 F''(x)=-\frac{\alpha}{2x(\alpha+x)}
                +\frac{1-p}{(p+x)(1+x)} .
\]
For $\alpha_* =2/(3+\rho)$ this expression has a simple zero at $\rho$ and is negative on $0<x<\rho$. Indeed clearing the positive denominator gives $(2-2p-\alpha_*)x^2+\alpha_*(1-3p)x-\alpha_*p$, with positive leading coefficient and roots of opposite signs. Increasing $\alpha$ only decreases $F''$. Therefore $F''(x)\le-c_0(\rho-x)$ on $0<x\le\rho$, by compactness and its divergence at zero. The perturbation to $F_m''$ is $O(m^{-1/2})$ uniformly there, since the singular term $-1/(2x)$ cancels in the difference. With $r_m=n/m$ and $0\le y\le r_m$ this gives
\[
 F_m(r_m-y)-F_m(r_m)+y F_m'(r_m)
 \le -c_1 y^3+O(y^2/\sqrt m).
\]
Integrate the second derivative, extending to zero by continuity, and use $r_m-\rho=O(m^{-1/2})$. In the positive direction at $0\le y\le 2d/m$, the corresponding remainder is at most $O(y^2/\sqrt m+y^3)$, by smoothness near $\rho$. Apply these bounds to $2l/m$ on the decreasing side and $2d_i/m$ on the increasing side. Linear terms cancel. Using $\sum d_i^2\le l^2,\ \sum d_i^3\le ld^2$ proves (7).

## 4. Conditional spin tail

For real $z>0$,
\[
 \sum_J p_W(J)P_J(\cosh z)\le
        \sum_{l=-s}^s e^{2zl}g_{s+l}g_{s-l}/g_s^2 . \tag{8}
\]
In a Takagi basis the projected pair coefficients are nonnegative. Before normalizing, the left side uses two copies each with $s$ pairs. Enlarge this vector to the part of the product of identical pair exponentials with $2s$ pairs in total, with no separate color constraint. The matrix entries of the color transformation $\Gamma(e^{z\sigma_x/2})$ in the occupation basis are nonnegative, so the quadratic form only increases. The enlarged vector is invariant under real orthogonal rotations of the two colors, by the sum of their two identical quadratic forms. Rotate to diagonalize $\sigma_x$. At pair counts $s+l,s-l$ the squared norm is $g_{s+l}g_{s-l}$ and the multiplier is $e^{2zl}$. Dividing by $g_s^2$ proves (8).

Take $r=1+1/\lceil m^{31/50}\rceil$ and $z=\log r$ here. The integral formula of twocopy.md gives $P_J(\cosh z)\ge r^J/(2J+1)$ by retaining the highest exponential term, whose coefficient is $\binom{2J}J/4^J$. In detail, the integrand is $(r\cos^2(u/2)+r^{-1}\sin^2(u/2))^J$. Thus uniformly for good $W$,
\[
 \sum_{J>J_0}p_W(J)\le
 T_m=(2n+1)r^{-J_0}\sum_{l=-s}^s r^{2l}U_{|l|}
                   \le e^{-c_2 m^{2/25}}. \tag{9}
\]
To see the last inequality, for $l\le J_0/4$ in absolute value, the positive error terms in (7) are $o(m^{2/25})$, while $zJ_0\sim m^{2/25}$. For $|l|\ge J_0/4$ these errors and $2z|l|$ are all $o(|l|^3/m^2)$ uniformly, by the chosen powers. Polynomial factors are absorbed by the exponential.

It remains to combine the two weightings. Let $e_0=\max_{J\le J_0}|B_J-1|$, $e_1=\max_{J_0<J\le J_1}B_J$, taking maxima only up to $n$ and zero for an empty range. By (2), on a good subspace
\[
 \operatorname{Var}_V L_{\rm in}\le e_0+e_1 T_m+\sum_{J>J_1} p_W(J) B_J .
\]
Use conditional Cauchy–Schwarz, $\mathbb E_W L_0=1$, then a second Cauchy–Schwarz for the final square root with the second identity of (2). On bad subspaces use only $\mathbb E_V|L_{\rm in}-1|\le2$. We obtain the explicit finite bound
\[
 \mathbb E_U|L-L_0|
 \le 2\left(m^{-6}+\sqrt{(\textstyle\sum_J R_J)(2s+1)m^{-6}}\right)
      +\sqrt{e_0+e_1 T_m}+\sqrt{\sum_{J>J_1}R_J}. \tag{10}
\]
Equations (3) and (9) prove (1). This use of both first and second moments avoids assuming that a divergence of the unrestricted second moment forces large TV error.

## 5. Explicit algorithm and precision

Here is a version with polynomial exponent independent of the tolerances in the large-size routine. Let $s_{\rm phys}=\sinh^2 r_{\rm phys}$, separate from the sector pair index $s$. As in [sampler.md](sampler.md), the active count is given, and the squeezing is efficiently specified. Fix a rational $0<\tau<\epsilon\delta/20$. Round $s_{\rm phys}$ to a positive rational of error $O(\tau/m)$ small enough to cost at most $\tau$ in TV by the single-mode score argument in Section 4 of sampler.md. This does not change the sector states and shifts the mean total by $O(1)$.

**Main sampler.**

1. Propose $n$ from the pair law in sampler.md, rejecting immediately for $n>m^2$. Draw a uniform composition at $n$ by stars and bars and keep its support $S$. Thus the proposal for $(n,S)$ is precisely the independent reference, with the omitted mass treated as rejection.
2. Evaluate $L_0=g_{n/2}/G_{n/2}$ by determinant series. For the vacuum put $L_0=1$. Accept with probability $\min(L_0,m)/m$. On acceptance output $S$.
3. Make at most $\lceil 2m\log(1/\tau)\rceil$ trials (or a larger integer bound) and output any fixed mask on timeout.

**Finite test.** For $m,k,h\ge2$, $0<n\le m^2$ and feasible $h$, compute the right side of (10) and add $(\sum R_J)/m$. Take the minimum with 2 and call this $e_{n,h}$. Here the root and floor powers in the formulas are exact integer operations. The added term bounds the cost of capping $L_0$ in mean absolute error by its second moment divided by $m$, using Jensen and (2). For any other retained sectors use the bound 2 (zero in vacuum). Weight $e_{n,h}$ by
\[
 \pi(n)\binom mh\binom{n-1}{h-1}/D_n(m)
\]
for $n>0$ and add $\Pr(n>m^2)$ to the sum. Call the resulting upper bound $E_m$. If a computed upper bound on $E_m$ exceeds $\tau$, use the finite fallback described below. One may round all square roots and the final sum outwards with total extra error at most $1/m$. There are only polynomially many roots of rationals of polynomial bit length. For example compute each final additive term by rational interval arithmetic with polynomially many guard bits, using bounded factors after clipping.

This test eventually passes. Under the reference, $(n-\rho m)/\sqrt m$ and $(h-m\rho/(1+\rho))/\sqrt m$ are tight by the variance and composition formulas in sampler.md and Section 4 of sources.md. For each fixed multiple of $\sqrt m$ the estimates above are uniform by the sequence argument, and each $e_{n,h}$ there tends to zero. Outside that band use the bound 2 and then increase the multiple. This proves $E_m\to0$. In fact if the main routine alone is used with vanishing rounding and timeout budgets, its Haar-mean TV error tends to zero.

**Justification.** The unnormalized likelihood used for acceptance, multiplied by $m$, is $f=\mathbf1_{\{n\le m^2\}}\min(L_0,m)$ against the reference. The error $e_U=\mathbb E_{\mathsf Q}(|L-f|\mid U)$ has Haar mean at most $E_m$ by (10). For $e_U<1/2$ the per-trial success probability is at least $1/(2m)$, and the normalized accepted law has TV error at most $e_U$. Normalizing adds at most the mass discrepancy in $L^1$. For $e_U\ge 1/2$ use $1\le 2e_U$. Thus the exact-arithmetic Haar-mean TV error including timeout is at most $2E_m+\tau$.

**Resources.** To compute $g_s$, use
\[
 \exp\left(\tfrac12\sum_{j=1}^s z^j\operatorname{tr}[(D^\dagger D)^j]/j\right)
 \pmod{z^{s+1}} .
\]
For finite dyadic $U$ this computes the unnormalized coefficients even without exact unitarity. Powers through $s\le m^2$ have polynomial-bit common denominators. In the exponential one can clear the additional denominators by $s!(2s!)^s$. Counting paths and products bounds coefficient magnitudes by $\exp(\operatorname{poly}(m))$. The same determinant method or the rational tables in Section 5 of sampler.md compute all spin weights used in the test. All $G_i$, $U_l$ and factors in (9) are rational with polynomial bit length, and the sector law needs only one common square root. Raising rational numbers of polynomial bit length to powers at most a polynomial preserves polynomial bit length. Thus the test as well as the main sampler is polynomial.

Projection onto the support subspace is a contraction. For operator-norm error $\xi$ in $U$, the numerator probability in $L_0$ changes by at most $n\xi(1+\xi)^{n-1}(1+(1+\xi)^n)$ by telescoping tensor powers. The division by $D_n(h)/D_n(m)$ costs at most $D_n(m)\le 2^{m+n}$ for $h\ge1$. Thus polynomial **bit** precision suffices to make the cumulative change to acceptance probabilities at most $\tau$ even with the cap on trials. For example choose an entry precision giving $\xi\le 2^{-m-m^2}\tau/(100(m^2+1)(N_{\rm trials}+1))$. Draw proposals and coins with bounded bits and total extra TV error at most $\tau$ as in Section 4 of sampler.md. This bounds the mean error including physical parameter rounding by $6\tau$. Markov gives the desired Haar quantifier.

If the test fails, truncate the rounded sector law just above its mean divided by $\tau$, enumerate all occupations in those finitely many sectors using the pair polynomial and return their masks. The direct finite-bit bounds and normalization argument in Section 5 of sampler.md apply. Since only finitely many $m$ fail the test at fixed parameters, the worst-case runtime as a function of $m$ is polynomial. No access to a continuum of exactly specified input matrices is required.

