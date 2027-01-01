# How much mode mixing is needed?

**Proved.** A restriction on the number of pupil modes combined in an output can cost exponentially many photons. This appendix gives the exponent as a design tradeoff. Modes mean the standard PAD modes $|p\rangle=(-i)^p a_p$ on the rectangular pupil, with $p$ starting at zero. The classes below permit arbitrary classical processing and adaptive choices on successive single photons. They constrain the net measurement in this basis, independent of how many elementary optical components implement it.

Use the same fixed tolerance and loss as [NOTES.md](NOTES.md). Let $s\ge2$ be an integer which can depend on $m$. Write $n_{\rm band}(s)$ for the threshold when every one-photon effect has entries zero at $|p-q|\ge s$. Write $n_{\rm sparse}(s)$ for the threshold when the measurement can be refined to rank-one outputs supported on at most $s$ PAD indices apiece, with arbitrary choice of indices. The latter includes classical mixtures and coarse grainings. For example the adjacent interferometers are allowed in both classes when $s=2$.

Put
$$
 k=\lceil m/2\rceil,\qquad z=\log(1/\Delta)/k,\qquad
 h(x)=-x\log x-(1-x)\log(1-x),\quad h(0)=0 .
$$
Only $0\le x\le1/2$ is used. Define
$$
 \begin{aligned}
 A_{\rm band}&=h\left(\min\{s/(2k),1/2\}\right),\\
 A_{\rm sparse}&=\max_{\substack{0\le x,y\le1/2\\x+y\le s/k}}
                   \min\{h(x),h(y)+z\}.
 \end{aligned}
$$
Then for either class $X$,
$$
 \boxed{\displaystyle
 \log\frac{n_X(s)}{n_Q}=2k(\log2-A_X)+o(k)}
 \tag{M1}
$$
uniformly in $s\ge2$ and $0<\Delta\le1/4$. Thus for $s/m\to r<1/2$ and $\log(1/\Delta)=o(m)$, the log penalty per degree for **either** class tends to $\log 2-h(r)$. For $s=o(m)$ it tends to $\log2$ even without the width qualification. For very small widths, $z\ge\log2$, sparse mixing can allocate all but one of its available indices to one parity in an odd-order measurement, giving $A_{\rm sparse}=h(\min\{s/k,1/2\})$. A zero exponential rate in (M1) alone does not decide boundedness. The main receiver does give bounded cost ratio at $s\ge k+1$.

The binary entropy here comes from a binomial coefficient in the minimum norm of a monic polynomial with low powers omitted. We prove that it both constrains shot noise and can be realized optically, in spite of the nonpolynomial point amplitudes.

## 1. Converse

We use the notation $g_p,\gamma_p,R_{pq},t_l,v_l,\widetilde Y,Z$ and the amplitude transform $\mathcal T$ of [SORTER.md](SORTER.md). In particular $t_l=(\Delta/2)^{\lceil l/2\rceil}/\lceil l/2\rceil!$, $v_l=t_l/\kappa_l^\nu$ and $\gamma_p\asymp(\Delta/2)^p/p!$.

Use the last odd degree $\ell=2k-1$ (either $m$ or $m-1$) and the two alternatives $(1\pm T_\ell/2)d\nu$, with $\nu$ the arcsine law. They are separated by at least $1/\sqrt2$ in the requested target. Write $B$ for the state difference. Its only possible nonzero entries are between opposite parities. The adjacent upper bound allows us to consider photon counts at most $C_\tau v_\ell^{-2}$ since $v_m\asymp v_\ell$.

### A cutoff beyond the last useful mode

Take $\rho=\lceil k/\sqrt{\log k}\rceil$, $J=k+\rho$ for large $k$. In the converse we can project both states to indices $\le J$ and renormalize. In fact the lost mass in each state is at most $C[(\Delta/2)^{J+1}/(J+1)!]^2$ by the amplitude bound of SORTER. Multiplied by the above photon count this is bounded by
$$
 C_\tau 4^\ell\left(\frac{\Delta}{2(k+1)}\right)^{2(J+1-k)}=o(1).
$$
The TV change in any measurement law is $o(1)$, since a purification and its normalized projection have squared overlap one minus the lost mass and overlaps multiply. The projected states and their midpoint have equal normalizers because $B$ has zero diagonal. Compression preserves a sparse refinement and preserves the band condition. Within the finite projection a positive banded effect splits by Cholesky into vectors in windows of $s$ consecutive indices as in SORTER.

### Noise under the midpoint

For any of these rank-one vectors $v$ of support $S\subset\{0,\ldots,J\}$ let $P_v=\langle v,\rho_\nu v\rangle$ before renormalization. By the exact integral transform and Cauchy inverse in (S5) and its proof, for every $p\in S$,
$$
 \gamma_p |v_p|\le C\sqrt{P_v}\sqrt{2p+1}
 \prod_{\substack{q\in S,\ q\ne p\\q\equiv p\bmod2}}
       \frac{p+q+1}{|p-q|} . \tag{M2}
$$
For every $p$ the multiplier of $\sqrt{P_v}$ is bounded by $\exp(Ck)$, by the factorial bound in the proof of (S5) with $|S|\le J+1$. A sharper bound holds in the relevant range $k-3\rho\le p\le J$. Indices above $p$ give a product at most $(3k)^{4\rho}/(4\rho)!=\exp(o(k))$ for all sufficiently large $k$, using distinct distances at most $4\rho$. For the $d$ same-parity indices below $p$ the product is at most
$$
 \prod_{r=1}^d\frac{p+1/2-r}{r}\le\binom{p}{d}.
$$
Let $S_p$ be the number of indices of this parity in $S$, and $x_p=\min\{S_p/k,1/2\}$. Since $d\le p/2$, the entropy bound on binomials and uniform continuity give
$$
 \gamma_p |v_p|\le \sqrt{P_v}\exp\{k h(x_p)+o(k)\}. \tag{M3}
$$
All little-oh terms here are uniform over the supports since $p/k\to1$ uniformly in this range.


### Bounding the possible contrast

For $p<q$ of opposite parity set $l=p+q$, $a=\lfloor l/2\rfloor$, $b=\lceil l/2\rceil$, $d=q-b=a-p$. Put $E^+=\widetilde Y Z$. The product series estimate in SORTER before (S3), retaining the exact $\gamma_q$ factor, gives
$$
 |B_{pq}|\lesssim \gamma_p\gamma_q\,2^d\,\frac{v_\ell}{t_l} E^+_{l\ell}.
 \tag{M4}
$$
Indeed $|c_{pq,h}|\le 2^{d+h}|c_{ab,h}|$, and one projects the series onto $T_\ell$ using the nonnegative power-to-Chebyshev coefficients. We have $E^+_{l\ell}\le C^{r+1}/r!$ with $r=|l-\ell|/2$, by the upper and lower factorial bounds for the two triangular factors. In their product the distances in steps of two are $r+j$ and $j$ for $j\ge0$ in some order, so use $(r+j)!\ge r! j!$.

If $p<k-3\rho$, then $r\ge\rho-1$. The factorial bound dominates $\exp(Ck)$ for every fixed $C$ in the sense that $C^{r+1}/r!=\exp(-\omega(k))$, where $\omega(k)/k\to\infty$. Use $\gamma_q/t_l\lesssim1$ and the crude bound from (M2) for $p$ to obtain
$$
 |B_{pq}v_p\bar v_q|\le v_\ell \sqrt{P_v}\|v\|\exp(-\omega(k)).
$$
Otherwise $d=O(\rho)$. Put $Z_0=\log(2k/\Delta)/k$. The factorial ratios give
$$
 \gamma_q/t_l\le e^{-kd Z_0+o(k)},\qquad
 \gamma_p/t_l\le e^{k(d+1)Z_0+o(k)}.
$$
The estimates use $\log(j/k)=O(\rho/k)$ for the $O(\rho)$ factorial factors, giving $O(\rho^2/k)=o(k)$, without any error involving the width. Apply (M3) to either one of $p,q$ and bound the other component by $\|v\|$. It follows that
$$
 |B_{pq}v_p\bar v_q|\le
 v_\ell\sqrt{P_v}\|v\|\exp\{k A+o(k)\},\qquad
 A=\min\{h(x_p)-d Z_0,\ h(x_q)+(d+1)Z_0\}.
$$
For a band, $S_p\le\lceil s/2\rceil$ gives $A\le A_{\rm band}+o(1)$. For a sparse support $x_p+x_q\le s/k$. If $h(x_p)\le h(x_q)+Z_0$, then $A$ is at most the minimum at $d=0$. Otherwise shift mass from $x_p$ to $x_q$ until $h(x_p')=h(x_q')+Z_0$. This is possible before or at equality of the two arguments. Concavity increases or preserves the sum of their entropies. Consequently
$$
 A\le [h(x_p)+h(x_q)+Z_0]/2\le h(x_p').
$$
In both cases $A$ is at most $A_{\rm sparse}$ evaluated at $Z_0$ instead of $z$. The change is at most $Z_0-z=o(1)$, by the formula for the maximum.

There are only polynomially many index pairs in the compression and the sum or integral of $\|v\|^2$ for a refined measurement equals $J+1$. Squaring the contrast, dividing by $P_v$ and summing over outcomes, including the bounded renormalization, gives a one-photon chi-squared bound relative to the midpoint of
$$
 v_\ell^2 \exp\{2k A_X+o(k)\}.
$$
Coarse graining can only reduce this bound by Cauchy–Schwarz. For a general banded POVM, apply the argument on finite outcome partitions and take the supremum as in SORTER. The conditional likelihood-ratio and testing argument of that file (with the $o(1)$ projection cost) proves a necessary count of at least $v_\ell^{-2}\exp\{-2k A_X-o(k)\}$. Since $v_\ell^{-2}/n_Q=\exp\{2k\log2+O_\tau(1)\}$ this is the required converse.


## 2. Achievability

Choose $x\ge y$ in $[0,1/2]$ with
$$
 h(x)=A_X+o(1),\qquad h(x)-h(y)\le z.
$$
For the band take $x=y=\min\{(s-2)/(2k),1/2\}$. For sparse supports use the maximizing pair with budget $(s-2)/k$ instead of $s/k$. The loss is uniformly $o(1)$ by continuity of $h$ (reduce the two arguments by a total of at most $2/k$). Sorting the larger argument first never decreases the minimum. If $h(x)>h(y)+z$, shifting toward equality as in the converse never decreases it either. This proves the asserted choice.

### Polynomial responses with omitted powers

For $p\ge0$ and $\theta=x$ or $y$ put $P=\min(p,k)$ and $d=\lfloor\theta P\rfloor$, replacing $d$ by zero for $p<10$. Choose the monic polynomial $J$ of degree $P$ of least $L^2(\lambda)$ norm using only degrees $P,P-2,\ldots,P-2d$. Define
$$
 J_{p,\theta}(u)=u^{p-P}J(u)=\sum_{r=0}^d b_{p,r} u^{p-2r}.
$$
All rows here are explicit small Gram solves. The coefficients depend on the choice of $\theta$. They obey
$$
 b_{p,0}=1,\qquad |b_{p,r}|\le\binom{d}{r},\qquad
 \|J_{p,\theta}\|_\infty\le C(k+1)^C\exp[-P h(\theta)]. \tag{M5}
$$
For the coefficient bound, $J=u^{P-2d}Q(u^2)$ with $Q$ monic orthogonal of degree $d$ on $[0,1]$ with weight $t^{P-2d-1/2}$. Indeed minimization is orthogonality to all lower available powers. Its $d$ zeros are in $(0,1)$ since otherwise the product of factors at the interior sign changes would have lower degree and nonzero inner product. For the norm bound the Cauchy inverse gives
$$
 \|J\|_{L^2(\lambda)}
 =(2P+1)^{-1/2}\prod_{r=1}^d\frac{r}{P+1/2-r}
 \le 2(2P+1)^{-1/2}\binom{P}{d}^{-1}.
$$
Use $\binom{P-1}{d}\ge\binom{P}{d}/2$ when $P>0$, and the empty product when $P=0$. Pass to sup norm by the Legendre bound $(P+1)\|J\|_{L^2(\lambda)}$. Finally $\log\binom{P}{\lfloor\theta P\rfloor}=P h(\theta)+O(\log(P+1))$ for $P\ge1$ by the factorial formula, uniformly including the endpoints. This proves (M5), including the finitely many small indices.

Realize the amplitude $F_{p,\theta}=\mathcal T J_{p,\theta}$ by the vector $v_{p,\theta}$ with PAD coordinates $b_{p,r}/\gamma_{p-2r}$ at those indices. The integral formula for $\mathcal T$ in SORTER is bounded also in sup norm, by absolute summation. Thus
$$
 \|F_{p,\theta}\|_\infty\lesssim(k+1)^C e^{-P h(\theta)},\qquad
 \|v_{p,\theta}\|\lesssim 1/\gamma_p . \tag{M6}
$$
For the latter multiply each coefficient bound by
$\gamma_p/\gamma_{p-2r}\lesssim(\Delta/2)^{2r}(p-2r)!/p!$.
The factor $\binom{\lfloor p/2\rfloor}{r}(p-2r)!/p!$ is at most $1/r!$ by pairing the consecutive factorial factors.

### Individual settings

For $l\ge1$ let $a=\lfloor l/2\rfloor$, $b=\lceil l/2\rceil$ and
$$
 w_l=t_l\exp(h(x)\min(b,k)).
$$
Use the two vectors $v=v_{a,x}$, $v'=v_{b,y}$ at odd $l$, and take both equal to $v_{b,x}$ at even $l$. Measure the Hermitian observable
$$
 \frac{w_l}{2}\left(|v\rangle\langle v'|+|v'\rangle\langle v|\right).
$$
For the band, all indices of these vectors lie in a window of length at most $2\lfloor x k\rfloor+2\le s$. For sparse supports the union has size at most $\lfloor x k\rfloor+\lfloor y k\rfloor+2\le s$ at odd order, and at most $\lfloor x k\rfloor+1$ at even order. Diagonalize in that coordinate span and count the complement in the PAD basis with zero assigned. Every outcome respects the restriction.

The pointwise mean is $w_l$ times the product of the two real amplitudes. The second moment is bounded by $C(k+1)^C$ uniformly even for arbitrarily high $l$. In the even case use (M6) and $\gamma_b\asymp t_l$. In the odd case the root second moment is at most
$$
 C(k+1)^C\left[ e^{h(x)(\min(b,k)-\min(a,k))}
 +\frac{\Delta}{2b} e^{(h(x)-h(y))\min(b,k)}\right] .
$$
This is polynomially bounded because $k(h(x)-h(y))\le \log(1/\Delta)$. This inequality shows explicitly how the weaker amplitude requirement on the higher of two adjacent degrees depends on the width.


### Stability of the reconstruction

It remains to show that the low variance is compatible with estimating the required target in the presence of arbitrary higher coefficients. Write $w_0=1$. Expand the mean response of setting $l$ in the functions $w_j u^j$, $j\ge0$, and let $Y$ be the matrix of these coefficients on **positive** indices. The $j=0$ contribution is known. We prove that the maximum absolute row sum of $Y-I$ is less than $0.96$, uniformly in all parameters.

For each amplitude at degree $p$, a term of degree $i=p-2r+2h'$ is obtained by first lowering the monomial order by $2r$ in (M5), then raising by $2h'$ in the $\mathcal T$ series. In the other amplitude use indices $r',h''$ and final degree $i'$. Put $j=i+i'$, $e_p=\sqrt{(\Delta/2)^p/p!}$. We have
$$
 \frac{w_l}{w_j}\le
 2^{r+r'}\frac{t_l}{t_j}
 \le 2^{r+r'}\frac{e_a e_b}{e_i e_{i'}}
       \left(1+\frac{h'+h''}{2b}\right). \tag{M7}
$$
The first inequality uses $h(x)\le\log2$. For the second, $e_i e_{i'}$ at fixed $j$ is maximized by balancing. At even total degree $j$ this maximum is $t_j$ and at odd $j$ it is $t_j\sqrt{2\lceil j/2\rceil/\Delta}$. Since $l,j$ have the same parity, the only possible extra factor is $\sqrt{\lceil j/2\rceil/b}\le1+(h'+h'')/(2b)$.

For one amplitude the absolute contribution from lowering, including the appropriate factors in (M7), is bounded by
$$
 2^r\binom{\lfloor p/2\rfloor}{r}\frac{e_p}{e_{p-2r}}
 \le\frac{(\Delta/\sqrt2)^r}{r!}.
$$
This uses $\lfloor j/2\rfloor/\sqrt{j(j-1)}\le1/\sqrt2$ for each $j=p,p-2,\ldots,p-2r+2$. The sum over $r$ is less than $1.194$ and is just 1 when $p<10$. From degree $u=p-2r$, the raising coefficients with the remaining ratio of $e$'s have magnitudes
$$
 \frac{(\Delta/2)^j}{j!}\frac{\sqrt{(u+2j)!/u!}}{(u+3/2)_j}
 \le\frac{\Delta^j}{j!},\qquad j=h',
$$
by the same factorial bound as (5) in NOTES. At $j=1$ the improved bound is $\Delta/2$ since $\sqrt{(u+1)(u+2)}\le u+3/2$. Thus their sum is at most $M=e^\Delta-\Delta/2<1.160$ and the sum weighted by $j$ is at most $N=\Delta e^\Delta-\Delta/2<0.197$.

The total absolute bound, including the term 1 with no change in either amplitude, is at most
$$
 (M^2+MN/b)\begin{cases}
 1 & b<10,\\
 1.194^2 & b\ge10 .
 \end{cases}
$$
This is less than $1.96$ in both cases, with the numerical inequalities following for example from the exponential series through degree six with a geometric tail bound. Remove that one term 1, which is on the diagonal. This proves the desired estimate even allowing for the absolute contribution of column zero among the other terms.

After subtracting known constants, recover the scaled moments $w_l\int u^l\,d\mu$ by the inverse of $Y$ with uniformly bounded absolute row sums. To convert the first $m$ moments to the Legendre coefficients, the absolute row sum of the conversion at degree $j$ is at most $C\,2^j/w_j$. Indeed the leading coefficient is $O(2^j)$ and the absolute coefficient at degree $j-2r$ relative to it is at most $\binom{\lfloor j/2\rfloor}{r}$ by the paired real roots in $[-1,1]$. Also
$$
 w_j/w_{j-2r}\le\Delta^r\,\frac{(\lceil j/2\rceil-r)!}{\lceil j/2\rceil!}.
$$
The claimed bound follows by summation. Since $w_j$ is nonincreasing, the sum of the norms of the columns of the whole affine reconstruction is at most $C\,2^m/w_m$. Use a single random setting per photon, chosen proportionally to those column norms as in [PRECISION.md](PRECISION.md). The bound on second moments gives an unbiased estimator at sufficient count
$$
 C_\tau(k+1)^C(2^m/t_m)^2 e^{-2k h(x)}.
$$
Alternatively a finite truncation with bias below $\tau/2$ is possible by absolute summability and the uniform moment bound. This proves the upper bound in (M1).

