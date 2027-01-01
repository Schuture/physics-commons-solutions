# The full count law through the first broad-noise transition

**Theorem 25. Proved, using the two polynomial estimates proved in [BAND](BAND.md).** In the notation and under the hypotheses of B1–B2, put
$$
 h=\min\{i\ge0:s_i\le\sqrt z\},\qquad
 d=(l-h)_+ ,
$$
with $h=\infty$ at $z=0$. Uniformly in $0<\Delta\le1/4$ and $z\ge0$, as $m\to\infty$,
$$
 \boxed{\displaystyle T_m(z)\asymp \frac1{s_k}
                     +\frac{\sqrt{mz}}{(1+d)S}.}                  \tag{F1}
$$
In particular the incident count times efficiency in each model of Theorem 5 is equivalent within **constant factors** to
$$
 \frac1{s_k^2}\left(1+\frac{z}{(1+d)^2s_l^2}\right).
$$
The convex program remains an implementation of a receiver. This evaluation covers the part where $z/s_l^2$ beats every polynomial but $\log(z/s_l^2)=o(L)$. It also explains why using only the central product loses up to a factor of order $m^2$ in counts. The number of balanced product indices still above the cutoff governs the rms penalty. Even past the width of the central binomial peak, off-diagonal interference recovers this gain.

Use $P_{\ge H}$ for the pupil Legendre projection, $b_n$ for the positive polynomial kernels of B1 §5 and $D_n$ for the optical transforms of the signed Chebyshev modes, all with the B1 normalizations. The two estimates needed from B6 are as follows.

* For $0\le H\le a_j=\lfloor j/2\rfloor$, $j\ge1$, there are Hermitian parity-$j$ operators $M_{j,H}$ supported on $P_{\ge H}$ with pairings $\operatorname{tr}M_{j,H}b_n=\delta_{jn}$ for $1\le n\le j$, operator norm at most $C\sqrt j/(1+a_j-H)$ and Hilbert–Schmidt norm at most $C\sqrt j$.
* There is a polynomial $W_m=\sum_{n=1}^m x_n b_n$ of parity $m$ with $x_m=1$, $\sum|x_n|\le C$, and $\|P_{\ge H}W_m P_{\ge H}\|_1\le C(1+l-H)/\sqrt m$ for $0\le H\le l$. Here $\|\cdot\|_1$ denotes the trace norm.

The region $h\ge l$ follows immediately from (S5.3)–(S5.4), since $\sqrt z<s_{l-1}$ there, and if $h=l$ one has $\sqrt z\le (2m/\Delta)s_l$. For the last constant multiple beyond the range of (S5.4), use monotonicity and (S5.3). When $h\le m/4$, $z\ge s_{\lfloor m/4\rfloor}^2\ge e^{-0.7L}$ for large $m$, so (U1) and (S5.3) give (F1). In the rest of the proof assume
$$
                  m/4<h<l .
$$
We use the full B1 notation including $s_j=(\Delta/4)^j/j!$, $S_j=2^j s_j$ and $S=S_m$.

## 1. Lower bound

Form $v=B_{II}^{-1}x$ by (L8). Then $|v_m|\asymp 1/S$, since the diagonal inverse pivot after scaling is bounded away from zero and all lower terms together contribute at most $C\sqrt{S/S_{m-2}}=O(\Delta/m)$ at that scale. Thus $D=\sum_{n\le m}(v_n/v_m)D_n$ has
$$
 \|D\|_{\rm HS}\lesssim S,\qquad
 \|P_{\ge h-1}D P_{\ge h-1}\|_1\lesssim (1+d)S/\sqrt m.
$$
In fact the trace norm of the tail of (L8), before dividing by $v_m$, is $O(\sqrt m\,\Delta/m)$ by parity and the rank bound in B1.

Now use the synthesis vectors $w_i$ of B1 §4. The projection $P$ onto the orthogonal complement of the span of the first $h-1$ vectors (indices $0$ to $h-2$) satisfies
$$
 \|P-P_{\ge h-1}\|_{\rm HS}\lesssim\Delta/h,\qquad
 \|K(I-P)\|_{\rm HS}\lesssim r(K)/s_{h-2}.
$$
Indeed the synthesis matrix and every initial square block are bounded with bounded inverses by (L1). Across the cut its entries from column $i$ to row $j$ are bounded by $C\sqrt{s_j/s_i}$ at positive even distances $2p$. This is at most $C(C'\Delta/h)^p$ by $j!/i!\ge(j/e)^{j-i}$, with at most $2p$ entries per distance. This bounds the Hilbert–Schmidt norm of the graph map of the low span. The two projections of equal finite rank onto the low spans have squared Hilbert–Schmidt distance twice the squared Hilbert–Schmidt norm of the off-span component of an orthonormal frame, at most twice that of the graph map. The second inequality follows by $\sum s_i^2\|K w_i\|^2\lesssim r(K)^2$ from B1.

Products of Hilbert–Schmidt operators have trace norm bounded by the product of those norms. Replacing both projections in the bound on $D$ by $P$ therefore preserves that bound up to a constant. For a feasible $K$, $t=\max(r(K),\sqrt z\|K\|)$, we obtain
$$
 1=|\operatorname{tr} KD|\lesssim
 S\left[\frac{t}{s_{h-2}}+\frac{(1+d)t}{\sqrt{mz}}\right]
 \lesssim \frac{S(1+d)t}{\sqrt{mz}},
$$
using $s_{h-2}\gtrsim m\sqrt z$. The clean lower bound already follows from (L6).

## 2. The high-mode trace estimate for dual witnesses

Let $D$ now denote **any** real linear combination of $D_1,\ldots,D_m$ satisfying
$$
 |\operatorname{tr} KD|\le\max(r(K),\sqrt z\|K\|)
       \quad\text{for every bounded Hermitian }K .                 \tag{F2}
$$
We prove, for $z>0$ and every integer $H\ge0$,
$$
       \|P_{\ge H} D P_{\ge H}\|_1\lesssim s_H+\sqrt z.              \tag{F3}
$$
This estimate is about witnesses in the optical image of signed objects. A generic point wave can have a Legendre tail larger than $s_H$ by an exponential factor, so a Taylor estimate for a single high-mode observable would be insufficient here.

### 2.1. The calibrated basis

Take the phased basis $|i\rangle=(-i_{\rm imag})^i L_i$ as in B4. In (L1) use row phases so that the Fourier matrix is in this basis. Let $R=L^{-1}$ for the resulting unit lower factor. It and its inverse are uniformly bounded, including on a final block of indices by triangularity. The expansion in B1 §4 gives $\|P_{\ge H}R e_{\Delta u}\|\lesssim s_H$ for $|u|\le1$. Applying (F2) to $R^*P_{\ge H}K P_{\ge H}R$ for contractions $K=K^*$ proves (F3) with $D$ replaced by $X=R D R^*$.

We record a quantitative elimination estimate to undo this calibration. Write
$$
 R_{i,i-2p}=\sqrt{s_i/s_{i-2p}}\ r_{ip},\qquad r_{i0}=1.
$$
Extend $r_{ip}$ by zero when $2p>i$. Uniformly in width,
$$
 |r_{ip}|\le C7^{-p},\quad
 \limsup_{i\to\infty}\sum_{p\ge1}3^p |r_{ip}|\le0.31,\qquad
 \sum_{p\ge1}6^p |r_{ip}|=O(\Delta)\quad(\Delta\downarrow0).       \tag{F4}
$$
For the proof remove the diagonal normalizations $\Lambda^\lambda,\Lambda^\nu$ in B1 §2. The phased core is
$$
             E_0=X^\lambda_{\rm alt}(X^\nu)^\top ,
$$
where the upper entries at distance $2p$ in the first factor acquire sign $(-1)^p$. Let $e_i^\top+v$ be the row, supported up to $i$, which annihilates columns $<i$ of $E_0$, with $v_i=0$. The scaled row $r_{ip}$ is this row at $i-2p$ times $\Lambda^\lambda_{ii}/\Lambda^\lambda_{i-2p,i-2p}$, by uniqueness of elimination. These ratios are bounded and tend to one at each fixed distance by the leading coefficients in B1.

Weight a matrix entry $(i,j)$ by $b^{(i-j)/2}$, which respects multiplication. At $b=7$ the maximum absolute row sums of the weighted $E_0-I$ are bounded by
$$
 e^{1/56}\sum_{p\ge0}\frac{(7/16)^p\sqrt{\binom{2p}p}}{p!}-1<0.97.
$$
This uses the two majorants in B1 §2. For example sum through $p=6$ rounding the square roots upwards to multiples of $10^{-5}$, bound subsequent ratios by $7/(8(p+1))$, and use $e^{1/56}\le 1+1/56+(1/56)^2$. With $\Delta$ variable this bound before specializing to $1/4$ is $O(\Delta)$ near zero. Invert the leading section by the Neumann series to bound $\sum 7^p|v_{i-2p}|$ uniformly and by $O(\Delta)$ near zero, giving the first and last claims.

At $b=3$ the limsup of the row bound at large indices is at most $\exp[(3+1/3)/16]-1<0.232$. Indeed at each fixed distance $2p$ the absolute entries of either factor before weighting differ from $(\Delta/4)^p/p!$ by $o(1)$ uniformly, with factorial majorants. Expand the product with the two identity terms removed in combination. In the equation $v=-(e_i^\top+v)(E_0-I)$ on columns $<i$, the contribution of rows below $i/2$ in index tends to zero in this weighted row sum by the 7-bound. Thus the limsup for the weighted $v$ is at most $0.232/(1-0.232)$. The diagonal normalization changes this by $o(1)$ by the same tail bound. This proves (F4).

### 2.2. A recurrence for every optical contrast

In the same basis $D_{ij}$ is the integral against a signed measure of $u_i(x)u_j(x)$ in B4 §1. With
$$
 A_{i,b}=D_{i,i+b}/\sqrt{(2i+1)(2i+2b+1)},\qquad
 \alpha_i=(2i+3)/(2i+2b+1),
$$
one has for fixed $b\ge2$
$$
 A_{i,b}=\alpha_i A_{i+1,b-2}-A_{i+2,b-2}+\alpha_i A_{i+1,b}.        \tag{F5}
$$
In fact $g_i+g_{i+2}=(2i+3)g_{i+1}/x$ follows by integration by parts using $(P_{i+2}-P_i)'=(2i+3)P_{i+1}$ for ordinary Legendre polynomials. The polynomial identity follows from the leading coefficient and orthogonality after integration by parts with vanishing boundary difference. Use the recurrence again to eliminate $g_{i+b}/x$, with continuous extension at zero.

Iterate the last term of (F5) to infinity, valid by decay of the entries. The coefficients of $A_{i+1+s,b-2}$ are $\alpha_i$ at $s=0$ and
$$
 -\left(\prod_{t=0}^{s-2}\alpha_{i+t}\right)
             (1-\alpha_{i+s-1}\alpha_{i+s}),\qquad s\ge1 .
$$
The latter absolute coefficients sum to at most two by telescoping. Restoring the square roots costs at most one for each term since the pair of indices is more balanced and has at least the same total degree. This also applies directly to the three coefficients in (F5). Hence with $e=|i-j|\bmod 2$,
$$
 |D_{ij}|\le3^{\lfloor |i-j|/2\rfloor}
       \sup_{r\ge\lfloor(i+j)/2\rfloor}|D_{r,r+e}| .              \tag{F6}
$$

We claim $|D_{i,i+e}|\lesssim s_i+\sqrt z$ for $e=0,1$. Let $M$ be the supremum of the two normalized sequences in this claim. It is finite since $z>0$ and $\|D\|_1\le 1+\sqrt z$ by (F2). Expand $X_{i,i+e}$ in $R D R^*$ and move the term $p=q=0$ to the left. The other terms divided by $s_i+\sqrt z$ cost at most
$$
 M\sum_{p+q>0}3^{p+q}|r_{ip}r_{i+e,q}|
 \sqrt{\frac{s_i s_{i+e}}{s_{i-2p}s_{i+e-2q}}}\,
              \frac{s_{i-p-q}}{s_i} .                            \tag{F7}
$$
Use (F6) and omit terms with negative indices. The last two factors together tend to one for fixed $p,q$ and are bounded by $2^{p+q}$. Indeed for falling factorials $\sqrt{(i)_{\downarrow 2p}}\ge(i)_{\downarrow p}/2^p$ by the central binomial inequality, and $(i)_{\downarrow p}(i+e)_{\downarrow q}\ge(i)_{\downarrow(p+q)}$. By (F4) the summands after dropping $M$ have a summable majorant $C(6/7)^{p+q}$. Thus the limsup of the coefficient of $M$ is at most $(1+0.31)^2-1<1$. For sufficiently small $\Delta$ the coefficient is also strictly below one uniformly at **all** indices by (F4). For the remaining finitely many small indices with width bounded below, use the bound on $\|D\|_1$ directly. Since $X_{i,i+e}$ already satisfies the claim, this proves $M\lesssim1$.

### 2.3. From entries back to trace norm

Use the cut at $H\ge1$, writing $U=R_{\ge H,\ge H}$ and $V=R_{\ge H,<H}$. Put $A=\|D_{\ge H,\ge H}\|_1$. The high block of $X$ is $U D_{\ge H,\ge H} U^*$ plus two adjoint cross terms and $V D_{<H,<H} V^*$. We show that the trace norms of these errors sum to at most
$$
                   C(s_H+\sqrt z)+O(\Delta/H)A                   \tag{F8}
$$
when $\Delta/H$ is small. This will prove (F3) by absorption, since $\|U^{-1}\|$ is bounded. The remaining $H$ are bounded with width bounded below, covered by the elementary trace bound.

For each row $i<H$ the portion $j\ge2H-i$ obeys
$$
           \|D_{i,\ge2H-i}\|_{\ell^2}\le3^{H-i} A.
$$
This follows by backward induction using the three normalized terms of (F5), each having coefficient at most one. In each term the smaller index increases, the total does not decrease, and the other index is just translated by a fixed offset along the row. Rows of the high block have norm at most $A$. Multiply this portion of the cross block on the left by $V$ and on the right by $U^*$. Bound by a sum of rank-one trace norms. Each $V_{a,i}$ with $a=i+2p\ge H$ has modulus at most $C(C'\Delta/H)^p$ by factorials, and at most $2p$ positions occur at each $p\ge1$. Thus the total cost is $O(\Delta/H)A$.

For what remains, it suffices to sum absolute entries of the double-low term and the part of $V D_{<H,\ge H}$ with $i+j<2H$ before right multiplication. In both cases put $i=a-2p$, $j=b-2q$, $a,b\ge H$, taking $q=0$ for the unmultiplied high index. Write
$$
 N=p+q,\quad t=\lfloor(a+b-2H)/2\rfloor,\quad
 r=\lfloor(i+j)/2\rfloor=H-N+t<H .
$$
Then $0\le t<N$, and there are $O(N^2)$ pairs $a,b$ per $p,q$. By (F6) and §2.2,
$$
 |D_{ij}|\lesssim 3^{N+t}(s_r+\sqrt z).
$$
The $R$ entries contribute at most $C7^{-N}\sqrt{s_a s_b/(s_i s_j)}$. For the $\sqrt z$ term the square root is at most $(C'\Delta/H)^N$ and the sum is $O(\sqrt z)$. For the other term we have
$$
 \sqrt{\frac{s_a s_b}{s_i s_j}}\,\frac{s_r}{s_H}
 \le 2^N\left(\frac{\Delta}{2H}\right)^t.
$$
Indeed bound the square roots of falling factorials as in (F7). Of the $N$ factors in $(a)_{\downarrow p}(b)_{\downarrow q}$ keep initial segments of total length $N-t=H-r$, whose product dominates $(H)_{\downarrow H-r}$. Each remaining factor is at least $H/2$. Thus the sum for $s_r$ costs at most $C s_H\sum_{N\ge1}(N+1)^3(6/7)^N$, proving (F8) and (F3).

## 3. Inverting the full mean and attaining the bound

Test (F2) with $D=\sum_{n=1}^m u_n D_n$. Put $H_j=\min(a_j,h)$, $d_j'=a_j-H_j$, $M_j=M_{j,H_j}$ and $y_j=\operatorname{tr}M_jD$. By (F3),
$$
       |y_j|\lesssim\frac{\sqrt j}{1+d_j'}(s_{H_j}+\sqrt z).
$$
Exactly as in B4 §3 let $Q_{jn}=\operatorname{tr} M_j b_n$, and write the positive-index Fourier matrix as $B=D_0 E D_0$, $D_0=\operatorname{diag}(\sqrt{S_j})$. The upper unit triangular $Q$ now has entries bounded by $C\sqrt j$ by Hilbert–Schmidt pairing. Thus $D_0^{-1} Q D_0$ still has uniformly bounded leading inverses. Indeed above the diagonal its entries at $j,j+2p$ are at most
$$
 C\sqrt j\,(\Delta/2)^p\sqrt{j!/(j+2p)!}.
$$
The strict upper row and column sums on indices $\ge J$ are $O(1/\sqrt J)$, and likewise for the cut across $J$ by splitting rows at $J/2$. Invert the fixed initial block by triangularity and the tail by a Neumann series. The leading section through $m$ of $(D_0^{-1} Q D_0) E$ differs from the product of leading sections by $O(1/\sqrt m)$, hence has uniformly bounded inverse by B1 §2. The measured vector is the leading section of $Q B$ applied to $u$. Consequently
$$
 |u_m|\lesssim \frac1S\sum_{j\le m,\ j\equiv m\ (2)}
                   \sqrt{S/S_j}\ |y_j| .                          \tag{F9}
$$
All terms from $\sqrt z$ and the terms with $a_j\ge h$ together cost $O(\sqrt{mz}/[(1+d)S])$, since $(1+d)/(1+d_j')\le1+m-j$ and the factorial ratios are summable with that factor. For the other terms use
$$
 \sqrt j\, s_{a_j}/\sqrt{S_j}\asymp j^{1/4}
 \begin{cases}1&j\text{ even},\\ \sqrt{j/\Delta}&j\text{ odd},\end{cases}
$$
by the central binomial estimate. Their sum after the factor in (F9) is at most $C m\sqrt m\, s_l/S$. This is covered by the same bound since $d\ge1$ and $\sqrt z/s_l\ge s_h/s_l\ge (m/\Delta)^d\gtrsim m(1+d)$.

Finally, (F9) for all (F2) implies existence of a bounded Hermitian observable with the required pairings and objective within the asserted order. Indeed take the closure in $\mathbb R^m$ of the responses of the unit ball of the objective on all bounded Hermitian operators. Its polar is exactly (F2), so the assertion follows by finite-dimensional separation and approximation. Arbitrarily small residual errors can be corrected with (L5) for each fixed $m,\Delta,z$. Average with the signed reflection for parity. The resulting $K$ has $\|K\|\lesssim\sqrt m/S$ in our range. Compress to degrees $\le6m$. Its point norm increases by at most $C\|K\|\Delta^{6m+1}/(6m+1)!$ by Taylor orthogonality, and each constraint changes by at most the same order. Repair them with (L5). The total extra cost is $o(1)$ even with a multiplier $C m\sqrt m/S$ on the error, by the explicit factorials. This proves the upper bound in (F1) in the original finite program and completes the reduction.

