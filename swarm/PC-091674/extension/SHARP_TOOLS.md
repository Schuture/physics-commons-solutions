# Technical lemmas for the sharper one-dimensional results

**Proved.** This file gives the needed finite-section arguments explicitly. It uses the scaled Fourier idea, Legendre to Chebyshev conversion and separate-cutoff mode synthesis of the supplied ideal calculation. The weights here are chosen for *both* a signal variance and an operator norm. The two contrast bounds in (L6), the small-width transition argument and the endpoint regularization in [SKY.md](SKY.md) are important when noise is included.

## 1. Notation

Use the 1D model of THEORY. In this file and its applications $\lesssim,\asymp$ mean inequalities up to fixed multiplicative factors, uniform in $0<\Delta\le1/4$ and all sufficiently large $m$. Put
$$
 \begin{gathered}
 s_j(u)=(u/4)^j/j!,\quad s_j=s_j(\Delta),\quad d_j=\sqrt{s_j},\quad
 S_j=s_j(2\Delta),\quad S=S_m,\\
 a_j=\lfloor j/2\rfloor,\quad b_j=\lceil j/2\rceil,\quad
 P_j^*=d_{a_j}d_{b_j},\quad l=a_m,\quad k=b_m,\quad A=s_k^{-1}.
 \end{gathered}
$$
Here $a_j,b_j$ are **indices**, not polynomials. $P_j^*$ in this file denotes a scale. We will write $L_j$ for normalized Legendre polynomials under uniform probability $\lambda$ on $[-1,1]$, $\nu$ for arcsine probability, $C_0=1$, $C_j=\sqrt2 T_j$ for $j>0$. Define
$$
 D_j=\int |e_{\Delta u}\rangle\langle e_{\Delta u}| C_j(u)\,d\nu(u).
$$
All these operators are trace class. Stirling and a central-binomial estimate give
$$
 (P_m^*)^2=s_k s_l=2^{-m}\binom mk S\asymp S/\sqrt m .
$$
Ratios of successive $s_j$ equal $\Delta/(4j)$ from $j-1$ to $j$. Ratios of $P_j^*$ two steps apart are $O(\Delta/j)$ for $j\ge2$. All these scales decrease at least geometrically. The coefficients of $L_j$ in the $C_i$ basis are uniformly bounded, and the diagonal ones are at least 1. In fact expand the generating function of ordinary Legendre polynomials in the two factors $(1-ze^{\pm i\theta})^{-1/2}$ at $u=\cos\theta$. Each exponential coefficient at degree $j$ is $h_i h_{j-i}$ with $h_i=4^{-i}\binom{2i}i\lesssim(i+1)^{-1/2}$. Normalization preserves boundedness. The diagonal equals $\sqrt{2(2j+1)}h_j$ for $j\ge1$, at least one by the successive ratio and limit.

## 2. Fourier scaling

For $(\sigma,p)=(\lambda,L)$ or $(\nu,C)$ and $0<u_0\le1/2$ let
$$
 B_{ij}=\iint p_i(t)e^{\pm i u_0 t x} C_j(x)\,d\sigma(t)d\nu(x),
 \qquad D=\operatorname{diag}(r_j),\quad r_j=\sqrt{s_j(u_0)}.
$$
Then $B=D E D$ where $E$ is bounded and all its finite principal sections have uniformly bounded inverses. Even after inserting arbitrary unit row phases this holds. Entries of opposite parity vanish. To see it let $\kappa_i$ be the leading coefficient of $p_i$ and $M_{il}=\int p_i(t)t^l\,d\sigma(t)$. $M_{ii}=1/\kappa_i$ and
$$
 M_{i,i+2h}/M_{ii}=\frac{(i+2h)!}{i!\,4^h h!(i+\alpha)_h},
 \quad \alpha=3/2\ (\lambda),\quad \alpha=1\ (\nu),
$$
where $(y)_h$ is the rising factorial. This follows by Rodrigues integration by parts followed by the beta integral, or by the cosine power expansion for $\nu$. Set $\Lambda^\sigma_{ii}=2^i/\kappa_i$. These and their inverses are bounded by the leading coefficients already used. For $Z_{ii}=(\pm i_{\rm imag})^i$, the exponential series gives
$$
 E=\Lambda^\sigma X^\sigma Z (X^\nu)^\top\Lambda^\nu,\qquad
 X^\sigma_{i,i+2h}=
 \frac{(u_0/4)^h\sqrt{(i+2h)!/i!}}{h!(i+\alpha)_h}
 \le \frac{(u_0/2)^h}{h!}
$$
and other entries of $X$ are zero. Use $(i+2h)!\, i!/(i+h)!^2\le\binom{2h}h\le4^h$. The middle product differs from $Z$ in maximum absolute row and column sums by at most $e^{u_0}-1<1$, including on principal sections. This proves the assertion. Also the last diagonal entry of the inverse of any principal block is bounded away from zero: its reciprocal is a scalar Schur complement bounded by the same estimates on the smaller block.

For the pupil case $u_0=\Delta$, negative sign, there is the factorization
$$
 B=L\,\operatorname{diag}(\omega_j s_j)\,U,\quad
 |\omega_j|\asymp 1,                                               \tag{L1}
$$
where here $L$ denotes a lower unit triangular matrix, $U$ upper unit triangular, both parity preserving and bounded with bounded inverses. Indeed eliminate $E$ without pivoting. All Schur complements after a leading block are uniformly bounded from the preceding estimates. Each scalar pivot is bounded away from zero by the corresponding leading inverse. Thus all entries of the triangular factors are bounded. The same is true for their inverses, by the last row or column of the inverse leading section multiplied by its last pivot. Conjugating the lower factor by $D$ and the upper by $D^{-1}$ inserts $d_j/d_i$ at distance $j-i\ge0$ from the diagonal. The resulting matrices have summable rows and columns. These finite computations agree entrywise on nested sections and give (L1).

## 3. A balanced set of functionals

For each degree $j$ choose $v_j$ with conjugate coordinates in the pupil Legendre basis given by row $j$ of the inverse leading section $B_{[j]}^{-1}$ times $\alpha_j$, where $[j]=0,\ldots,j$, $\alpha_0=1$ and $\alpha_j=1/\sqrt2$ otherwise. Set
$$
 F_j(u)=\langle v_j,e_{\Delta u}\rangle
   =T_j(u)+\sum_{r\ge1} e_{jr}(d_{j+2r}/d_j)T_{j+2r}(u),
 \qquad \|v_j\|\lesssim s_j^{-1}.                                 \tag{L2}
$$
They are real by parity. By (L1) the row of $C$ coefficients is exactly $\alpha_j U_{j,\cdot}$. We need the following uniform bound. With $t=\Delta/2\le1/8$, let $u_1=t/2,\ u_r=t^r/r!$ for $r\ge2$, $q_0=1,\ q_r=1.4u_r$ for $r\ge1$. Then $|e_{jr}|\le q_r$ for $j\ge1$ and $\le 2 q_r$ for $j=0$. In fact the first off-diagonal at distance two in $X^\lambda$ is at most $t/2$ by $\sqrt{(i+1)(i+2)}\le i+3/2$, and in $X^\nu$ at most $t/\sqrt2$. Thus the absolute off-diagonal sums are at most $0.071$ and $0.097$ respectively by the exponential series. The middle product in §2 differs from $Z$ in row sum by less than $0.18$. Its entries from rows at most $j$ to column $j+2r$ have modulus at most $1.097u_r$ by triangularity. Inversion of the leading block costs at most $1/0.82$ in maximum row sum. The remaining Chebyshev normalizations give the factor 2 only at zero. In particular $\sum_{r\ge1} q_r<0.1$, and $\|F_j\|_\infty\lesssim1$.

For $j\ge1$ use the rank-at-most-two spectral observable
$$
 O_j=\tfrac12\gamma_j(|v_{a_j}\rangle\langle v_{b_j}|
                     +|v_{b_j}\rangle\langle v_{a_j}|),
 \qquad \gamma_1=1,\quad\gamma_j=2\quad(j\ge2).
$$
Then its point mean $f_j=\gamma_j F_{a_j}F_{b_j}$ obeys
$$
 \sup_{|u|\le1}\|O_j e_{\Delta u}\|\lesssim s_{b_j}^{-1},
       \qquad \|O_j\|\lesssim (P_j^*)^{-2}.                        \tag{L3}
$$
We record a scaling of its exact response map on the nonconstant moments $h_i=\int T_i\,d\mu$:
$$
 G_{ji}=(P_j^*/P_i^*)[T_i] f_j,\qquad i,j\ge1,\qquad
 \|G-I\|_\infty<1/2 .                                             \tag{L4}
$$
Here and in (L4) the matrix norm is maximum absolute row sum. In the leading product the extra nonconstant term is only $T_1$ for odd $j\ge3$, scaled by at most $P_3^*/P_1^*=d_2\le1/(16\sqrt2)$. For corrections with shifts $r,s$ and $r+s>0$ the product indices are at most $a_j+b_j+2r+2s$. For either positive output index $i$ the extra factor
$$
 \frac{d_{a_j+2r}d_{b_j+2s}}{P_i^*}\le1
$$
by log concavity (the most balanced product is largest) and monotonicity. The two possible Chebyshev terms cost at most $2\sum_{r+s>0}q_r q_s<0.42$ in total. At $a_j=0$ use $\gamma_1=1$ to absorb the exceptional factor. This proves (L4). The same bound with right side some constant $<1$ holds after multiplying entries by $R^{i-j}$ for some absolute $R>1$ close to one, since the positive shifts cost at most $R^{2(r+s)}$ and the majorant converges at every fixed $R$. The leading inverses, including a single parity at a time, are bounded in these two norms. All responses and functionals here use the physical, unblurred pupil.

### Applying the map

Truncate at degree $n$ and consider the leading block on $1,\ldots,n$. After subtracting known constant coefficients, invert $G$ with the indicated scales and apply the Legendre conversion. Use this also with a single parity. For a target coefficient at $i$ in Chebyshev coordinates the multiplier on setting $j$ is $(G_{[1,n]}^{-1})_{ij}P_j^*/P_i^*$. In a parity ending at $h=n$ or $n-1$, the unmeasured tail induces error at most $C P_{h+2}^*/P_i^*$ by the row bound and $|h_i|\le1$. The sum of these errors times $\sqrt{n-i+1}$ is $O(\Delta/n)$ by geometric decay. This weight suffices for Legendre conversion by §1. If including one extra Legendre output built from the lower inputs, increase the weights to $\sqrt{n-i+2}$.

In the same weighted sum, the total costs, summed also over settings with absolute multipliers, for the two norms in (L3) are respectively
$$
 \lesssim s_{b_n}^{-1},\qquad \lesssim (P_n^*)^{-2}.                \tag{L5}
$$
Indeed in a parity ending at $h$, $P_j^*/s_{b_j}$ is nondecreasing (1 or $\sqrt{4 b_j/\Delta}$), and $1/P_j^*$ is increasing. In the row for $i$, the bounds are $C(P_h^*/P_i^*)/s_{b_h}$ and $C/(P_h^*P_i^*)$. Sum as for the bias. This proves (L5). In particular a single linear combination of the $O_j$ realizes **exactly** the functional with $\operatorname{tr}K D_i=\delta_{in}$ for $1\le i\le n$ and with both bounds (L5). Multiply the $T_n$ functional by $\sqrt2$ for this convention. A constant may be subtracted from the statistic after measurement.

For a vector reconstruction with per-setting root second moments $M_j$ and vector multipliers $w_j$, allocate with probabilities proportional to $\|w_j\|M_j$. The total variance times photon budget is bounded by $(\sum_j \|w_j\|M_j)^2$ by inverse probability weighting. In Poisson exposures use these proportions directly. This is the use of (L5) for a shared photon budget.

## 4. A contrast exposing the first noise threshold

The following is the key estimate for the onset of the count penalty. For every bounded Hermitian $K$ put $r(K)=\sup_{|u|\le1}\|K e_{\Delta u}\|$. There is a contrast
$$
 H=C_m+\sum_{1\le i<m}h_i C_i,\quad
 \sum_{i<m}|h_i|\lesssim\Delta/m,\quad
 D_H=\int |e_{\Delta u}\rangle\langle e_{\Delta u}| H(u)d\nu(u)
$$
of parity $m$ such that
$$
 |\operatorname{tr}K D_H|
 \lesssim s_k s_l\|K\|+\frac{\Delta}{m}s_k\,r(K),\qquad
 |\operatorname{tr}K D_H|\lesssim s_k\,r(K).                      \tag{L6}
$$
The second estimate follows in the same proof. It gives an independent ideal lower scale without appealing to a local Fisher bound.

Choose the lower coefficients to make $\int f_i H\,d\nu=0$ for all $1\le i<m$. Equivalently use the first $m-1$ rows of (L4) with input $P_i^* h_i$ and last input $P_m^*$. Orthogonality gives the common factor $1/\sqrt2$ for positive indices. By parity and the reweighted inverse of (L4),
$$
 |h_i|\lesssim (P_m^*/P_i^*) R^{-(m-i)}
$$
with some $R>1$. This implies the asserted sum. Define $J_{ij}=\int F_i F_j H\,d\nu$. By (L1)–(L2) the matrix $J$ is a diagonally rescaled $U H_{\rm mult} U^\top$, where $H_{\rm mult}$ is multiplication by $H$ in the $C_i$ basis. It has bounded operator norm. Opposite total parity entries vanish and $J_{a_n,b_n}=0$ for all $1\le n<m$. We have
$$
 |J_{ij}|\lesssim
     \frac{P_m^*}{d_i d_j}\, R^{-(m-i-j)}
       \quad\text{if }i+j\le m .                                \tag{L7}
$$
Indeed expand (L2) and multiply the two cosines. The positive Chebyshev index $t$ used by a term with shifts $r,s$ is at most $i+j+2r+2s$. As in (L4), $d_{i+2r}d_{j+2s}\le P_t^*$, and the factors $R^{2(r+s)}$ are summable against the majorant. The zero index drops out since $\int H\,d\nu=0$.

For clarity let $w_j$ now denote the $j$th column of the lower triangular factor in (L1), times $\omega_j/\alpha_j$. The exact amplitude expansion is $e_{\Delta u}=\sum s_j w_j F_j(u)$, with bounded synthesis map for $(w_j)$. It follows from (L1), uniformly by absolute convergence. Consequently
$$
 D_H=\sum_{i,j}s_i s_j J_{ij}|w_i\rangle\langle w_j|,
 \qquad \sum_i s_i^2\|K w_i\|^2\lesssim r(K)^2,
$$
the latter by $\|K B\|_{\rm HS}\le r(K)$ and bounded $U^{-1}$. Terms with larger index $j\ge k+1$ cost at most $C s_{k+1}r(K)$ in the trace pairing: for each such $j$ apply Cauchy–Schwarz to that row of $J$ and the sequence $s_i\|K w_i\|$, and sum $s_j$. Use symmetry to restrict to $i\le j$. The balanced entry $(l,k)$ and its transpose cost at most $C s_k s_l\|K\|$, or at most $C s_k r(K)$ by using $s_l\|K w_l\|$. The entry $(0,0)$ has not been forced to vanish. By (L7) its contribution is at most $C P_m^* R^{-m} r(K)$ at even order, and zero at odd order.

For the remaining entries $i\le j\le k$ use $s_i\|K w_i\|\lesssim r(K)$ on the smaller index. At even $m$ their gap $j-i$ is at least 2, at odd $m$ at least 3. The sum of $s_j|J_{ij}|$ is bounded by a constant times
$$
 P_m^* \sum_{i,j}(d_j/d_i) R^{-(m-i-j)}
 \ \lesssim\ s_k\,\Delta/m .
$$
Indeed all these entries have $i+j\le m$. For $j\ge k/2$ retain the last two or three factors of $d_j/d_i$, giving $(C\Delta/k)^{1}$ or $(C\Delta/k)^{3/2}$, respectively. At odd $m$ multiply by $P_m^*/s_k=\sqrt{4k/\Delta}$. The geometric weights sum uniformly since $m-i-j=2(k-j)+(j-i)-(2k-m)$. For $j<k/2$ use the same factors with $k$ replaced by 1 and absorb the powers of $k$ by exponential decay. To include $(0,0)$ at even order **uniformly even at extremely small width**, improve the displayed (L7) bound on it as follows. A nonconstant harmonic of $F_0^2$ requires a positive shift. From the proof of (L2), $q_r\le C\Delta (1/8)^{r-1}/r!$ for $r\ge1$. Thus one extra factor $\Delta$ is available on this entry, giving $C P_m^*\Delta R^{-m}r(K)$. This proves (L6). In particular using the original unadjusted $C_m$ instead of killing the lower balanced entries could miss the second, small term of the first inequality.

## 5. A contrast and a tail estimate at the camera scale

For later use, a contrast operator $D_j$ for $j\ge1$ has kernel at $z=(s-t)/2$ given by $\int e^{2i\Delta z u} C_j(u)d\nu(u)$. Use on **positive** indices the matrix $B$ of §2 at $u_0=2\Delta$, both measures $\nu$, with row phases $i_{\rm imag}^{-r}$ at row $r$. It is real by parity. Put $r_j=\sqrt{S_j}$, $I=1,\ldots,m$ and $J$ the tail. Then these kernels have expansions in
$$
 b_r(z)=i_{\rm imag}^r(C_r(z)-C_r(0)),\quad r\ge1
$$
with coefficient columns of $B$. The subtracted value accounts for the zero mass. Each kernel $b_r((s-t)/2)$ has rank at most $r+1$ as a pupil operator and bounded Hilbert–Schmidt norm, hence trace norm at most $C\sqrt{r+1}$. The expansions converge absolutely by §2, also for integration against general input laws.

Given a polynomial $\sum_{r\in I} x_r b_r$, put $v=B_{II}^{-1}x$. Its exact optical transform via $\sum v_jD_j$ has this polynomial as leading part and tail
$$
 y=B_{JI}B_{II}^{-1}x=D_J E_{JI}E_{II}^{-1}D_I^{-1}x,\quad
 |y_r|\lesssim\sum_{j\le m} r_r |x_j|/r_j ,                      \tag{L8}
$$
where $D_I,D_J$ here have diagonal entries $r_j$. At $x=e_m$, $|v_m|\asymp S^{-1}$ by the inverse pivot bound. Also $|v_j/v_m|\lesssim r_m/r_j$ at positive indices of matching parity. Thus there is a contrast with $C_m$ coefficient one, $\ell^1$ lower coefficients $O(\Delta/m)$ and
$$
                        \|D_H\|_1\lesssim\sqrt m S.               \tag{L9}
$$
Indeed sum the polynomial trace norms above weighted by the tail in (L8), then divide by $|v_m|$.

Conversely suppose $K$ has parity $m$ under pupil reflection and $\operatorname{tr}K D_j=\delta_{jm}$ on $I$. Then
$$
 \sum_{r>m}|\operatorname{tr}K D_r|
 \lesssim\frac{\Delta}{m}+\|K\|\sqrt m\, S_{m+2}.                 \tag{L10}
$$
Only matching parity matters. Replace the first $m$ transform coefficients of column $r>m$ by those of $B_{II}^{-1} B_{I r}$ on the input. Its $m$ entry is $O(r_r/r_m)$, by the same scaled block formula. The residual output on $J$ is given by the Schur complement $D_J(E_{JJ}-E_{JI}E_{II}^{-1}E_{IJ})D_J$, so the trace norm is bounded by $C r_r\sum_{j\ge m+2}\sqrt j\,r_j$ using parity. Sum over $r\ge m+2$ to obtain (L10).
