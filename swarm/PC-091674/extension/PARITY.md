# The angular assignment for an odd total degree

**Theorem 31. Proved.** In the model of [B12](SECTORS.md) there is a uniform formula for the optical count of **each** disk coordinate, closing the width factor in (Z2). Keep its meaning of $\equiv_p$, allowing multiplicative powers of $m$ only. For integers $0\le r\le j$ put
$$
     V(j,r)=j!(2/\Delta)^j\binom jr,\qquad
     V_*=\max_{r+s=q}\min\{V(l,r),V(k,s)\},
$$
where $q=(m-h)/2$, $l=\lfloor m/2\rfloor$, $k=m-l$, $0\le r\le l$, $0\le s\le k$. Write $W=m!\binom m q/\Delta^m$. Uniformly in $0<\Delta\le1/4$,
$$
      \boxed{\displaystyle
               \eta_Q n_Q \equiv_p W^2(V_*^{-2}+z).}              \tag{Z15}
$$
The same result holds for any nonempty subset of a degree with the **maximum of the right sides**. For even $m$, $V_*^2\equiv_p W$. For odd $m$ the answer can lie strictly between the two clean scales $W$ and $W/\Delta$ by exponential factors. [B14](RINGS.md) refines the camera law.

In this optimization the signed angular orders on the two factors are $l-2r,k-2s$. One of them may be negative even for a positive target order. When the support is extremely small and $m$ is odd, it can be worth allocating the angular powers very unevenly to take advantage of both dark modes.

### The odd-width transition

For $m$ odd let $q/m\to t\in[0,1/2]$ and $\log(1/\Delta)/m\to b\in[0,\infty)$. In the clean case
$$
 \begin{aligned}
 \frac1m\log\frac{\eta_Q n_Q}{W}
        &\longrightarrow \Phi(t,b),\\
 \Phi(t,b)&=b+H(t)-\max_{0\le x\le 2t}
                    \min\{H(x),2b+H(2t-x)\}.                      \tag{Z16}
 \end{aligned}
$$
Here $H$ is binary entropy in nats. Indeed the base scale of the first factor in $V_*$ is $l!(2/\Delta)^l$, and the second base is larger by $2k/\Delta$. Apply Stirling uniformly to the binomials at $x=r/l$ and $s/k=2t-x+o(1)$. The mesh tends to zero on the limiting interval and the entropy is continuous at the endpoints. Also $m!/(2^{2l}l!^2)$ has only polynomial size, with reciprocal of polynomial size. This proves the formula.

For $0<t<1/2$ and $b>0$ one has **$0<\Phi(t,b)<b$**. The minimum is bounded above by the average, at most $b+H(t)$ by concavity. Equality would require $x=t$ by strict concavity and equality of the two entries, impossible at $b>0$. Conversely the minimum increases from $H(t)$ for $x$ slightly larger than $t$. At $t=0,1/2$ the limit is $b$. This is an exponential effect on top of the binomial term in B12. At fixed or polynomially shrinking widths it vanishes to this precision.

## 1. Reduction to very small widths

By the binomial convolution formula and the central binomial estimate,
$$
          c m^{-C}\Delta^{e_m}W\le V_*^2\le C m^C W .              \tag{Z17}
$$
For the upper bound square the minimum using the product and $\binom lr\binom ks\le\binom m q$. For the lower bound take $r=\lfloor q/2\rfloor$, $s=\lceil q/2\rceil$. These binomials differ by a polynomial factor and their product is within a polynomial of $\binom m q$. For example, the largest summand of the convolution is attained within two of $r$ by the successive ratio $(l-r)(q-r)/[(r+1)(k-q+r+1)]$. Adjacent positive ratios and reciprocals cost at most $(m+1)^2$. The two full $V$ factors for this split differ by at most $C m^C\Delta^{-e_m}$. This proves the claim, including bounded small degrees after adjusting constants.

For $\Delta\ge m^{-B}$ with any fixed $B$, (Z2) and (Z17) prove the result. Hence for the rest of the proof take $\Delta<m^{-B}$ with an absolute $B$ sufficiently large for the finitely many polynomial estimates below. Their exponents are independent of $B$. We will use the fact that $\Delta m^C\le m^{-A}$ for any of the fixed powers $C,A$ required, by choosing $B$ after those estimates.

## 2. A common finite system for both directions

Project the plane-wave kernel $\exp(-i_{\rm imag}\Delta v\cdot u)$ on disk polynomials through $6m$ in both variables. Write the projected wave as $\widetilde e(u)$, with pupil variable $v$. Uniformly on both disks the error is at most
$$
                  C m^C\Delta^{6m+1}/(6m+1)!=o(W^{-2}).
$$
Indeed the Taylor polynomial lies in the retained space, and each projection costs at most a polynomial factor in sup norm by the dimension and Zernike sup bound. This also bounds errors of state integrals in trace norm up to a constant. Below all Zernikes use the complex convention of B12. Index a disk polynomial by $(i,r)$, $0\le r\le i$, for the signed angular order $i-2r$. Use $B(i,r)=\binom ir$. The two choices $r,i-r$ give conjugate modes with the same binomial.

In each signed angular order factor the principal block of (Z7) at $\delta=\Delta$ by leading elimination. On the full finite system this gives
$$
  \widetilde e(u)=\sum_{\alpha=(i,r)}
                 \lambda_\alpha\, w_\alpha\, F_\alpha(u),\qquad
       \lambda_\alpha=\frac1{(i+1)V(i,r)}.                        \tag{Z18}
$$
The pupil columns $w_\alpha$ have uniformly bounded synthesis and inverse on the retained space. The object amplitudes have the form
$$
         F_{i,r}=Z_{i,i-2r}+
          \sum_{\substack{a\ge1\\i+2a\le6m}}
                 e_{i,r,a}\,Z_{i+2a,i-2r},\qquad
          |e_{i,r,a}|\le(C\Delta^2)^a .                          \tag{Z19}
$$
Their Gram matrix under normalized area has eigenvalues bounded above and away from zero. Here the column wave uses the conjugate angular function on the pupil so the object order is as displayed.

To verify these assertions, in $E=X Z X^\top$ of (Z7) the entries across a distance $2a>0$ are bounded by $C(\Delta/2)^a/a!$ by summing the common tail. This bound up to an absolute constant also holds for the Euclidean norm of column $i+2a$ restricted to rows through $i$, by summing the previous bounds at larger distances. The unit upper elimination row from $i$ to $i+2a$ is obtained by applying the last row of the leading inverse through $i$ to that column segment, so the same bound applies. The lower factor has the transposed estimate by symmetry. The pivots have modulus bounded above and below by the uniform leading inverse and Schur bounds of B12. Conjugating the lower and upper factors by $D,D^{-1}$ respectively gives an extra factor $\sqrt{\lambda_{i+2a}/\lambda_i}\le\Delta^a$ by (Z8). This gives (Z19), with the pivots included in the pupil columns. The triangular off-diagonal row and column sums tend to zero. Hence the two conditioning assertions follow by a geometric series. This proof retains an extra power of $\Delta$ per shift that would be lost by merely bounding the elimination row by a constant.

### Product estimate

For two signed indices $(i,r),(j,s)$ take their sum angular order to be $h\ge0$. The negative case follows by conjugation. Let $m'$ be a possible output degree of this order and $q'=(m'-h)/2$. For unshifted normalized Zernikes with $i+j=m'+2d$, $d\ge0$, we have
$$
 \left|\int Z_{i,i-2r} Z_{j,j-2s}\overline{Z_{m',h}}\,d\lambda\right|
       \le m^{C(1+d)}\,\frac{B(i,r)B(j,s)}{B(m',q')}.             \tag{Z20}
$$
All degrees in use are at most $12m$. At $d=0$ the exact coefficient is
$$
   \sqrt{\frac{(i+1)(j+1)}{m'+1}}\,
                           \frac{B(i,r)B(j,s)}{B(m',q')}.          \tag{Z21}
$$
It is zero for $d<0$. Indeed each step down by two in a radial polynomial costs at most $m^C$ relative to its leading coefficient, by the coefficients in the Rodrigues formula in B12. Explicitly the coefficient at $u^b$ of its $P_n(u)$ is $(-1)^{n-b}\binom nb\binom{n+h+b}{n}$ for the appropriate absolute angular order. Only terms within $d$ steps of the top can contribute by orthogonality. In (Z6) each of the at most $d$ raising steps from the matched moment costs at most $m^C$ by its factorials. Multiplying and summing proves (Z20), with the leading term giving (Z21).

For shifted products from (Z19), let $a,b$ denote the two shifts, $p=a+b$. Whenever the term contributes we have
$$
       r'= (i+j-m')/2,\qquad d=r'+p\ge0 .
$$
Its absolute coefficient in the target, including the shift multipliers, is bounded by
$$
               m^{C(1+p+d)}\Delta^{2p}
                    \frac{B(i,r)B(j,s)}{B(m',q')}.              \tag{Z22}
$$
This follows by $B(i+2a,r+a)/B(i,r)\le m^{C a}$, and likewise on the other side. There are only polynomially many terms.


## 3. Converse by an angular allocation inequality

For indices with signed orders summing to $h$, set
$$
        M(i,r;j,s)=\min\left\{
         \frac{(\Delta/2)^i}{i!}B(j,s),\
         \frac{(\Delta/2)^j}{j!}B(i,r)\right\}.
$$
If $i+j=m$, then $r+s=q$, and
$$
      M(i,r;j,s)\le m^C M_*,\qquad
      M_*=\max_{r+s=q} M(l,r;k,s)
                    =\frac{\binom m l}{2^m}\frac{B(m,q)V_*}{W}.
                                                                    \tag{Z23}
$$
For proof, interchange the indices if necessary to have $i\le l$. The log of $M$ up to $O(\log m)$ is a concave function of the two degree and binomial-index pairs on the feasible real domain. Indeed replace $\log B(j,s)$ by $jH(s/j)$ with its continuous value at zero, and $\log i!$ by $i\log i-i$. The first is concave by the perspective inequality (take the convex weights proportional to the degrees in the entropy average). The second is convex. The minimum of the two resulting concave expressions is concave and symmetric under interchanging the pairs. Interpolate the allocation with its interchange to reach degrees $l,k$. Rounding the remaining binomial indices to neighboring feasible integers changes the binomial log costs by $O(\log m)$ even at endpoints, by the entropy formula or adjacent ratios. There is no rounding of the degree multiplying $\log\Delta$. This proves the first inequality and substitution proves the last identity.

More generally take output $m'=m$ and $r',d,p$ as in (Z22). We claim
$$
    M(i,r;j,s)\Delta^{2p}
            \le M_* m^{C(1+d+p)}\Delta^{d+p}.                    \tag{Z24}
$$
To see this, each mode contains $r$ or $s$ powers of one orientation and $i-r$ or $j-s$ of the other. If $r'<0$ add $-r'$ powers of the first kind to one mode, the same number of the other kind to the other mode. This reaches total $m$ at the same signed order. If $r'>0$ and both $i,j\ge r'$, remove $r'$ powers from each mode so that $r'$ of each kind in total are removed. This is possible because the totals of both kinds are at least $r'$. More explicitly the achievable number of first-kind removals runs through the integer interval with endpoints
$$
       2r'-\min(i-r,r')-\min(j-s,r'),\qquad
                               \min(r,r')+\min(s,r'),
$$
which contains $r'$. In either case both new degrees are the old degrees minus $r'$. The factorials and binomials change by at most $m^{C|r'|}$ and the old power of $\Delta$ contributes the ratio $\Delta^{r'}$. Apply (Z23) and $2p+r'=p+d$. For $r'=0$ use (Z23) directly. If $i<r'$ then $j\ge m+r'$ and the second term in $M$ is at most $(\Delta/2)^j 2^i/j!$. Compare with $M_*\ge(\Delta/2)^k/k!$. This proves the claim also in the exceptional case, or with the indices reversed.

Now choose $G$ equal to the single normalized real Zernike target. Use the positive pair of B12 §2 with this $G$ and the compressed waves (Z18), postponing the negligible approximation error. The negative state dominates a fixed constant times
$$
            \sum_\alpha \lambda_\alpha^2
                              |w_\alpha\rangle\langle w_\alpha|
$$
by the uniform component and conditioning of the $F_\alpha$. For each pair define
$$
       J_{\alpha\beta}=\int F_\alpha\overline{F_\beta}G\,d\lambda .
$$
Then
$$
  \min(\lambda_\alpha,\lambda_\beta)|J_{\alpha\beta}|
                                  \preceq V_*/W .                 \tag{Z25}
$$
Indeed reverse the signed order of the conjugated mode, which leaves its binomial unchanged. Nonzero terms must satisfy the angular rule already used, up to a simultaneous reversal. Multiply (Z22) by the smaller $\lambda$. Its binomial product times that $\lambda$ is at most $M(i,r;j,s)$. Equations (Z23)–(Z24) give (Z25) because $m^{C(d+p)}\Delta^{d+p}\le1$ for the chosen width range.

For completeness factor the Hermitian contrast
$$
        \sum_{\alpha,\beta}\lambda_\alpha\lambda_\beta
              J_{\alpha\beta}|w_\alpha\rangle\langle w_\beta|
$$
in the form (8) of A1. For each unordered pair put a constant times the larger-$\lambda$ column $\lambda_\alpha w_\alpha$ in the first factor, dividing also by the square root of the number of modes to allow repeated columns. Put the other column times the conjugate coefficient $J_{\alpha\beta}$ with compensating scalars in the companion. Use half the coefficient on the diagonal. The first state part is dominated by the negative state, so append its positive remainder with zero companion. By (Z25) and only polynomially many columns the squared companion norm is $\preceq (V_*/W)^2$. Returning to normalized states changes either density by $o(W^{-2})$ in trace norm, including the original projection error. One may equivalently rescale the factorization by the negative normalization and put the small scalar discrepancy into the remainder. B2 §3's purified testing argument proves the lower bound $W^2/V_*^2$ up to polynomial factors. The $z W^2$ term already follows from B12. This converse is against joint measurements.

## 4. Attainment with an inverse at fixed angular order

Use each degree $u\le m$ with angular order $h$, $m-u$ even and $u\ge h$. At $u=0$ use the known mass. Use $W_u,V_{*,u}$ for the stated scales at degree $u$ and the same $h$. For $u>0$ choose a maximizing allocation $(i,r),(j,s)$ in its definition, with degrees $\lfloor u/2\rfloor,\lceil u/2\rceil$. Use the two pupil amplitude functionals synthesizing $F_{i,r}$ and $\overline{F_{j,s}}$ in (Z18). Their norms are bounded by $C/\lambda_\alpha$ and $C/\lambda_\beta$ by the bounded column inverse. Their point amplitudes are polynomially bounded by (Z19). Form the Hermitian product for the real or imaginary part, with normalization divided by (Z21). Equivalently use the complex response and read both parts in separate settings. The optical operators $K_u$ obey
$$
     \|K_u\|\preceq W_u,\qquad
     \sup_{|x|\le\Delta}\|K_u e_x\|\preceq W_u/V_{*,u}.             \tag{Z26}
$$
For the first bound divide the product $V(i,r)V(j,s)$ by $B(i,r)B(j,s)/B(u,(u-h)/2)$ and use $2^u/\binom ui\le C\sqrt{u+1}$. For the second divide also by the smaller $V$ since only the larger inverse amplitude norm is needed in the point rms. The suppressed factors $i+1,j+1$ are polynomial. The wave replacement error for all these tests after normalization is $o(W^{-1})$ in mean and point norm, by (Z18), $\|K_u\|\preceq W_u\le W$ and the explicit $6m$ factorial tail. In particular it can be bounded by $e^{-3m\log(m/\Delta)}$ for large $m$.

Consider the mean map in this one signed angular order using the compressed waves. From the target coefficients up to $m$ its matrix is identity plus $E$. For $u,v$ in this list the following bounds hold, writing $q'=|u-v|/2$:
$$
 |E_{uv}|\le
      \begin{cases}
       m^{C q'},& v<u,\\
       m^C\Delta^2,& v=u,\\
       (m^C\Delta^2)^{q'},& v>u .
      \end{cases}                                                 \tag{Z27}
$$
The last bound also applies to the unobserved coordinates $m<v\le12m$ of the same angular order. No other order occurs by rotational symmetry. To verify the inequalities use (Z22) with output $m'=v$, dividing by (Z21) at $u$. The remaining binomial ratio $B(u,(u-h)/2)/B(v,(v-h)/2)$ is bounded by $m^{C q'}$ by adjacent factorial ratios. For $v<u$ we have $d=p+q'$ and sum the series in $(m^C\Delta^2)^p$. For $v>u$ start at $p=q'$ with $d=p-q'$. For $v=u$ the term at $p=0$ is exactly one and the rest start at $p=1$. The mass row when used has zero errors. Complex coefficients apply directly to the complex means, with real target combinations taken at the end.

The geometric sums in (Z27) have constants independent of the width threshold exponent $B$ once this is large enough. Also
$$
    W_{u-2}/W_u\le C\Delta^2,\qquad
    (W_{u-2}/V_{*,u-2})/(W_u/V_{*,u})
                               \le m^C\Delta                    \tag{Z28}
$$
when $u-2\ge h$. Indeed remove one power from each of the two factors in a maximizing allocation at $u$, removing one of each kind in total, as in (Z24). Both degrees decrease by one, preserving the required split. Each $V$ loses at most a factor $m^C/\Delta$. This proves the second bound using the first. The same estimates hold for the final step to the known constant, with the scales set to one.

Choose $M_0=m^{C_0}$ with $C_0$ much larger than all the polynomial exponents in (Z27)–(Z28). Conjugate the matrix by $\operatorname{diag}(M_0^{-u/2})$ on the left and its inverse on the right. The strict lower entries have row sums at most $\sum_{j\ge1}(m^C/M_0)^j$, and upper entries at most $\sum_{j\ge1}(m^C M_0\Delta^2)^j$. The resulting error norm is less than $1/2$ by taking the fixed width exponent $B$ sufficiently large after $C_0$. Thus the inverse exists and in its top-degree row the absolute weights on settings $u\le m$ are at most $2 M_0^{(m-u)/2}$.

By (Z28), summing the two bounds in (Z26) with these weights costs at most the respective top-degree bounds up to polynomial factors. For $v>m$ the weighted sum of (Z27) is at most $C(m^C\Delta^2)^{(v-m)/2}$ by the same series. Its integrated bias is $o(m^{-3})$ by the point bound on Zernikes. The errors of the wave replacement also remain negligible since $M_0^{m/2}e^{-3m\log(m/\Delta)}=o(m^{-3})$ by our choice of $B$. Consequently the resulting observable has the required mean and point rms. As in B12, known noise adds at most a constant times $z$ times the squared operator norm, up to polynomial factors. Use B2's spectral coarsening or all the polynomially many spectral values in P. The point calibration proof of B12 §5 applies here too, using the measurement of the weighted sum itself and the degree-$6m$ pupil space. This proves (Z15), completing the width refinement.


**Independent finite checks.** The script sector_checks.py tests (Z21) by direct polynomial integration, and checks (Z17), (Z23), (Z28) by exact enumeration through degree 40 at three width scales. It counts cases where the optimal allocation strictly improves on both near-equal splits of the binomial indices. These checks illustrate the proof and are not used to infer the asymptotics.
