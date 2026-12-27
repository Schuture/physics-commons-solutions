# 4J. Zero Lyapunov exponent even with absolutely continuous centered diffraction

**Proved, with Sections 4K–4L.** One can remove the Bragg peaks from the positive answer in 4H for **layers of finite width**. For example fix any width $0<b\le 1/(5\cdot32)$ and any $\lambda>-1,\ \lambda\ne0$. We construct a stationary ergodic simple point process of intensity 32 with the following properties.

1. It has positive separation exceeding $b$, no periods almost surely, and independent continuous randomness conditional on a finite-range field, visible in the positions at positive density. Its centered diffraction is absolutely continuous on the whole line, and zero in an open interval $(-K,K)$.
2. With the indicated layers the Lyapunov exponent is zero on a whole interval $0<k<k_*$ and all conclusions of H4 hold there, including a uniform positive lower bound on sample power and purely absolutely continuous spectrum. The rule for the positions depends on the prescribed contrast. It works for **all** smaller frequencies simultaneously, with no change of the rule as $k$ varies in the interval.

This can be compared directly with Section 15.1, which gives the opposite answer even within the absolutely continuous diffraction class. As in 4H we distinguish sample power from ensemble-averaged amplitude. These laws retain a lattice of *inputs*. We make no assumption about absence of order detectable by arbitrarily high correlations.

There are three parts to the proof. We randomize groups of 32 positions with two exactly fixed moments. This keeps the leading diagonal and off-diagonal terms of (4H.2) identical from group to group. Two of the points are then moved slightly to achieve both the stealth condition and the bounded-transfer condition at once. Finally we adjust the distribution of the underlying labels so that the aggregate one-point density modulo a cell is flat. That adjustment is made by changing the law on the **unmoved** points. This avoids assuming that arbitrary changes of an intensity profile are compatible with the two wave constraints.

## J1. Positions before the two small corrections

Let $m=32$, $q=m-4=28$ and $\delta=0.03$. Number points in a unit cell by $i=0,\ldots,m-1$. Form the $m$ by $m$ matrix of characters on five bits. Its row $i$ is indexed by the binary string of $i$ bitwise exclusive-or $\lfloor i/2\rfloor$ (the reflected binary Gray code) and has entries $(-1)^{\text{binary dot product}}$ against the column strings. Denote by $v_i$ the three columns indexed by $1,2,4$, read in row $i$ and divided by $\sqrt3$. Let $r_i$ be the remaining columns except the constant, read in that row and divided by $\sqrt q$. These are unit vectors. By summing products of characters the columns are orthogonal, orthogonal to constants and have squared norms $m/3$ and $m/q$ respectively. For $i\ne l$, $|r_i\cdot r_l|\le4/q$. Consecutive strings including the wrap differ in one bit (on incrementing $i$ the initial run of ones and the next zero flip, so only one neighboring bit difference changes). Hence $|v_{i+1}-v_i|\le2/\sqrt3$.

In each cell $j$ use unit vectors $u_j\in\mathbb R^3$ and $w_j\in\mathbb R^q$, and a designated index $l_j$. We use a stationary finite-range field of uniform $u_j$ with $|u_{j+1}-u_j|\le0.1$. Here is a precise choice using Section 14.1. Use the same winning score, margin and uniform winning phase in dimension one, and put
$$
  z_j=2 F(\Delta_j)-1,\qquad
  u_j=(\sqrt{1-z_j^2}\cos\phi_{i(j)},\sqrt{1-z_j^2}\sin\phi_{i(j)},z_j).
$$
There is no phase increment here. At a tie use the south pole. The uniform law follows from the area element $d\phi\,dz$ and independence of phases and heights. The Lipschitz margin estimate in 14.1 bounds the change in $z_j$ by $C\tau$ at neighboring indices, and when the winner changes both heights $z_j$ lie within $C\tau$ of $-1$. This gives the required bound for a sufficiently small fixed $\tau$ and the finite dependence range in 14.1. Independently in each cell choose $l_j$ uniformly among the $m$ indices. The $w_j$ are conditionally independent given $u,l$, with conditional densities between $1/2$ and $3/2$ against uniform sphere probability. Section 4L will specify them. For now all vectors in the indicated ranges are allowed.

Suppress $j$ locally. Set
$$
   d_i=\tfrac12 v_i\cdot u+\delta\, r_i\cdot w,\qquad
   y_i=(i+1/2+d_i)/m .
                                                               \tag{4J.1}
$$
Exactly
$$
          \sum_i d_i=0,\qquad m^{-1}\sum_i d_i^2=1/12+\delta^2/q .
$$
Neighboring positions (including across a cell boundary) differ by at least $(1-1/\sqrt3-0.05-2\delta)/m>0.31/m$. The uncorrected extreme positions can cross the nominal cell cuts. Actual cuts can be taken at midpoints between successive groups, with a fixed margin of host space. Nominal-cut formulas always use the signed host factors of (15.1).

Among indices **other than $l$**, choose $a_+,a_-$ maximizing and minimizing $v_i\cdot u$ respectively, breaking ties by least index. There are four copies of each of the eight sign vectors, so
$$
      d_{a_+}-d_{a_-}\ge 1/\sqrt3-2\delta>0.51 . 
$$
Only these two points will move. Call them the two chosen points. As a function of the labels, treat their indices as additional discrete inputs. The choice can be discontinuous in $u$. Every construction conditional on $u,l$ below is uniform in the allowed indices, and all rules are measurable.

## J2. Coordinates for the two allowed motions

In cell $j$ let $C_j,B_j$ be small real parameters. Modify $d_i$ just at the two chosen points into $d'_i$ by
$$
        \sum_i d'_i=m^2 C_j,\qquad
        \sum_i(d'_i)^2=\sum_i d_i^2+m B_j .                    \tag{4J.2}
$$
Take the branch preserving the order of those two $d$ values. Given their new sum $H$ and new sum of squares $J$ use $(H\pm\sqrt{2J-H^2})/2$. This rule differs from the identity by $O(|C_j|+|B_j|)$, smoothly with uniformly bounded derivatives on a fixed small neighborhood by the strict lower bound just proved. Set $y_i'=(i+1/2+d_i')/m$ and $Y_i=y_i'-1/2$. Thus the mean of the $Y_i$ is $C_j$.

For a small $K>0$ fix the cutoff $\chi_K(t)=\chi(t/K)$ of Section 14. For any small sequence $B$ solve for $C$ by the contraction
$$
 C=-\sum_{n\ge2}\big[\chi_K(t)(-it)^{n-1}\big](D)
                             \frac{[Y^n]_i}{n!},               \tag{4J.3}
$$
where $[\,\cdot\,]_i$ is the mean across the $m$ points. Its right side and first derivatives in the bounded sequences have norms $O(K)$, by (14.5) and the bounded positions and derivatives in (4J.2). The same holds for any fixed number of derivatives by the factorials. This gives a solution $C=O(K)$ with those derivative bounds, using the geometric series of the linearization for each highest derivative. In particular, this includes derivatives with respect to any one $w_j$ in smooth local sphere coordinates with uniform bounds. All these operations at fixed $K$ are continuous at each output cell in the coordinatewise topology with the chosen indices included as discrete data. This follows by truncating the kernel series and contraction as in Section 1. The comb at $j+y'_{j,i}$ has the gap $(-K,K)$ after centering, by expanding as in (1.6), now with mean factor $m$. This is true for **every** choice of the small controls $B$.

In a nominal cell the zero-mass primitive $F$ used in (2.3) now subtracts $m\,dx$. Use oriented integrals as in Section 15.1. Its square integral is
$$
 \begin{split}
 \int F^2
  &=1/12+m^{-1}\sum_i(d'_i)^2-mb/6+m^2 b^2/12\\
  &=D_0+B_j,\qquad
 D_0=1/6+\delta^2/q-mb/6+m^2 b^2/12 .                        \tag{4J.4}
 \end{split}
$$
For points at the regular midpoints the integral is $1/12$ by one tooth of the primitive. Moving point $i$ gives derivative $-2 F^{\rm mid}(y'_i)=2d'_i$ with respect to its position. For layers replace each step by the ramp over $[-b/2,b/2]$. Relative to the midpoint value the step and ramp are $\operatorname{sgn}(x)/2-mx$ and $x/b-mx$ there. Integrating the square difference gives $-b/6+mb^2/12$ per point. As in (15.1) the resulting identities extend by the analytic length formulas.

## J3. Transfer estimates at a shrinking band

Use $p=k\sqrt{1+mb\lambda}$, $g=b\lambda/(1+mb\lambda)$, $W=-g p^2$, $\epsilon=g^2p^3$. Restrict $|p|\le K/4$. For functions of $p$ here, a scaled order-$s$ bound means a supremum bound on $K^n \partial_p^n$ through $n=s$. An estimate with several fixed orders allows a different constant for each, independent of small $K$. We include any fixed finite number of sequence derivatives in $B$ and derivatives in any one input $w_j$ in these estimates.

Use the change (2.4)–(2.6) with $2$ points replaced by $m$, cosines with the phase of the center replaced by the $m$-point exponential average, the moments by $[Y^n]_i$, and $\chi$ by $\chi_K$. It gives, in the traveling basis,
$$
 M'_j=D(2p)
 \left\{1+\epsilon
     \left[\frac i2(D_0+B_j)
                 \begin{pmatrix}1&1\\-1&-1\end{pmatrix}
              +O(K)\right]\right\} .                          \tag{4J.5}
$$
The remainder inside the square brackets obeys the scaled bounds.

Here are details on uniformity as the band shrinks. In (2.5) the divided-difference multiplier for power $a=n-1\ge1$ now has Wiener norm at most $C_s^{a+1}K^{a-1}$ with the scaled derivatives. On $|t|\le4K$ rescale by $K$. The numerator cancels at $t=2p$ and its differentiated quotients are bounded by the integral formula in (2.5) with $C_s^{a+1}$ after extracting the power. Localize by a smooth cutoff one up to $3K$. On the rest, on dyadic scales $R\ge 3K$ through a fixed size, the bound is $C_s^{a+1} K^a/R$ including fixed derivatives in $t/R$. To see the Wiener bound on each such piece, a smooth multiplier on scale $R$ with bounded rescaled derivatives through two and support length $O(R)$ has Fourier coefficients $O(R/(1+R^2 j^2))$ by two integrations by parts. Use smooth dyadic cutoffs obtained by differences of a fixed dilated cutoff and one final smooth remainder across $\pi$. Summing proves the claim. The constant part of (2.5) is smooth at zero. Thus $U$ is uniformly bounded with the same scaled estimates. The transfer coefficient at order one is bounded by zero mass, and $p$ times each higher coefficient has the bounds of (2.2) or (15.1), with constants allowed to depend on $m,b$. The diagonal commutator correction in (2.7) is $O(K)$ by the factor $p$. Both the leading diagonal and the upper entry therefore use (15.2) with (4J.4), by the same ordered integral calculation. This proves (4J.5). All expressions also have the coordinatewise continuity above for fixed $K$, since the smooth multipliers then have summable kernels. Signs and negative $p$ use H2.

Choose the constant model transfer
$$
      D(2p)\exp\!\left(\epsilon \tfrac i2 D_0
                 \begin{pmatrix}1&1\\-1&-1\end{pmatrix}\right).
$$
It is a transfer, with the matrix in the exponent nilpotent. As in H2 diagonalize it by a constant-in-space $S(p)=1+O(p^2)$ to $D(t)$ with $t=2p+O(p^3)$ smooth, odd and invertible. The family $S^{-1}M'_j S$ then differs from $D(t)$ only by the term proportional to $B_j$ in (4J.5), conjugated, and $O(\epsilon K)$. On $|t|\le K/3$ set
$$
                         \rho(t)= i g^2 p(t)^3/2 .
$$
Extend to the circle with the symmetry in G1 and scaled derivatives $O(K^3)$ at each fixed order, nonzero away from zero (for example interpolate on a short further arc by a smooth cutoff to the real constant $K^3$). Complete the transfer by (4G.3) with $b_{\rm e}=1$ in its formula, using an even cutoff one on $|t|\le K/5$ and supported in $|t|<K/3$ with bounded scaled derivatives. Here we only need the formula to extend the family. We will check its inverse with quantitative bounds directly. Write $M$ for this completed transfer.

For use below, the following are the resulting estimates, including scaled $t$ derivatives and the input derivatives specified above. On $|t|\le K/3$,
$$
 \begin{split}
 e^{-it/2} M_{11}&=1+O(K^3)(O(B)+O(K)),\\
     \frac{M_{12}}{\rho e^{-it/2}}&= B+O(K) .                 \tag{4J.6}
 \end{split}
$$
In the first line the value is $1+O(K^4)$ if $\|B\|_\infty=O(K)$, the derivatives in $B$ of positive order are $O(K^3)$, and the same size estimates hold with $w_j$ derivatives at fixed $B$. The error in the second line, **including its positive-order $B$ derivatives**, is $O(K)$ even on a fixed small ball. This follows from the exact linear dependence in the leading term in (4J.5), $S=1+O(K^2)$ and $e^{it}=1+O(K)$ on this arc. The log and exponential near identity have quadratic errors carrying a further $K^3$ after division in the upper entry. Off this arc the completed matrix is exactly $D(t)\exp X(\rho e^{-it} B)$, so the first line is $1+O(K^6)$ and the second is $B+O(K^6)$ with the same derivative conventions. These estimates yield a small nonconstant input for a rescaled version of the construction in 4G.

**Numerical.** [check_freeband.py](../scripts/check_freeband.py) checks both fixed moments, the frame and separation bounds, (4J.3), the leading off-diagonal coefficient in (4J.5) and its control derivative with direct products of the 32-layer cell. The [output](../data/check_freeband.txt) uses deterministic slowly turning $u_j$ for the finite periodic transfer test and uniform samples for the marginal checks.
