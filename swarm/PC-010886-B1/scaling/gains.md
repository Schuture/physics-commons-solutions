# An integrated estimate at zero field from the ordered side

**Proved from the lattice estimates.** This step works independently of all continuum arguments in this supplement. It does not use an ordered-phase mass estimate or even a bound on the infinite-volume susceptibility at zero field in the ordered phase. Use [A1–A7](../lattice-inputs.md), [X1–X3](../exponents.md), [I1](../field.md), and put
\[
   W_R=R^3\sqrt{g_R},\qquad
   M_R(s,x)=g_R^{-1/2}m(\beta_c+s/v_R,x/W_R).
\]
Here and below take the plus law for the infinite system. For $0<x\le1$ and every fixed $S>0$,
\[
 \limsup_{R\to\infty}\int_0^S
       [M_R(s,x)^2-M_R(s,0)^2]\,ds
        \le C_S x^\zeta\qquad\text{for some }\zeta>0 .\tag{L1}
\]
The integrand is nonnegative. The averaging is in the **thermal** parameter. The exponent can be taken uniformly in $S$.

The proof uses two-sided interpolation in the couplings of one annulus. Both the small-pair and the bond gains are nonnegative throughout the interpolation, giving a quadratic error when comparing their values at two interior points. This is useful because the distance inequality (L2) below loses two powers. The linear error estimate from just the first derivative would require $Y+k>2+p$, which is not supplied by the inputs.

## L1. Reduction to gains at shorter separations

Fix $R$, write $T=s/v_R$, $\beta=\beta_c+T$, $h=x/W_R$, and denote the gain in the full two-point function on adding $h$ by $D(y)=G_{\beta,h}(0,y)-G_{\beta,0}(0,y)$. A consequence of [Wang, Theorem 9.1, (9.3), (9.4), (10.5)](https://hexagonmath.org/pdf/2612.07776v1) is
\[
              \sqrt{D(y+z)}\le\sqrt{D(y)}+\sqrt{D(z)}. \tag{L2}
\]
For the boundary conditions here, polarize the first line of (D3) in [thermal.md](../thermal.md). With $Y$ an arbitrary signed spin sum, put $H=-Z^2 U_3(\sigma_i,Y,Y)/2$. The deletion remainder divided by $Z^2$ is
$\Gamma(\sigma_j,\sigma_i)\Gamma(\sigma_j,Y)^2/(1-m_j^2)\ge0$
even for signed fields. Use the assertion for the odd function itself in the induction of D1 at nonnegative fields with no random signs. This gives $U_3(\sigma_i,Y,Y)\le0$. Consequently the difference of the **truncated** covariance matrices at zero and positive added fields is positive semidefinite. First use boxes with plus boundary expressed as a nonnegative field, integrate the derivative there and pass to each finite submatrix in the limit. The squared distances of vectors with this difference as Gram matrix are $2D(u-v)$ by translation invariance. This proves (L2).

The gain $D(e_1)$ at a unit bond satisfies
\[
              \int_0^S D(e_1)\,ds \le C_S x d_R. \tag{L3}
\]
Indeed the integral equals
\[
 \frac{v_R}{3}\int_0^h
      \left[m(\beta_c+S/v_R,w)-m(\beta_c,w)\right]\,dw .
\]
In finite plus boxes commute the two derivatives of the log partition function per site and integrate over the rectangle. The boundary terms from bonds with the outside are negligible in the volume limit, and the three bulk orientations have identical limits. For clarity, local moments well inside converge uniformly with distance to the boundary for each fixed coupling and field. For increasing functions sandwich between the plus limit and plus cubes of growing radius. Use a linear combination for other functions. Apply bounded convergence to both integrals. The upper bound follows from (I1), since the magnetization at $S/v_R$ with $0\le w\le 1/W_R$ is at most $C_S\sqrt{g_R}$ by (A1), (X3). This proof needs no differentiability of the ordered infinite-volume state at zero field.

We also need, for $L\ge1$ and $N=\lfloor LR\rfloor$,
\[
    \operatorname{Var}_{\beta,0}^+\left(\frac{1}{|Q_N|}
                     \sum_{i\in Q_N}\sigma_i\right)
                           \le C_S g_R/L .\tag{L4}
\]
Here we detail the argument of [Goel, Lemma 3.1 and its proof in Appendix C](https://hexagonmath.org/pdf/2612.04100v2). Use a uniform field $w\in(0,1/W_R]$ first. The truncated pair $K$ is nonnegative and summable by the concavity estimate after (I2). Its sum over $Q_R$ is at most $C_S R^3g_R$. Indeed at zero field condition on disjoint cubes of radius a small fixed fraction of the separation so that (A2) applies, taking the fraction small depending on $S$. This bounds the full pair by $C_S g_{1\vee |y|}$ by (A1). Sum by (A1) and use covariance monotonicity in $w$.

Let $F(k)=\sum_y K(y)e^{ik\cdot y}\ge0$ on $[-\pi,\pi]^3$. For $b=e_i$ or $b=e_i-e_j$ with $i\ne j$, and $q\perp b$, the sequence
\[
 c_l=\sum_{b\cdot y=l}K(y)e^{iq\cdot y}
\]
is real and even, by inversion and reflection. It has positive Hankel matrices $[c_{i+j}]_{i,j\ge0}$, and also $[c_{i+j+1}]$ for the axial choice. Use reflection positivity for centered spin sums on the layers with the indicated phases. It holds in symmetric plus boxes by conditioning on the mirror, or expanding the crossing bonds in the axial half-step case as in [P2](../profiles.md). Exhaust and then average over increasingly large tangent squares, dividing by the size of the central square. The layers are translates of the same lattice and every fixed relative offset has overlap fraction tending to one, so absolute summability gives the asserted matrices.

These are moments $c_l=\int u^l\,d\mu$ for $l\ge0$ on $[-1,1]$, on $[0,1]$ in the axial case. Indeed multiplication by the variable on polynomials with Gram matrix $[c_{i+j}]$ is a symmetric contraction by log convexity and boundedness of the norms of all positive iterates, as in P2. Use the spectral measure of the constant polynomial. The shifted Hankel inequality gives positivity for axial multiplication. Summability of the even moments rules out endpoint atoms at $\pm1$ and gives $\int(1-u^2)^{-1}d\mu<\infty$. Thus
\[
 F(q+\theta b)=\int \frac{1-u^2}{(1-u)^2+4u\sin^2(\theta/2)}\,d\mu .
\]
This decreases in each absolute coordinate in the axial case. For a diagonal, the integrand at $\theta$ is at most $\sec^2(\theta/2)$ times that at zero, also for $u<0$ since $4|u|\le(1-u)^2$.

Set $a=1/R$. Average the first two and then the last two coordinates of $(a,0,0)$ using this diagonal bound. Thus $F(a,0,0)\le C F(a/2,a/4,a/4)\le C F(k)$ for $\|k\|_\infty\le a/4$. Each factor $R^{-1}|\sum_{j=0}^{R-1}e^{ijk_i}|^2$ is at least $c R$ there. The integral against the product of these three factors with normalized Haar measure is at most $\sum_{Q_R}K$ by their triangular Fourier coefficients. Hence $F(a,0,0)\le C_S R^3g_R$. Using the largest coordinate, axial monotonicity and the integrand ratio at $0<z<a$, bounded by $\sin^2(a/2)/\sin^2(z/2)$, gives
\[
                  F(k)\le C_S R^3g_R(1+(R|k|)^{-2}) .
\]
The squared transform of uniform probability on $Q_N$ has integral $1/|Q_N|$ and is at most one. Integrating also against $|k|^{-2}$ costs at most $C/N$, splitting at $1/N$. This gives (L4) at field $w$. As $w\downarrow0$ the plus state converges to the plus state at zero by monotonicity and the bound from each finite plus box on increasing tests. This proves (L4).


## L2. A curvature estimate on a band

Distances are in max norm. Put $j=\lfloor c_*R\rfloor$ for $c_*>0$ small enough that $2S v_j/v_R\le\eta_0$ by (A1). First take a large plus box. Compare zero field and the field $h$ added only **outside** $Q_j$. Let $r$ be a large dyadic integer with $r/j$ sufficiently small. Let $\mathcal B$ be all internal bonds of the closed band of radii $r$ to $2^f r$, with $f$ from (A3). On just these bonds replace $\beta$ by $\beta-\lambda T$, $-1\le\lambda\le2$. For
\[
      (A,\Lambda)=(B_b,d_r)\quad\text{or}\quad
          (\sigma_0\sigma_y,g_r),\qquad r/4\le |y|\le r/2,
\]
where $b=\{0,e_1\}$, let $D_A(\lambda)$ be the difference of the two expectations of $A$, field minus zero field. Then
\[
    D_A\ge0,\qquad |D_A''(\lambda)|
      \le C\Lambda(r/j)^k(Tv_r)^2. \tag{L5}
\]
All constants in this section can depend on the fixed band dimensions and $S$. We take the exponent $k>1$ of (A7), decreased if needed so $k<\ell$.

Nonnegativity follows from Griffiths with a common plus ghost. The curvature divided by $T^2$ for $T>0$ is the sum of differences of third cumulants
$\kappa(A,B_e,B_{e'})$ for $e,e'\in\mathcal B$. Write $l$ for one plus the distance between their initial endpoints, and set $l_*=\min(l,r)$. We claim a bound per summand of
\[
         C(r/j)^k\Lambda\,d_{l_*}^2(l_*/r)^k .\tag{L6}
\]
We give details since estimates with just a sum of absolute derivatives of uncentered expectations would not suffice.

Fix the shell $S_0$ of radius $a=C_0r$ around 0 with $C_0$ a large fixed integer containing the band well inside its half cube. All conditional means, covariances and third cumulants of these even objects given $S_0$ are functions of its orbit under spin reversal. They are common to the two laws. The orbit distributions differ in total variation by at most $C(r/j)^k$ by (A7), conditioning first on the shell of radius $j$, as in [R1](../response.md). The same reasoning for any smaller chart implies the following rule. For even objects inside an inner shell of radius $u$ and an outer shell at radius $v\ge Bu$, if their mean given the inner shell has oscillation at most $H$, then its mean given the outer shell has oscillation at most $C(u/v)^kH$. The same is true for a product of even objects with fixed centerings. The hypotheses hold on all charts below by (A2), (A7).

For a conditional law given $S_0$, the three means have oscillations at most $C\Lambda,Cd_r,Cd_r$ by (A2). In the spin-pair case condition on disjoint cubes of radii comparable to $r$ about its two sites and use the one-spin bound. For either covariance involving $A$ and one band bond the absolute bound is $C\Lambda d_r$, by conditioning on such mutually disjoint cubes and subtracting a constant from the bond. All constant subtractions for a bond can be chosen as one reference boundary mean in a small cube or a mixture of such means.

For the covariance of the **two band bonds**, its oscillation over assignments on $S_0$ is at most $C d_{l_*}^2(l_*/r)^k$. For $l$ comparable to or larger than $r$ this is the disjoint-cube argument. For smaller $l$ take an intermediate cube of radius $c r$ centred at the first bond, lying inside $S_0$, disjoint from the small cubes used for $A$. At a shell of radius $4l$ about that bond the conditional means of each band bond after a fixed subtraction are bounded by $C d_l$, and the conditional mean of the product of the subtracted bonds by $C d_l^2$. Use two disjoint interior cubes at scale $l$, or the absolute bound if $l$ is bounded. Apply the preceding orbit rule to these three quantities with outer radius $\lfloor c r\rfloor$ and then take mixtures. Thus the second moment varies by at most $C d_l^2(l/r)^k$, and each mean of size $C d_l$ varies by at most $C d_l(l/r)^k$. Subtract the product of means to prove the oscillation bound. Enlarge constants throughout intermediate fixed ratios.

For the conditional third cumulant given $S_0$ itself we have the absolute bound $C\Lambda d_{l_*}^2(l_*/r)^k$. When $l$ is comparable with or larger than $r$, condition on disjoint cubes for all three objects and use the products of centered means. For small $l$ condition further on the complement of the strict interiors of the intermediate cube and those for $A$. Now $A$ is conditionally independent of the two band bonds. The third centered moment equals the expectation of the centered conditional mean of $A$ times the sum of the new conditional covariance of the two bonds and the product of their two centered conditional means. The latter product costs $C d_r^2$. From the covariance one can subtract a fixed value since the other factor has mean zero. The variation is at most $C d_l^2(l/r)^k$ as just proved, also on the intermediate shell itself. Here
\[
 d_r\le C d_l(l/r)^k \qquad (1\le l\le r)
\]
can be used when $k<E$, by (X2). We **choose $k<\min(E,\ell)$**, possible by (X1). This absorbs the product term.

Finally, in a mixture over $S_0$ the third cumulant is the mean of the conditional third cumulant, plus the three covariances between one conditional mean and the conditional covariance of the other two, plus the third cumulant of the conditional means. This follows by expanding the centered product. The change of each such term is at most a constant times the total variation distance times the relevant product of oscillations. For the last four terms subtract constants from each argument before expanding. The bounds above give (L6). Summing in $e'$ first, use
\[
 \sum_{l\le r,\ l\ {\rm dyadic}} l^3 d_l^2(l/r)^k\le C r^3 d_r^2
\]
by $d_l/d_r\le C(r/l)^{3-\ell}$ and $2\ell+k>3$. The remaining distances of order $r$ and the sum over $e$ give (L5).

## L3. Moving the gain between observables

At $\lambda=1$ the annulus in (A3) is intact. We have
\[
            D_{\sigma_0\sigma_y}(1)\le C(g_r/d_r) D_{B_b}(1). \tag{L7}
\]
Indeed integrate the added field from 0 to $h$ on the exterior, using the same ghost as the plus boundary. Each integrand is a sum of covariances with $\sigma_z\sigma_{\rm ghost}$ for $z$ exterior. In (A3) the outer factor for each summand is common to the two observables. The height of the ghost can be taken at the outer end since no field occurs in the chart. The inner pin gain for the spin pair is at most $C g_r$ by (A2) in the cubes around the two marks. The inner pin gain for the bond is at least $c d_r$. To verify the latter, set $a=2^e r$ as in (A3). In the pinned law for the first term of this gain, replace the shell pin by its prescribed plus value. In the second law, without this pin, condition on the arbitrary spins at the shell of radius $j$. For each assignment the difference can be estimated as follows.

At the entirely critical couplings in $Q_j$ the difference is $d_a+O(d_j)$ by (A2) and mixing over the critical exterior as reference. First change only the bonds up to the inner edge of the band, including the edges entering its first layer, to their desired values at $\lambda=1$. Their effect on the difference is $O(T d_r v_r)$ by the conditional covariance comparison in C4 of [cooling.md](../cooling.md), using a conditioning radius enclosing all changed bonds in its half cube if $e$ allows. To cover **all** possible $e\ge1$, including $e=1$, the following direct version works. For bonds within $Q_{\lfloor r/2\rfloor}$ condition on $\partial Q_r$ and use the last line of (A2) for the summed conditional covariances. The additional covariance of conditional means costs $C d_r^2$ per bond, by the small-cube estimate as in C4. All other changed bonds are at distance comparable with $r$ from $b$ and have a full smaller cube of radius comparable to $r$ before the pin at $a$. Each of the two covariances is then bounded by $C d_r^2$ by conditioning on disjoint such cubes. This proves the stated cost. 

Now change the remaining exterior bonds in dyadic groups at distances $2^f r\le n\le j$ from the centre. The pinned mean is independent of those changes. For the second mean take the mixture over the exterior spins in the **original** law at radius $j$, and fix each assignment there during interpolation. To avoid bonds too near this fixed shell, change only through radius $\lfloor j/2\rfloor$. The remaining change of exterior law costs $C d_j$ by (A2). For $n\le j/2$ the covariance of the central bond with an altered bond is at most $C d_n^2$ by disjoint conditioning, covering also the edges crossing the fixed cut at $2^f r$. Thus the total extra cost is bounded by
\[
 C d_j + C T\sum_{r\le n\le j,\ n\ {\rm dyadic}} n^3 d_n^2
                        =o_{r/j\to0}(d_r).
\]
Indeed each summand after division by $d_r$ is at most $C(n/j)^\ell (r/n)^k$ by (A1), (X2), and $k<\ell$. Also $Tv_r\le C(r/j)^\ell$ and $d_a\asymp d_r$. This proves the lower bound uniformly in the added field, and hence (L7).


For $F\ge0$ on $[-1,2]$ with $|F''|\le B$,
\[
      F(0)\le2F(1)+B,\qquad F(1)\le2F(0)+B .
\]
Take centered second differences of unit step at 1 and at 0. Applying these inequalities on either side of (L7) gives
\[
 D_{\sigma_0\sigma_y}(0)\le
   C g_r\left(D_{B_b}(0)/d_r+(r/j)^k(Tv_r)^2\right).
\]
By Griffiths $D_{B_b}(0)$ is bounded above by the full unit-bond gain on the box. For the spin pair we have still to turn on the field in $Q_j$. By the derivative formula following (F3), at nonnegative fields this costs at most
\[
      h\sum_{z\in Q_j}
        [ G_{\rm free}(0,z)m_y+G_{\rm free}(y,z)m_0]\le C_S x g_R .
\]
Here $G_{\rm free}$ is taken without the field or plus pin at the actual coupling. The means can be bounded by the final plus-box means. Indeed in the formula the ratio is at most one and the residual mean is bounded by Griffiths. At either mark a plus shell at distance a fixed small multiple of $R$ and the argument for (I1) bound the final means by $C_S\sqrt{g_R}$, uniformly for sufficiently large boxes. The row sums are bounded by $C_S R^3 g_R$ as for (L4).

On exhausting the boxes we have, uniformly in $s\in[0,S]$,
\[
 \max_{r/4\le |y|\le r/2}D(y)
  \le C_S\left[(g_r/d_r)D(e_1)+g_r(r/j)^k(Tv_r)^2+x g_R\right]. \tag{L8}
\]

## L4. End of proof

Choose $r$ dyadic in $[\theta j/2,\theta j]$ for fixed small $\theta>0$. Every lattice displacement of max norm at most $2N$ is a sum of at most $C_S L/\theta$ displacements in the range of (L8). Take coordinate steps of length $r/4$ and write any smaller remainder on an axis as the difference of two steps in $[r/4,r/2]$. By (L2) this loses at most $C_S L^2/\theta^2$ in bounding the largest gain. Averaging the two-point functions over two sites in $Q_N$, the average at positive field is at least the squared mean and at zero field it is at most the squared mean plus the bound in (L4). Now use (L3) and (L8). The fixed-ratio bounds of [X1](../exponents.md) give, for each fixed $\theta$ as $R\to\infty$,
\[
 g_r/g_R\asymp_S\theta^{-p},\qquad
 d_r/d_R\asymp_S\theta^{-E},\qquad
 v_r/v_R\asymp_S\theta^Y
\]
with comparison constants independent of $\theta$. For $d$ use the bounded fixed-step logarithmic error there and round to dyadics as in [B3](../bootstrap/input.md). It follows that the left side of (L1) is at most
\[
 C_S\left[L^{-1}+L^2\theta^{-2}(x+x\theta^{E-p}+
                                    \theta^{2Y+k-p})\right].
\]
Here $E>p$ and $a=2Y+k-p>2$ already by $Y\ge p>1$ and $k>1$. Take $\theta$ a sufficiently small fixed constant times $x^{1/a}$ and $L=x^{-(1-2/a)/3}$ to obtain (L1) with $\zeta=(1-2/a)/3$.

**Computer-assisted (certified for the finite cases).** The [gain tests](../tests/gains.py) and [output](../tests/gains.txt) check the matrix third-cumulant inequality by all principal minors, the squared-distance estimates on two transitive graphs, the conditional third-cumulant formula, two-way second differences and the Fourier kernel comparisons. The tests do not estimate asymptotic constants.

