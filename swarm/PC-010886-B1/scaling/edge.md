# Localizing high derivatives and finding the edge of the limiting pressure

**Proved.** Write $\alpha(\beta)=h_{\rm e}(\beta)$ for the Lee–Yang radius of [edge.md](../edge.md), and put $\beta=\beta_c-t,\ R=n(t)$ with the integer inverse of (Q1). The following strengthens (Z1).
\[
     \alpha(\beta) W_R\ \longrightarrow\ H_*\in(0,\infty),\qquad
     \alpha(\beta)\sqrt{\chi(\beta)\xi(\beta)^3}
         \ \longrightarrow\ H_*\sqrt{C_\chi C_\xi^3}.                    \tag{Y1}
\]
Here $H_*$ is exactly the convergence radius at zero of the scaled pressure in (M7) of [pressure.md](pressure.md) with thermal parameter $-1$. In particular $\alpha(\beta_c-t)$ is regularly varying at zero with index $(3-\Delta)/Y=\beta_{\rm mag}+\gamma$. These claims hold without hypothesis P. In the units of [the conditional theorem](../powers/README.md) one gets a pure amplitude under P.

The problem with inferring (Y1) directly from convergence of all fixed derivatives is that the radius could be set by a population of zeros whose weight tends to zero. We give a uniform estimate in the derivative order. A related finite-order localization at the lattice scale, using high-field coefficients of order $n$, occurs in [Wang, §8, (8.1), and Theorems 1.2–1.3](https://hexagonmath.org/pdf/2612.07776v1). Here we need a localization bound for low-field Taylor coefficients on the **correlation-length** scale.

Let $a_j^\infty$ be the coefficient of $z^{2j}$ in the negative change of pressure at field $iz$ in Z4 and put
\[
        u_j=R^3 W_R^{-2j} a_j^\infty,\qquad
        B=(\alpha(\beta)W_R)^{-2}.
\]
All constants below are uniform in small $t>0$ and in $j\ge1$. In fact the proof of the following bounds uses only the constant-factor results (X3), (I5), (Z1), (Z5), (Z8) and the finite identities,
\[
       c\le B\le C,\qquad
       c\,j^{-4}B^j\le u_j\le C\, j^{-1}B^j .                            \tag{Y2}
\]
The dyadic crossing of (Z1) is comparable with $R$ by (A1) and (X3), so its estimates apply with constant changes.

## Y1. A moment inequality in any bounded field region

Give a common field $iz$ to a subset $D$ in a finite free graph and zero to the rest. Denote the corresponding coefficients of the negative log transform by $a_j[D]$. All zeros in $z$ are real. Indeed by the contraction argument in M3 the down-spin polynomial is nonvanishing in the unit polydisk. Let the fugacities off $D$ increase to one. The resulting univariate polynomial is nonzero in the open disk, by continuity of roots and its positive constant term. Its roots are on the circle by spin reversal. This also proves the assertion for a finite set $D$ in the infinite free state by taking limits of finite polynomials. The polynomial in the common fugacity has degree $|D|$ and nonzero constant and leading coefficients by finite energy. We only use nonempty $D$.

Write the roots with multiplicity as $e^{-2i\theta}$ with $0<\theta<\pi$. The normalized transform is the product of $\sin(\theta-z)/\sin\theta$. Thus, writing $y$ for all positive zeros, with repetitions at all periods,
\[
 j a_j[D]=\sum_{y>0} y^{-2j},\qquad
                a_{2j}[D]\le (j/2)\,a_j[D]^2.                           \tag{Y3}
\]
For the first identity use $\csc^2 w=\sum_{m\in\mathbb Z}(w+m\pi)^{-2}$ in the second logarithmic derivative. The difference is entire, periodic, bounded on the vertical period strip and tends to zero at large absolute imaginary part by summing absolute values there, proving this partial fraction identity. The coefficient at degree $2j-2$ and the symmetry of the zeros give the formula. The second identity follows by squaring the sum.

For a full free cube, all $y$ are at least $\alpha(\beta)$ by Z4. Divide the resulting bound $j a_j\le \alpha^{-2j+2}a_1$ by volume and pass to the limit. Since $a_1^\infty=\chi/2\asymp W_R^2/R^3$, this proves the upper bound in (Y2). Also, by (Z8) and the first-zero estimate immediately following it, one free cube of volume at most $C R^3$ has a zero at distance at most $C/W_R$. Its coefficient divided by volume is no larger than $a_j^\infty$ by Z4. Consequently $u_j\ge c_1^j$ for a fixed $c_1>0$ by (Y3), decreasing $c_1$ to absorb $1/j$.

## Y2. A spatial tail independent of the order

On a finite free graph let
\[
       K_z(a,b)=\left.\partial_a\partial_b L\right|_{z_i=z}
\]
for the multivariate $L$ in (Z3). For $0<2z<c_0/W_R$, taking $c_0$ small enough as in (Z5),
\[
                  K_z(a,b)^2\le G_\beta^F(a,b) K_{2z}(a,b).              \tag{Y4}
\]
Indeed in (Z3) put $D_C(z)=L_F(z)-L_{F-C}(z)$. Its coefficients are nonnegative and start at degree two. Hence $2D_C(z)\le D_C(2z)$ and Cauchy–Schwarz applied to the exponential in (Z3) gives the bound. All series and identities apply on the common disk by (Z5) and analyticity.

For $m=2j$ define the symmetric nonnegative kernel $k_m$ to be the derivative of $L$ at zero in an ordered list of $m$ sites, divided by $m!$, in the infinite free exhaustion limit. By Z1 these coefficients increase to that limit, determined by the moments on the finite list. One has
\[
       a_j^\infty=\sum_{x_2,\ldots,x_m} k_m(0,x_2,\ldots,x_m),
       \qquad a_j[D]=\sum_{x_1,\ldots,x_m\in D} k_m(x_1,\ldots,x_m).
\]
For the first identity the sum is an upper bound by monotonicity and translation invariance. For a lower bound in the normalized finite cube coefficient retain at each interior first site only lists in a fixed smaller cube about it. Use the coefficient from that smaller free cube, then pass first to volume and then to increasing smaller cubes by monotone convergence. This proves equality, including tuples with repeated sites.

Consequently the monotone limit of $K_{2z}$ satisfies
\[
   \sum_b K_{2z}(0,b)
       =\sum_{j\ge1}2j(2j-1)(2z)^{2j-2}a_j^\infty
       \le C W_R^2/R^3
\]
if $z=c_2/W_R$ with $c_2$ fixed sufficiently small. Use (Y2)'s upper bound, or Z4. Since $\sum_{|b|_\infty>L R}G_\beta(0,b)\le C (W_R^2/R^3)e^{-cL}$ by (I5), (Y4) gives
\[
                \sum_{|b|_\infty>L R} K_z(0,b)
                  \le C(W_R^2/R^3)e^{-c'L}.                            \tag{Y5}
\]
Here and below all kernels are at the indicated temperature. No positivity at a complex field is presumed beyond the series identities.

Let $m=2j$. The sum of $k_m(0,x_2,\ldots,x_m)$ over tuples having at least one of $x_2,\ldots,x_m$ farther than $LR$ from zero has upper bound
\[
       \frac1{m z^{m-2}}\sum_{|b|_\infty>L R} K_z(0,b).
\]
In fact charge the $m-1$ possible distant positions and retain just degree $m-2$ in the Hessian, whose multiplier is $m(m-1)$. Multiplying by $R^3/W_R^m$, the bound becomes $C_3^j e^{-c' L}$ independently of $R$.

## Y3. Doubling the order

Take integer $L\ge1$ and $D=Q_{2LR}$. For a first site in $Q_{LR}$, every tuple of relative radius at most $LR$ lies in $D$. Thus
\[
  |Q_{LR}|\left(a_{2j}^\infty-
            (W_R^{4j}/R^3) C_3^{2j} e^{-c'L}\right)
       \le a_{2j}[D]\le (j/2)|D|^2 (a_j^\infty)^2 .
\]
The last inequality uses (Y3) and the kernel sum. The field is restricted to $D$, with the graph still infinite. Taking $L=\lceil C_4 j\rceil$ with $C_4$ large enough makes the error in scaled units at most $c_1^{2j}\le u_j^2$. It follows that
\[
                         u_{2j}\le C j^4 u_j^2 .                         \tag{Y6}
\]
Iterate and take roots. For each fixed $t>0$, $u_m^{1/m}\to B$ along all orders. Indeed the upper bound has been proved, and every fixed finite free cube supplies the lower exponential rate from its first zero by (Y3) and comparison per site. Take the decreasing first-zero limit in Z4. Hence
\[
   j\log B\le\log u_j+\sum_{k\ge0}2^{-k-1}\log(C(2^kj)^4)
                        \le\log u_j+4\log j+C'.
\]
This completes (Y2).

Finally for $R=n(t)$, $tv_R\to1$ and the scaled coefficients at each fixed $j$ tend to finite positive limits by M3. The uniform error $O(\log(2j)/j)$ in estimating $\log B$ by $j^{-1}\log u_j$ proves convergence of $B$ and identifies its limit with the inverse square of the convergence radius of the limiting transform. Nonnegative coefficients give a singularity on the imaginary-field axis by Z1. Equation (Q1) proves the other limit in (Y1). Regular variation follows by the index of the inverse and of $W_R=R^3\sqrt{g_R}$.

**Computer-assisted (certified) on finite cases, numerical for roots.** [edge_local.py](../tests/edge_local.py) and [output](../tests/edge_local.txt) compute the uniform-field Hessians and Taylor coefficients through degree sixteen with rational spin weights. They check (Y4) at a field of rational cosine and its double, the coefficient and tuple bounds, and (Y3)'s doubling inequality for restrictions to successive sets. The partial fraction check reconstructs the coefficients at orders four through sixteen using floating-point roots and a finite set of periods.

## Y4. A finite-box estimate

**Proved.** There is also a uniform comparison to the first zero distance $\alpha_L$ of a **free cube** of radius $L R$, all its sites in the field. For integer $L\ge1$,
\[
         1\ \le\ \alpha_L/\alpha(\beta)
                 \ \le\ \exp(C\log(2L)/L).                            \tag{Y7}
\]
We supply the boundary comparison because the restriction of the field in Y3 leaves the graph infinite.

Let $l$ be a large integer, $D=Q_{2lR}$, $F=Q_{4lR}$. In each of the infinite and free-$F$ laws consider only the field $w/W_R$ on $D$. Let $f(w)$ be the difference of their log transforms. For some fixed $a>0$ on $|w|\le8a$ we have $|f|\le C l^3$ by the coefficient estimates or (Z5), deleting cubes covering $D$ at the imaginary radius, and coefficient positivity. On the real interval $[-a,a]$ instead
\[
                         |f(w)|\le C l^3 e^{-c l}.
\]
Indeed by reversal we may take $w\ge0$. For the mean at each site of $D$ the infinite law dominates the free one by Griffiths and is dominated by the latter with the shell of $F$ fixed plus by conditioning. The difference between the two bounds decreases with $w$ by (I2). At zero field this difference is at most $C\sqrt{g_R}e^{-cl}$ by the wired one-arm estimate. To see that the needed wired version holds, use the proof of the radius upper bound of (T1) in [clusters.md](../clusters.md) inside distance $lR$ about the given site. All disjoint enlarged crossing cubes can be kept inside $F$ by stopping the path at that distance, for $l$ sufficiently large. Their conditional upper bounds and the one-arm bound at radius comparable to $R$ hold for arbitrary wirings. Thus the same proof applies to the wired shell of $F$. Sum the mean bounds and integrate in $w$, dividing by $W_R$.

For clarity, smallness propagates to $|w|\le a$ with possibly a smaller exponential rate. Interpolate at $m+1$ equally spaced points of the real interval. The sum of absolute Lagrange basis values there and on the disk is at most $2^m m^m/m!\le 6^m$, by denominator spacings. The contour formula for the remainder on $|z|=8a$ has factor $\prod(w-x_i)/(z-x_i)$ of modulus at most $(2/7)^{m+1}$ and Cauchy factor at most $8/7$ after integration. Choose $m$ a small positive multiple of $l$, rounded down. Cauchy's bound therefore gives
\[
       W_R^{-2j}\big|a_j[D]-a_j^{F}[D]\big|
                      \le C l^3 a^{-2j} e^{-c' l}.
\]
Here $a_j^F[D]$ uses the free graph $F$ with field on $D$.

As in Y3, $a_j[D]/W_R^{2j}\ge c l^3(u_j-C_3^j e^{-c'l})$. Take $j=\lfloor c_5 l\rfloor$ with $c_5>0$ sufficiently small using $u_j\ge c_1^j$. It follows that the coefficient on the full free cube, in units $W_R^{2j}$, is at least $c l^3 u_j$ by positivity. By (Y3) and the variance upper bound on $F$ it is at most $C l^3 (\alpha_{4l} W_R)^{-2j+2}/j$. Combining with (Y2) and taking roots gives (Y7) for $L=4l$. Monotonicity under enlargement covers the other large $L$. The bounded range of small $L$ uses the argument of (Z8) inside a cube of radius $R$, shrinking its interior test fraction as needed since $R$ and the dyadic crossing are comparable. The lower bound is Z4.

**Computer-assisted (certified) for finite mean comparisons, numerical for interpolation.** [free_edge.py](../tests/free_edge.py) with [output](../tests/free_edge.txt) checks the free and pinned derivative bounds on two strips and tests the continuation estimate on a holomorphic example.
