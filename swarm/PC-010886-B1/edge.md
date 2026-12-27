# A zero-free scale and all fixed nonlinear susceptibilities

**Proved.** Consider the disordered phase with $T=\beta_c-\beta$ small and positive. Use $R,A,W,U$ from [clusters.md](clusters.md). For a finite set $D$ take free boundary, write $S_D=\sum_{x\in D}\sigma_x$ and
\[
 \Phi_D(h)=\langle e^{h S_D}\rangle_D,\qquad
       L_D(z)=-\log\Phi_D(i z)=\sum_{j\ge1}a_j(D) z^{2j}
\]
near zero, with logarithm zero there. Define $h_{\rm e}(\beta)$ as the radius of convergence in $h$ of the change in infinite-volume pressure per site from zero field. Then
\[
 \boxed{\quad h_{\rm e}(\beta)\asymp W^{-1}
            \asymp\zeta(\beta),\qquad
   \lim_{T\downarrow0}\frac{\log h_{\rm e}(\beta_c-T)}{\log T}
              =\beta_{\rm mag}+\gamma .\quad}\tag{Z1}
\]
In fact this is also the limit along free exhaustion by cubes of the distance of the nearest partition function zero, attained on the imaginary axis. The following estimates hold for the derivatives of the pressure $P$ at zero, for every fixed $j\ge1$,
\[
  (-1)^{j-1}\partial_h^{2j} P(\beta,0)
       \asymp_j \frac{W^{2j}}{R^3},\qquad
  \lim_{T\downarrow0}\frac{\log|\partial_h^{2j}P(\beta_c-T,0)|}
                            {\log(1/T)}
       =\frac{j(6-p)-3}{Y}. \tag{Z2}
\]
The sign convention uses the log partition function per site. The first-zero interpretation of the Lee–Yang edge is established directly below. In particular no assumption about the shape of the density at the edge is used. For a different approach to the cubic edge using strong-field coefficients see [Y. Wang, Theorems 1.2 and 1.3](https://hexagonmath.org/pdf/2612.07776v1).

## Z1. Positive coefficients

Here are details of the corrected monotonicity argument of [Camia, Jiang and Newman, Erratum, Theorem 1 (4), Lemma 1 (8)](https://arxiv.org/pdf/2611.09151). This supersedes the step using (43) in [the original proof](https://arxiv.org/pdf/2207.12247). We use any finite graph and allow a vector $z$ of separate imaginary field parameters for this argument. Thus $L_D(z)=-\log\langle e^{i z\cdot\sigma}\rangle_D$. For a subset removed, extend functions by ignoring those variables. All Taylor coefficients of $L_D$ are nonnegative and nondecreasing in each coupling.

In fact by (F3), or analytic continuation of (I2), in a neighbourhood of zero we have
\[
 \partial_a\partial_b L_D
   =G_D(a,b)\mathbb E^{ab,0}
                \exp\{2(L_D-L_{D-C_{ab}})\}. \tag{Z3}
\]
For an edge $xy$, differentiating $-\log\Phi$ in its coupling $K_{xy}$ gives $G_D(x,y)-\langle\sigma_x\sigma_y\rangle_{iz}$. The bond formula after (F3) then gives
\[
 \partial_a\partial_{K_{xy}} L_D
   =\sum_{(u,v)}G_D(u,a)\mathbb E^{ua,0}
      [(\partial_v L_{D-C_{ua}})\exp\{2(L_D-L_{D-C_{ua}})\}] , \tag{Z4}
\]
where $(u,v)$ runs through $(x,y),(y,x)$. In particular the sign on the right is positive. The field derivative of $-\langle\sigma_x\sigma_y\rangle_{iz}$ brings down $-i$, and the mean at $v$ off the component equals $i\partial_v L_{D-C_{ua}}$.

Induct in even total degree $2j$, simultaneously for every graph. Through degree $2j-2$ the asserted signs imply coefficientwise nonnegativity of each difference in (Z3), since deleting sites amounts to setting their incident couplings and their fields to zero. The assertion starts at degree zero by normalization. Thus (Z3) gives the signs at degree $2j$. In (Z4) to find degree $2j-1$ one needs only these signs and the differences through degree $2j-2$, since the derivative of $L$ has no constant term. This gives the monotonicity at degree $2j$. Odd total degrees vanish. This proves the induction.

We recall why a series with nonnegative coefficients and finite radius $\rho>0$ is singular at the positive endpoint. If it had an analytic continuation to a neighbourhood of $\rho$, all derivatives at that point would be the increasing limits of their series at real arguments $t\uparrow\rho$. Taylor expansion about $\rho$ at $\rho+\epsilon$ for small positive $\epsilon$, with nonnegative terms, would by the binomial formula give convergence of the original series there. This is impossible by the definition of radius. For a nonempty $D$, $\Phi_D$ has zeros since it is a nonconstant polynomial in $e^{2h}$ times $e^{-|D|h}$ with positive constant and leading terms. The log series has radius equal to the nearest zero distance since a nonvanishing analytic function on a disk has an analytic logarithm there. Hence the closest distance is attained by a zero at $h=i\rho$, and before that zero $L_D$ increases under enlarging $D$ or its couplings.

## Z2. A uniform lower bound on the first zero

For every finite vertex set $D$ and any couplings between zero and $\beta$ on its nearest-neighbour bonds we prove
\[
 \Phi_D(it)>0,\qquad
    e^{-b}\le\frac{\Phi_D(it)}{\Phi_{D-B}(it)}\le1
       \quad (|t|\le c_0/W), \tag{Z5}
\]
where $B$ is any cube of the $R$-partition in T2, $b>0$ is sufficiently small and $c_0>0$ can then be chosen independently of $T,D$. If $D$ has holes they are simply omitted.

In the free FK sample on $D$, reveal all clusters meeting $B$. Denote their union by $\mathcal U$ and the number of partition cubes met by that union by $N$. Their complement has the free FK law after deletion, by factorization over the vacant cut. We have
\[
 \phi_D(N\ge l)\le C e^{-c l},\qquad
 \mathbb E_{\phi_D}\left[e^{bN}\sum_{C:\ C\cap B\ne\varnothing}|C|^2\right]
                   \le C' W^2 \tag{Z6}
\]
for a small enough $b>0$. Here the count is for the whole union, so the single-cluster wording of (T5) alone would not suffice. For the first bound increase to the infinite homogeneous couplings by the FK comparison. Use the counting proof of (T5) for the union of all clusters starting in $B$. Their visited large cubes are connected since they all meet the same large cube. Except for a bounded number of large cubes near it, each visited large cube must have the local crossing, since its visiting cluster goes all the way to $B$. The count is unchanged up to constants. For the second bound, on $N=l$ all clusters in the sum are contained in a deterministic cube of side $O((l+1)R)$. As in T4, the second moment of the sum of squares of cluster intersections there is at most $C(l+1)^6 W^4$ by the fourth spin moment and $\chi\le C U$. Sum over $l$ with Cauchy–Schwarz and the first estimate.

Now induct on $|D|$, starting with $\Phi_\varnothing=1$. Choose $B$ meeting $D$. Assigning signs to the revealed clusters gives the exact identity
\[
 \frac{\Phi_D(it)}{\Phi_{D-B}(it)} =
 \mathbb E_{\phi_D}\left[
     \left(\prod_{C:\ C\cap B\ne\varnothing}\cos(t |C|)\right)
                   \frac{\Phi_{D-\mathcal U}(it)}{\Phi_{D-B}(it)}\right]. \tag{Z7}
\]
The last ratio is at least one by Z1 and induction for smaller sets. It is at most $e^{bN}$, because we may delete the whole of each of the $N$ cubes to increase the numerator and use the inductive deletion bound successively starting at $D-B$. We have used monotonicity only on sets already proved to be zero-free on the interval. Since $|1-\prod\cos t_i|\le\sum_i t_i^2/2$ by telescoping, the left side is at least $1-C't^2 W^2/2$. Choose $c_0$ so this is at least $e^{-b}$. This proves positivity and the lower bound for every such $B$. It now gives the upper bound by Z1, closing the induction. Nonnegative multivariate coefficients also imply nonvanishing for arbitrary complex site fields of modulus strictly below $c_0/W$, since their log series converge absolutely by comparison to the uniform series and exponentiate to the given partition function.

## Z3. The upper bound and individual coefficients

Let $D$ be a free cube of radius $R$. We have $\operatorname{Var} S_D\le C W^2$. We claim
\[
                         a_2(D)\ge c W^4 . \tag{Z8}
\]
Choose a cube $B$ of radius $\lfloor qR\rfloor$ about the same centre, $q$ small and fixed. For any $x,y\in B$, comparison of the infinite subcritical graph with $D$ by conditioning and DSS gives
$G_D(x,y)\ge G_\beta(x,y)-C A$. Indeed condition on the exterior boundary of $D$, bound the truncated covariance by the free pair and each conditional mean by $C\sqrt A$ by (A2) at fixed fraction of $R$, or by increasing to critical and using the two extreme signs. The constant is uniform for $q<1/8$. By I2 and (A1) the infinite pair is at least $c g_{\lceil 2qR\rceil}\ge c' q^{-p_-} A$ with constants independent of $q$ once $R$ is sufficiently large depending on $q$. Thus $G_D(x,y)\ge c A$ in $B$.

Apply (F9) with all four tests $1_D$ and weight $1_B$. The four potentials there are between $c U$ and $C U$. The sum of $G_D(x,y)^2$ over $B^2$ is at most $C R^6 A^2$ by (A1+). This gives $J(1_D,1_D,1_D,1_D)\ge c U^4/A^2=c W^4$. Since $a_2=J/12$ on this test, (Z8) follows.

For $r$ below the first zero distance, $\operatorname{Re}\log\Phi_D(h)\le r^2\operatorname{Var}S_D/2$ on $|h|=r$ by the Wick bound at $\operatorname{Re} h$. Subtract the real part from this upper bound. The resulting nonnegative function on the circle has mean $r^2\operatorname{Var} S_D/2$ by normalization at zero and fourth Fourier coefficient of absolute value $a_2 r^4/2$. Hence $a_2 r^2\le\operatorname{Var} S_D$. By (Z8) the first zero distance for this cube is at most $C/W$.

We will also use a lower bound for every fixed $j$. Write $a_1=a_1(D)>0$ and $a_2=a_2(D)$. Sum (Z3) over both sites for the uniform field and divide by $2a_1=\operatorname{Var} S_D$. This produces an average of exponentials. In each exponent the coefficients are nonnegative and the average coefficient of $z^2$ is $12a_2/(2a_1)$. Keeping just the powers of this quadratic term and using Jensen gives
\[
 (2j)(2j-1)a_j(D)
       \ge \frac{2 a_1}{(j-1)!}
                  \left(\frac{12a_2}{2a_1}\right)^{j-1}. \tag{Z9}
\]
As $a_1\asymp W^2$ by the inner cube estimate, $a_j(D)\ge c_j W^{2j}$.

## Z4. Thermodynamic limit

For each $j$ the coefficients $a_j$ are nonnegative and superadditive on disjoint unions by deleting intervening edges using Z1. By (Z5),
$L_D(c_0/(2W))\le b$ times the number of partition cubes meeting $D$. Thus on cubes of side $n\to\infty$,
\[
 a_j^\infty=\lim_n n^{-3} a_j([0,n)^3)
              =\sup_n n^{-3}a_j([0,n)^3)
              \le b R^{-3}(2 W/c_0)^{2j}.
\]
Indeed tile the large cube by copies of any smaller cube and ignore the leftover vertices for the lower bound. For the upper bound take the limsup and use the count of partition cubes. The single cube in Z3 gives $a_j^\infty\ge c'_j W^{2j}/R^3$.

The uniform bounds justify passage of the normalized log series to the limit for $|h|<c_0/(2W)$ and identify this series at real fields with the pressure difference. Existence of the zero-field pressure itself follows by the same tiling argument with partition functions, since adding or removing one bond changes their logarithms by at most $\beta$ and a tiling by boxes of side $s$ costs $O(1/s)$ boundary bonds per site in the large-volume limit. Hence (Z2). The radius is at most the first zero distance in every finite free cube, by coefficient comparison. Conversely for any $r$ less than the infimum of those distances, on each finite cube $D$ the Fourier argument in Z3 at order $2j$ gives $a_j(D) r^{2j}\le r^2\operatorname{Var} S_D\le |D|\chi r^2$. The radius for the pressure in infinite volume is therefore at least this $r$. Thus it equals the decreasing limit of first zero distances. Applying (Z5), (Z8), (T10) and (X1)–(X3) proves (Z1).

**Computer-assisted (certified for the finite cases).** [Imaginary-field tests](tests/edge.py) and [output](tests/edge.txt) verify (Z7) on all induced deletions in two small graphs by enumerating FK configurations separately from spin configurations. They check monotonicity under deletion, the cosine error estimate using a rational upper bound on $t^2$, and (Z9) through degree fourteen.

