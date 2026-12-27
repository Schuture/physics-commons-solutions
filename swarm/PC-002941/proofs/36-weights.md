# 36. Spatial estimates for the deformed inverse

**Proved.** Work with (35.1)–(35.2) on cells within the fixed distance of the source and detector cubes specified there. Denote the set of these cells by $\mathcal J$ to free $J$ for the ball restriction of Section 29.2. Hold $d_j,b_j$ fixed on $\mathcal J$. All estimates are uniform in the two cubes and the remaining real data. Energy $E>0$ is sufficiently small as in Section 29. Constants with subscript $E$ may depend on it and can be taken uniform on compact subintervals of these positive energies.

## 36.1 An exact expression valid at the free poles

In physical space use (29.1)–(29.4), with $X$ and $A_b$ of Section 34.2. At $z=E+i\eta$, $0<\eta\le E/4$, write
$$
 \begin{split}
  L&=z K_z=z\lambda J^*(1-z\lambda J R_H J^*)^{-1}J,\\
  R(z)&= R_H+R_H L R_H
            +(1+R_H L)X S^{-1} X(1+L R_H) .
 \end{split}                                                     \tag{36.1}
$$
For verification put $C=X(H_0-z)^{-1}X$, so $R_0=R_H+C$. With $B=z\lambda I$ the two inverse identities
$R=(1-R_0 B)^{-1}R_0$ and $(1-R_H B)^{-1}=1+R_H L$
give, by first eliminating $R_H$,
$$
        R=R_H+R_H L R_H+(1+R_H L)(1-C L)^{-1} C(1+L R_H).
$$
The middle factor $(1-C L)^{-1}C$ is exactly $X S^{-1} X$ by multiplication, since $A_b=A$ on the support of $X$. Inverses in this manipulation exist by (29.1), dissipativity of $S$, and the identity $1-R_0 B=(1-C L)(1-R_H B)$.

For the block $Q_j U R V Q_i$ of (34.1), multiply by the two end restrictions. The possible factors $U,V$ are fixed on the indicated cubes by the choice of $\mathcal J$. In (36.1) the exterior $J$ and $J^*$ at moving centers occur with an adjacent $X$, or with $R_H$ applied to data at the source or detector cube. A ball near such a cube is fixed. Thus we only need estimates for these specific combinations. The bare restriction to a moving ball would not be norm continuous on rough fields.

## 36.2 Weighted block bounds

Use unit cubes or balls grouped by cluster, and the maximum of the two weighted sums
$$
   \sup_i\sum_j e^{\beta\Omega(|i-j|)}\|B_{ij}\|,\qquad
   \sup_j\sum_i e^{\beta\Omega(|i-j|)}\|B_{ij}\|               \tag{36.2}
$$
as a norm for operators between the direct sums, also for single input and output sites. The indices of the balls refer to their undisplaced cell, allowing a bounded shift compared with physical coordinates. For $\beta>0$ small this bounds the ordinary operator norm by weighted Cauchy–Schwarz on the sequence of block norms. The norms are submultiplicative by subadditivity of $\Omega$. They define complete spaces by taking individual block limits and retaining bounds on each finite sum.

For some $\beta>0$ all the factors of (36.1) with the indicated end restrictions, **except $S^{-1}$**, have bounds (34.2) in this norm under the common addition $s$ to $b$ outside $\mathcal J$. This assertion includes $S$ itself. It applies also to one energy derivative on a fixed positive compact range, and $X V_z X$ in (29.3) has the bounds uniformly on a disk of $z$ around zero. For the latter, to bound a form by a constant times $X^2$ we can use a slightly larger cutoff equal to one on $\operatorname{supp}X$ in place of the two ends. The estimates are proved as follows.

1. The symbols of $A_b$, $X$ and $R_H$ have directional derivative bounds
$$
       C_E^{m+1}m!M_m(1+|q|)^{-m}.
                                                               \tag{36.3}
$$
For $z R_H$ these are uniform on a disk about zero, and for scalar $R_H$ likewise. On compact sets use (34.2), the cutoff near the possible poles, (29.2), and the polynomial form of $A$ near zero. At large $q$ the rational functions in the symbol extend analytically to complex balls of radius $c|q|$ with uniform bound, since the polynomial continuation of $|q|^2$ has modulus $\ge |q|^2/2$ there if $c$ is small. Use Cauchy estimates, also for the transverse projection. The symbol of $X$ is compactly supported.

2. Off the origin at $|x|\ge c_0>0$, the kernels for (36.3) have spatial derivatives of order $m$ bounded by
$$
                C_{E,c_0}^{m+1}m!M_m e^{-c\Omega(|x|)} .       \tag{36.4}
$$
Indeed multiply the symbol by the $m$ linear factors from the derivative, and integrate by parts in a maximal coordinate a total of $n=m+d+1+l$ times. The resulting integrand before the distance factor has bound
$C_E^{n+1} n! M_n(1+|q|)^{-d-1-l}$.
If $j$ derivatives hit the polynomial, use $m!/(m-j)!$ for its coefficient and $\binom{n}{j}(n-j)!m!/(m-j)!\le n!2^m$. This calculation can be read in distributions since the final derivative of the symbol is integrable. Split the factorial and $M_n$ using Section 34.1, absorbing the fixed extra $d+1$ into the exponential constants. Use $|x|\ge c_0$ for the first $m+d+1$ inverse distance powers. The remaining bound is $(C_E l\, v(l)/|x|)^l$ for $l\ge1$. Take $l$ the integer part of a sufficiently small multiple of $\Omega(|x|)$, using $l=0$ at small distances. This proves (36.4). In the bounds uniform in $z$ choose the constants correspondingly. For $X$ all its derivatives in physical space have a bound of this form even near zero by compact frequency support.

3. For the cubes that meet the kernel singularity use the bounded multiplier norm. For $J R_H J^*$ the self block on a single ball is independent of the center, and all other blocks have positive separation at the fixed geometry. For $J R_H V Q_i$ and $Q_j U R_H J^*$ the nearby balls and end factors are fixed, and the others have the separation used in (36.4). The factors $J X$ and $X J^*$ have no such singularity. In the separated blocks use (36.4), composing with the positions of Section 35.3. The proof of the composition estimate in Section 34.1 keeps a common factor $e^{-c\Omega(|x|)}$ appearing in every outer derivative. The actual distances and the lattice distances differ by bounded amounts, so by subadditivity this also bounds the blocks after replacing the distance and changing constants. Integration on the bounded domains gives (34.2) in (36.2), with a smaller $\beta$ for summation. These arguments work also for the scalar compression in $V_z$.
4. The ball inverse in (36.1) has bounded norm (36.2). Indeed by Section 29.2 the majorant of the residual after removing the single-ball free self inverse has unweighted mass below $1/2$, uniformly on a small complex disk. Its tails just proved allow a positive weight with the mass still $<1$ by summable domination. This applies either using individual ball labels within a group or multiplying the group norm by fixed dimensional constants at the end. The smallness in Section 29.2 may be taken as strong as needed in the choice of $\rho$ and $a$. Use the geometric series, and then Section 34.1 for the derivatives in the algebra. This proves the assertions by (29.3), (36.1) and products. Energy derivatives are included by uniform analyticity of the coefficients on smaller disks, with $R_H$ itself used away from zero energy for vectors.

## 36.3 A single real parameter

Suppose now that the variation has $s=a_l t$, with $a_l$ as in (28.2), $t\in[-1,1]$. The conclusions of Section 35.3 apply. Use the extension (30.7) with Taylor degree $m\ge 10$ instead of 10 and
$$
            0\le y\le y_m=\epsilon_1/v(m+1),
            \qquad r_y=\eta+ E^\mu a_l y.                     \tag{36.5}
$$
Take the orientation $\varsigma$ of (29.5). The choice of $\epsilon_1>0$ is sufficiently small and independent of $l,m,\eta$, allowed to depend on $E$ locally uniformly. For the operator $S$ alone it can be fixed uniformly in small $E$. As before extend $S$ first and then invert. For each other factor, with the end combinations of Section 36.1, use its own Taylor extension. The notation $F^a$ in this argument always refers to this extension.

All the extended factors in Section 36.2, including $S^a$, have uniformly bounded norms (36.2). In fact the term of order $j$ has bound $C_E(C_E y)^j M_j\le C_E(C_E\epsilon_1)^j$. The estimates include one $z$ derivative. For the differential $\mathcal D=\partial_t+i\varsigma\partial_y$ the remainder formula (30.7) gives
$$
            \|\mathcal D F^a\|_\beta
                      \le C_E e^{-c m}(y/y_m)^m               \tag{36.6}
$$
after taking $\epsilon_1$ small. Here $\|\cdot\|_\beta$ denotes (36.2). The extra factor $(m+1)v(m+1)$ in the remainder is absorbed by the geometric decay. The bounds apply to scalar densities with (34.2) as well.

By (35.1), (29.3) and the sign in Section 35.3,
$$
    -\operatorname{Im} S^a\ge c\eta+c E^\mu a_l y X^2,\qquad
                        \|(S^a)^{-1}\|\le C/r_y                \tag{36.7}
$$
in ordinary operator norm. Use exactly the calculation of (30.8). Here terms of order $j\ge2$ are together bounded as forms by $C E^\mu(a_l y)^2 X^2$, using the larger end cutoffs in Section 36.2 on $V_z$, and $M_j\le M_2 v(m+1)^{j-2}$. The constant in the first inequality of (36.7) is independent of $m$ and $l$. The part $z M$ has no parameter variation, which for scalars uses the exact gap after the coordinate change.

We need a spatial estimate using (36.7). For a source at $i$ use on all direct sums the bounded exponential weight $e^\psi$ with
$$
      \psi(j)=\epsilon_2 \min\{r_y |j-i|,\ \Omega(|j-i|),\ L\},
                                                               \tag{36.8}
$$
where $L>0$ will be arbitrary. The increasing function in the minimum as a function of distance has decreasing ratio to distance and is thus subadditive. Consequently $|\psi(j)-\psi(k)|\le\epsilon_2\min(r_y|j-k|,\Omega(|j-k|))$. For $\epsilon_2\le\beta/2$ each factor with bounded (36.2) stays bounded on conjugation by this weight, and the norm change for $S^a$ is at most $C\epsilon_2 r_y$. For the latter, bound the change in the block multiplier by
$$
        \epsilon_2 r_y |j-k|\,e^{\beta\Omega(|j-k|)/2}
$$
and sum using (36.2). Choose $\epsilon_2>0$ small enough to retain an inverse of norm $\le 2C/r_y$ using (36.7) and a geometric series. Thus the continued expression for $Q_j U R V Q_i$, denoted by $D^a_{ji}$, satisfies
$$
             \|D^a_{ji}(t,y)\|
          \le \frac{C_E}{r_y}
                 \exp[-c_E\min(r_y |j-i|,\Omega(|j-i|))].       \tag{36.9}
$$
Indeed conjugate (36.1) termwise with all intermediate weights canceling. Take $L$ large at the specified output. At $y=0$ the same proof holds for all allowed real data even without a variation. For its area term the cruder bound
$$
           \|\mathcal D D^a_{ji}(t,y)\|
             \le C_E e^{-c m}(y/y_m)^m r_y^{-2}               \tag{36.10}
$$
suffices. This follows by (36.6) and the inverse identity. A $z$ derivative in (36.9) or (36.10) costs at most an additional $C_E/r_y$ by the same proofs.

**Numerical.** [check_decay.py](../scripts/check_decay.py) tests subadditivity of the capped weights, the weighted inverse and the Taylor estimates in finite examples. See [output](../data/check_decay.txt).
