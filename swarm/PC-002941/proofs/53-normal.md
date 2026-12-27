# 53. Finite reduction of the scalar operator

**Proved.** This is the construction of $N$ and $P$ in (50.2). Keep $Q$ from (52.1), write $Q'=Q(q')$, $Q=Q(q)$ in two arguments, and use $\beta=1/2$ throughout. The change of variables is a polynomial in $\tau$ with operator coefficients depending on a dyadic scale $\rho$. All kernel estimates are in the sense of Section 51. The scale will be chosen between $\kappa$ and $2\kappa$.

## 53.1 Construction

Starting with the target $N=N_0$ of (52.2), process $a=2,3,\ldots$ in increasing order while $2a\le N$. The operations can **decrease** $N$ and this inequality is tested anew at each step. Use
$$
           S=1+\sum_{a\ge2}\tau^a(L_a+D_a),
                 \qquad T'=S^\dagger T S .                  \tag{53.1}
$$
As in Section 51 only the coefficients are adjointed in $S^\dagger$. All coefficient families are understood at $[\rho]$, with $L_1=D_1=0$ and absent coefficients zero. We choose $L_a,D_a$ canonical with exterior arguments supported strictly inside the fixed ball of Section 52.1. Use $\mu_a$ for the mean multiplier in the **negative** coefficient of $\tau^a$ in $T'$. Its canonical centered part can be written
$$
        b_a + D_{a-1}+D_{a-1}^\dagger
              -Q'L_a-L_a^\dagger Q-(Q'+Q)D_a ,             \tag{53.2}
$$
where $D_a^\dagger=D_a$. Here $b_a$ is known before choosing $L_a,D_a$. It consists of the centered part of $U_a$, of all products other than the displayed linear terms in the congruence, and of $L_{a-1}+L_{a-1}^\dagger$. More explicitly, the other products are obtained by taking the coefficient of $\tau^a$ in
$$
     (S-1)^\dagger\left(\sum_{i\ge2}\tau^i U_i\right) S
       +\left(\sum_{i\ge2}\tau^i U_i\right)(S-1)
       -(S-1)^\dagger(Q-\tau)(S-1) .
$$
Use Hermitian symmetrization, mean and (51.3) on these products. Each change-of-variable index in them is at most $a-2$. Formula (53.2) follows by multiplying out (53.1), since multiplication by $Q',Q$ preserves the canonical property. The same formula at $a=2$ gives exactly the $b_2$ of Section 52.

Write $h=N-2a$. We will have $b_a\in\mathcal A_{h+\beta}$. Inspect the terms of degree $j<h$ in its limiting Taylor expansion. If some have a nonzero separately harmonic part, take the least such $j$ and **reset $N=2a+j$, $h=j$**. Earlier coefficients of $S$ are left unchanged. At this point every lower degree has zero harmonic part, as an identity for all labels by continuity. For $h\ge3$ use the lifting operation of Section 51.2 on the degree $2\le j<h$ polynomials in each increment of $b_a$. Lift the linear coefficient map that represents the complementary part as $Q' L+L^\dagger Q$, by Section 52.2. This defines $L_a$. For $h\le2$ take $L_a=0$, since every lower term is harmonic. The lifts are canonical since the coefficient operations are real linear and the cutoffs deterministic and symmetric. Define
$$
                 R_a=b_a-Q'L_a-L_a^\dagger Q.
                                                               \tag{53.3}
$$
Then $R_a\in\mathcal A_{h+\beta}$, and its limiting Taylor terms below $h$ vanish. Indeed the degree-zero and degree-one terms below $h$ already vanish. In each other such degree the sum of the lifted parts is exactly the complementary part of the full jet, and the sum of the harmonic parts is zero. The degree-$h$ term of the limit of $R_a$ is that of $b_a$. We have $L_a\in\mathcal A_{h-2+\beta}$ when $h\ge3$.

For $h\ge3$ take a symmetric real smooth cutoff $\theta_\rho$ in the two momenta equal to zero on $|(q',q)|\le 6\rho$, one on $|(q',q)|\ge 12\rho$, rescaled from a fixed cutoff for small $\rho$. It is enough to put it identically zero on a finite number of coarse scales where the construction would reach the torus edges. Set
$$
    D_a^{[\rho]}=\frac{\theta_\rho}{Q'+Q}
          \left(R_a^{[\rho]}+D_{a-1}^{[\rho]}
                                +D_{a-1}^{[\rho]\dagger}\right).
                                                               \tag{53.4}
$$
This is pointwise multiplication of the anchored symbols by a deterministic function of both arguments. It preserves the support, Hermitian and canonical properties. This step removes the entire right side in parentheses from (53.2) where $\theta_\rho=1$. For $h\le2$ take $D_a=0$. This ends the choices at this index. When $h=2$ we still process the next index, with $h=0$.

## 53.2 Inductive estimates

For $h\ge3$ we claim
$$
           D_a\in\mathcal A_{h-2},\qquad
       \|\psi_r D_a^{[\rho]}\|_{\rho,M}\le C_M r^{h-2}
                              \quad(\rho\le r\le1)           \tag{53.5}
$$
with the cutoffs of (51.6). Both conclusions are also true at any subsequently decreased value of $h$ as long as the exponent stays positive. These estimates and the preceding ones give the induction on $b_a$. Indeed $L_{a-1}$, if present, has exponent at least $h+\beta$, and any $L_i,D_i$ in a nonlinear product has exponent at least $h+2$ by $i\le a-2$, using the current target even if a previous one was larger. All $U_i$ are constant families as in Section 52. Products and centering from Section 51.2 prove the claimed estimate on $b_a$. The only previous coefficient of lower possible regularity, $D_{a-1}$, is displayed separately in (53.2).

For the proof of (53.5), on a two-momentum annulus of radius $s\gtrsim\rho$, the division with smooth annulus cutoffs costs $C_M s^{-2}$ at scale $\rho$ by (51.4) and the deterministic cutoff estimate. This is valid up to a fixed upper radius as $Q'+Q$ is positive off the joint origin. On the annulus, the expression in parentheses in (53.4) costs at most $C_M s^h$ with a slightly enlarged cutoff. Use (51.6) on $R_a$ and the second estimate of (53.5) at the preceding index, whose order there was at least $h+2$. The resulting $s^{h-2}$ sums over dyadic annuli up to $C r$ to prove the localized bound. For the difference of (53.4) between $\rho$ and $2\rho$, the changed cutoff costs $O_M(\rho^{h-2})$ by this same annulus estimate. For the change in the parentheses use $O_M(\rho^{h+\beta}+\rho^h)$ by the family estimates, and sum the bounds for the divisor alone, $O_M(\rho^{-2})$. This proves the first estimate of (53.5). The base index involves no previous $D$, completing the induction.

All actual operations at scale $\rho$ therefore have bounded $\|\cdot\|_{\rho,M}$, and $S-1=O(|\tau|^2)$ in operator norm, with derivative $O(|\tau|)$. The reduction used a finite number of steps. In particular $S$ is invertible for small $|\tau|$ uniformly in resolution. No inverse of a kernel singular at the joint origin is being used there.

## 53.3 Leading polynomial and bounds at both momenta

In what follows $N$ is the final target and $h_a=N-2a$. For every processed index define
$$
           P_{a}(u',u)=[R_a^{[0]}]_{h_a}(u',u),\qquad
                 P(u',u)=\sum_{2\le a\le N/2} P_a(u',u) .
                                                               \tag{53.6}
$$
If the order when that index was processed was larger than $h_a$, the term is zero. In particular (51.6) applies with $h=h_a$ for each $R_a$. The sum is canonical, and $P(u',u)=\overline{P(u,u')}$. All coefficients are bounded continuous functions of the labels in $\operatorname{ran}\Delta_0$.

This polynomial is nonzero in $L^2$ on the product of the two unit spheres. Take the first processed index at the final target with a nonzero harmonic test there, either $2$ if $N=N_0$ or the last resetting index. Earlier terms in (53.6) vanish and later ones have strictly smaller total degrees. On the product of spheres the separately harmonic part of this witness is orthogonal to all terms of smaller total degree, including the complementary part at the same index, since the complementary polynomials reduce by two degrees on the spheres. To verify orthogonality, homogeneous harmonics of unequal degrees are orthogonal on a sphere by integrating their Green identity in the ball, where their normal derivatives are multiplied by their degrees. Repeated splitting by the squared radius in one variable gives the assertion for smaller degrees. Different bidegrees of the same total degree are also orthogonal for the harmonic parts. A nonzero bihomogeneous polynomial cannot vanish everywhere on the product of the unit spheres by scaling. This gives the claimed strict norm. Consequently $c(n)$ in (50.2) is a nonnegative polynomial restricted to the sphere with positive integral. Its zero set has surface measure zero. In stereographic coordinates clear the positive denominator and use that a nonzero polynomial has null zero set by induction on dimension and the finite number of roots of a univariate polynomial. Also $N=4$ exactly if the constant jet of $b_2$ is nonzero, since no index $a\ge3$ can reset to four. Its variance is $g^4\sigma^2$ by (45.1) and the martingale formula in Section 45.2 (the site groups combine by orthogonality). Indeed $U_2$ at zero gives $g^2 V G(D)V$ anchored as there, and (51.3) at zero sums precisely the projected translates. Moving the input instead of the output anchor in the dagger term changes no such sum by absolute convergence.

Take $\kappa\le\rho<2\kappa$ dyadic. In $T'$ retain degrees through $A_0$ with $2(A_0+1)>2N+d-2$ and $A_0\ge N+2$. Write $\mu$ for the mean of the retained potential and $C$ for its canonical centered symbol, so the operator is $Q-\tau-\mu-C$, identifying symbols and operators. Use $|\tau-\kappa^2|<\kappa^2/2$. Both $\mu$ and $C$ have sizes $O_M(\kappa^4)$ in the scaled estimates at $\rho$. Their derivatives in $\tau$ cost at most $C_M\kappa^2$. We have for $\rho\le r\le1$
$$
        \|\psi_r C\|_{\rho,M}
              \le C_M\,\kappa^{N-h_*}r^{h_*},\qquad
 h_*=\begin{cases}
 0 & N=4,\\
 1 & N\text{ odd},\\
 2 & N\ge6\text{ even}.
 \end{cases}                                                    \tag{53.7}
$$
Indeed at indices with (53.4) the residual is the parentheses times $1-\theta_\rho$, of size $O_M(\rho^{h_a})$ by (51.6), (53.5). At the other processed indices it is bounded after localization by $O_M(r^{h_a})$, with $0\le h_a\le h_*$. For unprocessed indices the trivial bound on each coefficient suffices, as $2a>N$. These arguments still hold if the previous target was larger.

At $|q|,|q'|\le3\kappa$, all the $D$ terms in (53.2) vanish. Consequently for $u=q/\kappa,u'=q'/\kappa$ the leading centered symbol there is
$$
    \kappa^{-N} C(\kappa u',\kappa u)
       = \sum_{a=2}^{\lfloor N/2\rfloor}
               (\tau/\kappa^2)^a (E_\rho P_a)(u',u)
           +O(\kappa^\beta).
                                                               \tag{53.8}
$$
Here (51.6) bounds the error in $\|\cdot\|_{\rho,M}$ after any fixed smooth cutoff in $u',u$ supported in the indicated region. The same holds on a slightly larger region since $3\sqrt2<6$. In particular all fixed scaled derivatives of the error are uniformly $O(\kappa^\beta)$ there. Thus when $\tau/\kappa^2\to1$, the scaled symbols converge to $P$ with all such derivatives. The large-momentum bound (53.7) is needed as well as this external limit.

**Numerical.** [The congruence check](../data/check_harmonic.txt) keeps noncommuting terms for two successive divisions, and tests their absence from the linear combination on the inner support. The estimates (53.5)–(53.8) are uniform analytic bounds.
