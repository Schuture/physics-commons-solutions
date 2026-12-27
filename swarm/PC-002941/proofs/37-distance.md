# 37. The averaged response at large distance

**Proved.** This section proves (34.1). The averaging takes place in just one variable at a sufficiently high level of the **fixed** hierarchy. Because the two terminal sets of balls are held fixed as in Section 35, the estimates are in ordinary operator norm from cube to cube. No regularity of the source or test field will be needed.

## 37.1 Replacing one level by a common variable

Let $N$ be a large integer, $D=|i-j|\le N$ and $e^{-N}\le\eta\le E/4$. Use a box around the input cube of radius $B=\lceil e^{40 N}\rceil$ in cell coordinates, containing both terminal neighborhoods $\mathcal J$. Let
$$
           l=\max\{l_0,\lceil\log\log(400 N)\rceil\}.
$$
Then $R_l\ge \exp(400N)$ by (34.3). By the winner estimate in Section 28.2, with probability $1-O(e^{-350N})$ the variable of level $l$ is the same for the whole box. This success event uses only the priorities at this level. On success write $t$ for the common variable. It has the one-variable density of Section 34.2 and is independent of the other levels and of the terminal jitter and iid $\xi$ variables, also after conditioning on the priorities.

For the expected block $Q_j U R(z)V Q_i$ and for its first $z$ derivative, replace level $l$ by this common variable **in the entire lattice**. We claim the error is $O_E(e^{-3N})$. To justify, the exceptional event costs at most $C\eta^{-2}$ times its probability for either law, by the full resolvent bound with weight $w$ and its derivative. On success, use common remaining inputs and integrate in the following coordinates in both expressions.

* Instead of the $\xi_j$ for $j\in\mathcal J$ use $b_j\in[1,2]$. For this change the old argument of the $\xi$ density is
$$
            10\left(b_j-\tfrac32-\sum_m a_m U_{m,i_m(j)}\right),
$$
with factor 10 in the density. It is identical in the two configurations since the raw level inputs in this box agree. The $b_j$ in the integral are now independent coordinates, in the sense of Lebesgue integration.
* Use (35.1)–(35.2) to integrate over the same $d_{\mathcal J}$ in the fixed domains there. Include the jitter densities at (35.2) and the positive Jacobian. All other displacements and centers are determined by the fixed point. All densities can be used on the full indicated domains, taking value zero outside support. Changes of variables are conditional on the origin and other auxiliary inputs, so the possible dependence of $\mathcal J$ on the origin is harmless.

The resulting weights differ by $O_q(B^{-q})$ for every $q$, uniformly in the integration variables. In fact the two sets of corrected centers agree up to $O_q(B^{-q})$ in the inner half of the box and agree **exactly** on $\mathcal J$. The rapid change estimate (14.5) and its contraction proof hold with the extra columns of Section 35.1. They also hold for the first $d_{\mathcal J}$ derivative of $c^\mathcal J$. For this last assertion subtract the differentiated fixed point equations, use the same contracting derivative on the difference, and use the rapid change bound on the undifferentiated coefficients in the inner three quarters. The inhomogeneous term is then rapidly small in the inner two thirds by the kernel tails. Inverting with the summable derivative majorant gives the result in the inner half. This proves the assertion about the weights by (35.2). The integration domains have volumes bounded by a fixed constant.

For the operators use (36.1). In the inner third of the box all the bounded factors of Section 36.2 differ by $O_q(B^{-q})$ in unweighted block norm on that subbox. Indeed the kernel differences there obey the mean value bound by (36.4) and the center changes, using the identical self blocks. The exterior restriction to the terminal cube only meets a kernel singularity on **fixed** balls. For the ball inverse or a product, insert differences as in Section 29.2, using the rapid tails to bound terms that leave the inner half. For $S^{-1}$ insert the difference of $S$ between its two inverses. At $y=0$ in (36.5)–(36.9) we have $r_y=\eta$. A trip from either terminal to outside the inner third by a bounded number of factors is negligible. More explicitly, if a jump of length at least $B/C$ is needed, use (36.8) centered at the terminal with the cap large. Its weight outside that radius is at least
$$
          \exp[c_E\min(\eta B/C,\Omega(B/C))].
$$
The same conjugation bound holds for the finite products before reaching an exterior intermediate site, and from the other terminal by adjoints. This dominates any fixed power of $B$ or of $\eta^{-1}$. Thus inserting a difference of bounded factors in a finite product costs a rapidly small term plus $C_{E,q}B^{-q}$ times a fixed power of $\eta^{-1}$ for the inverses. The same reasoning applies with one $z$ derivative. This proves the replacement assertion. In particular no assumption of small operator-norm changes of translated sharp indicators was used.

## 37.2 The contour for the single variable

In the modified integral, condition on all other inputs and keep $b_{\mathcal J},d_{\mathcal J}$ fixed in their integration domains. Outside $\mathcal J$ the only dependence on $t$ is through the addition $a_l t$ to $b$. The **weight** in this integral, including the $t$ density, has bounds (34.2) uniform in all these choices. Indeed it is a product of a bounded number of the stated smooth densities composed with (35.2) and the affine $\xi$ arguments, and the Jacobian uses one derivative in the inverse coordinates. Apply Sections 34.1 and 35.3. The derivatives in $t$ of the entire weight vanish at $\pm1$ due to the $t$ density.

Use (36.5)–(36.10) and extend the weight by the same rule. The rectangle identity of Section 30.4 applies in operator norm after taking matrix elements. At the upper side the bound is
$$
 \frac{C_E}{a_l y_m}
        \exp[-c_E\min(a_l y_m D,\Omega(D))].                  \tag{37.1}
$$
Here the fixed positive $E^\mu$ is absorbed into constants. By (36.6), (36.9), (36.10) the area integral has norm at most
$$
       C_E e^{-c m}\int_0^{y_m}
                     (y/y_m)^m(a_l y)^{-2}\,dy
             \le C_E e^{-c m}a_l^{-2}y_m^{-1}.                 \tag{37.2}
$$
All remaining integrations preserve the bounds up to a constant since only a bounded number of terminal variables with bounded domains have had their densities included in the weight. For one energy derivative, one more inverse factor suffices. In particular with fixed $m=10$ the mean block and its first energy derivative have bounds $C_E(1+a_l^{-3})$, by the same formulas with the extra factor $C_E/(a_l y)$ for the derivative.

First take $D$ large, $N=\lceil D\rceil$, $\eta\ge e^{-N}$ and $m=N$. The choice of level gives $a_l^{-1}=O((\log\log(e^e+N))^2)$, and $y_m^{-1}=O(v(N+1))$. Thus $a_l y_m D\ge c\Lambda(D)$. The polynomial or logarithmic prefactors are absorbed by decreasing the constant in the exponent. Equations (37.1)–(37.2) and the replacement error give the first bound in (34.1) for these heights.

For smaller heights use the derivative estimate with $N=\lceil|\log\eta|\rceil$. The replacement still holds since $D\le N$. The derivative bound grows at most as $C_E(1+|\log\eta|)^6$, using even the crude $l=O(1+N)$. It is integrable in $\eta$, and the cost of traversing the last heights below $e^{-\lceil D\rceil}$ is at most $C_E e^{-D/2}$. This proves the block limit in operator norm and gives (34.1) also there. On a bounded range of $D$ use the same derivative argument for all sufficiently small heights and the ordinary $C/\eta$ bound at larger ones. The constants are uniform in the terminal cubes. For global convergence use the summable majorant in (34.1) to remove distances beyond any fixed large number, then the uniform derivative estimate for the finitely many remaining relative offsets. Row and column summation proves convergence in global operator norm. This establishes the first line of (34.1).

## 37.3 The unfiltered plane sheet

By stationarity the expected operators are translation invariant. The first line of (34.1) gives the following derivative control for their Fourier symbols $F$, also at the boundary, with
$$
                   h_1(t)=\log(e^e+t)[\log\log(e^e+t)]^4 .
$$
For any unit direction $n$, uniformly in $p$,
$$
          \|\partial_n^m F(p)\|
              \le C_E^{m+1}[(m+1)h_1(m+1)]^m .                \tag{37.3}
$$
Indeed the derivatives of the conjugation by a plane phase have block norms at most $(|i-j|+C_d)^m$ times the block bound. Split off the constant phase between the two lower corners and differentiate the within-cell multiplications, which are bounded with all their derivatives. This gives operator-norm derivatives of every order by summation, since the bounds are summable. To check (37.3), retain half the exponential for summability and maximize the weighted powers with the other half. For $r\ge r_0=(m+1)h_1(m+1)$ one has
$$
              h_1(r)\le C h_1(m+1)(r/r_0)^{1/2}
$$
by $h_1(r_0)\le C h_1(m+1)$ and $r h_1'(r)/h_1(r)\to0$. The first of these two elementary facts follows by taking logs of $r_0$ and comparing with $\log(e^e+m+1)$, then repeating for the second logarithm. Thus $(r+C_d)^m e^{-c\Lambda(r)/2}$ on this range is bounded by $(C' r_0)^m$ times a constant, using boundedness of $x e^{-c'\sqrt x}$ for $x\ge1$. The shorter range is immediate. Norm differentiability of the phase conjugation is differentiability of symbol translates in the uniform essential-supremum norm. This yields a smooth representative, for instance by convolving the symbol with a smooth approximate identity and using uniform norm convergence of every derivative. For continuous functions the uniform and essential uniform norms agree. Thus (37.3) holds everywhere. For $U=V=1$ this is precisely $G$ by the superposition and boundary argument in Section 30.1 and (32.1).

The same bounds (37.3) hold for $\mathcal L$ of Section 30. Indeed the scattering operator divided by $z$ also equals
$$
                       \lambda I+z\lambda^2 I R I
$$
by the resolvent identity. The symbol in question is that of its expectation. The mean first term is constant as a multiplier and the other term uses $U=V=I$ in (34.1). Equality of the symbols follows first at positive height by (29.4) or that operator identity before compression, and then at zero by convergence and continuity.

On any normal line of momenta $pn$, the compression $T_n$ is fixed. On $|p|\le b_0/4$ use (37.3) for $G$ directly. For $|p|> b_0/4$ use the identity (32.3) with $\mathcal L$. The two scalar factors $(p^2-z)^{-1}$, $z(p^2-z)^{-2}$ there have $m$th derivatives bounded by $C_E^{m+1}m!/(1+p^2)$ by Cauchy estimates with a fixed small disk radius, since $E$ is small. The product rule then gives (37.3) for the **integral** of the derivative norm of $G^\perp$ on the line. All derivatives tend to zero at either end. Integrate by parts $m$ times in (28.5) and choose $m$ the integer part of $\epsilon_E |y|/h_1(|y|)$ for sufficiently small $\epsilon_E>0$, using $m=0$ for bounded $y$. The resulting bound is the second line of (34.1). This use of $\mathcal L$ ensures that the estimate is for an unsmoothed sheet. The local responses of the two media near a source can have different regularity, which is why (36.1) and the fixed terminal coordinates were used.

**Numerical.** [The finite decay tests](../data/check_decay.txt) include the optimized spatial moment and Taylor majorants. Constants in this large-distance result are qualitative. We make no assertion about an experimentally attainable onset of the bound.
