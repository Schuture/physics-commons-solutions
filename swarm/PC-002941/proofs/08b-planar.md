# 8B. In two dimensions there are no exceptional momenta

**Proved.** The no-eigenvalue result of Sections 8–9 in dimension two holds for **every** real momentum $p$, for the laws and ranges there, their variant in Section 15.2, and the cubically symmetric variants of Section 19.1 in the same respective ranges. This does not require the additional scales of Section 28. In particular for each direction every low-frequency filtered coherent signal in the theorem has vanishing Cesàro mean square. We prove the local identities (8.11) and (8.12) directly for any single eigenfunction. The rest of the proof in Section 9 treats individual eigenfunctions. This argument uses that the boundary of a planar square has the order of the square root of its area.

## B1. A change of many independent inputs

Fix a real $p$ and suppose there is a stationary eigenfunction with positive energy $E$ as in Section 8. Let $F$ be its lift. It has the integrability in Section 8.2 on every cell, uniformly by stationarity of the norms. In each cell choose one fixed type of half-separation input. Use any bounded real continuous function $h$ of finitely many input labels around the origin, continuously differentiable in the chosen type, vanishing when the chosen input at zero is near either endpoint. Set $h_j=h(S_j\xi)$. Fix an integer $m$ so large that $h_j$ involves no chosen input at another index of the same residue class modulo $m$ in every coordinate. In a box $\|j\|_\infty\le 4R$ change just these inputs with $j\in m\mathbb Z^d$ by
$$
                         A_j\mapsto A_j+\tau h_j,\qquad
                        \tau=R^{-d/2},\qquad d=2 .              \tag{8B.1}
$$
Denote the new labels by $\xi'$. For large $R$, conditional on unchanged inputs, this is a product of increasing diffeomorphisms on the uniform intervals. Let $J_R$ be their joint Jacobian and $w_R=\min(1,J_R)$. With the sample measure multiplied by $w_R$ both the old and the new label distributions are dominated by the original probability. Moreover
$$
                              \mathbb E w_R\ge c_h>0 .
                                                               \tag{8B.2}
$$
Indeed $\log J_R=\tau\sum\partial_{A_j}h_j+O(\tau^2 R^d)$ with bounded error. Conditional on the unchanged labels the sum is of independent centered variables by the endpoint condition, of variance $O(R^d)$. Hence the log is bounded in absolute value by a fixed constant on a set of probability at least $1/2$ by the second-moment bound.

Construct $F'$ from the same eigenfunction evaluated at $\xi'$. For the vector case pull it back as in Section 8.3, with displacements now bounded by $C\tau$ everywhere by summability of the derivative majorants. At fixed geometry the diffeomorphism and its first derivative differ from identity by $O(\tau)$ in the indicated uniform norms (for the map use displacement). Use $a,b,a',b'$ for the original and pulled-back physical forms as in Section 8.3. Then uniformly over all observation cells,
$$
 \mathbb E w_R\|F'-F\|_{\rm loc}^2=o(1)
                                                               \tag{8B.3}
$$
where the local norm on a cell or a bounded enlargement is $H^2$ for scalars and field plus curl in $L^2$ for vectors. To check the assertion before pullback, approximate the cell fields and their relevant derivatives in mean square by continuous functions of finitely many input labels with values in local $L^2$. This is possible by product approximation and density on the finite factors. Use the same approximations translated to each cell with its plane phase. The errors for both samples are uniformly small by the two marginal bounds and the selected finitely many arguments change uniformly by $O(\tau)$. After pullback the vector and curl use only composition and the matrix coefficients in Section 8.3. Approximate also by smooth spatial functions on a fixed enlargement and use the uniform change-of-volume bound to get (8B.3) for these fields. This argument needs no derivative of the eigenfunction with respect to the labels.

## B2. Green identity at the critical dimension

Use a nonnegative smooth cutoff $\chi_R(x)=\chi(x/R)$ supported in $\|x\|_\infty<R$ with $\int\chi>0$, $\|\nabla\chi_R\|_\infty\le C/R$. The weak equations give
$$
 (a'-a)(F',\chi_R F)-E(b'-b)(F',\chi_R F)
          = a(\chi_R F',F)-a(F',\chi_R F).                      \tag{8B.4}
$$
Indeed the mass forms commute with the cutoff and have real symmetric coefficients. The right side vanishes with $F'$ replaced by $F$. Subtract that expression and expand derivatives. Only terms containing a derivative of the cutoff remain. By Cauchy–Schwarz on each cell and (8B.3), the expectation of the absolute value with weight $w_R$ is $o(R^{d-1})$. This is $o(\tau R^d)$ since $d=2$.

We spell out the leading term on the left to handle the lack of any mixing rate for $F$. Let $Z_j$ denote the single-input expression on the left of (8.11) or (8.12), evaluated on the old field with velocities for unit increase at $j$ of the chosen type. This is stationary in $j$ since the plane phases cancel, integrable by the local estimates and summable tails. After multiplication by $w_R$, the left side of (8B.4) differs in $L^1$ by $o(\tau R^d)$ from
$$
           c_E w_R\tau\sum_{j\in m\mathbb Z^d}
                                  \chi_R(j)h_j Z_j ,           \tag{8B.5}
$$
where $c_E=-E\lambda$ for scalars and $c_E=-E$ for vectors. Here are details.

* The center velocities for (8B.1) are the sums of the individual velocities times $h_j$ over the selected finite box, with a uniform $o(1)$ error after division of the displacements by $\tau$. This follows by uniform differentiability in the bounded input norm, directly from the smooth contraction in Section 1 or Section 14. The sums of absolute velocities over input indices for each ball are bounded, with rapidly decreasing tails. These facts also apply to the derivatives of the collar cutoffs times the displacement in the pulled-back coefficients at fixed geometry.
* On the scalar symmetric differences replace the changed field by the old one by (8B.3), the supremum estimate of Section 8.3 and the $O(\tau)$ volume per cell. The translation derivative of the old squared field integrated on a moving ball is the boundary integral against normal velocity. Its error divided by $\tau$ tends to zero uniformly in mean per cell, even for varying small directions of translation. Indeed the error is bounded by a constant times the modulus of continuity of $|F|^2$ over shifts $\le C\tau$ in a fixed cell enlargement, using the surface integral along the translation. Its expectation tends to zero by continuity, integrable supremum and stationarity of the translated squared field. One may replace the cutoff on the ball by its value at the index of that cluster at cost $O(1/R)$ in these derivative estimates. For vectors, after division by $\tau$ the pulled-back form differences have bounded coefficients with the first variation computed in Section 8.4, up to $o(1)$. Any derivative of $\chi_R$ costs another $O(1/R)$. Use (8B.3) again to replace $F'$ in these integrals. This gives the indicated stress formula per cluster with the same type of cutoff error.
* Finally one may transfer the cutoff from a cluster to the input index in the velocity sum. Their difference is at most $C(1+\text{index distance})/R$. Summing first for each selected input uses the bounded first moments of the velocity kernels and the uniform field estimates, and there are $O(R^d)$ selected inputs. All inputs with nonzero $\chi_R(j)$ were selected within the residue class. This gives (8B.5), including the tails in $Z_j$.

For the sum in (8B.5) divided by $R^d$, with the weight and prefactors removed, the $L^1$ limit is
$$
               m^{-d}\left(\int\chi\right)\mathbb E[h_0 Z_0].
$$
In fact first approximate $h_0 Z_0$ by a bounded finite-label function in $L^1$. For that function the weighted average has variance $O(R^{-d})$ by independence at large separation, and its mean converges by Riemann summation. The approximation error has uniformly small $L^1$ norm. Multiplication by $w_R\le1$ preserves the small error. Thus (8B.2), (8B.4) and $c_E\ne0$ imply $\mathbb E[h_0 Z_0]=0$. These tests determine an integrable variable, by approximation on finite input sets and nullity of the endpoints. Consequently $Z_0=0$ almost surely. Apply this to each type and translate to every input. We have obtained (8.11) or (8.12) for the proposed eigenfunction, completing the proof by Section 9 and the indicated variants.

**Scope.** In $d=3$ the boundary estimate just obtained would only be $o(R^2)$ against $R^{3/2}$. Section 8 instead uses a positive-measure family of momenta. The separate law of Sections 28–33 has a continuous coherent response for all momenta in both dimensions.

**Numerical.** [check_variation.py](../scripts/check_variation.py) and [output](../data/check_variation.txt) test the weighted tilt on growing squares and the cancellation in a finite Green identity.
