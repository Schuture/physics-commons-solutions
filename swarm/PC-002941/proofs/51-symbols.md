# 51. Anchored kernels and changes of resolution

**Proved.** We give details of the operator and coefficient estimates used in the finite-order argument. All momentum variables in this section are physical, taken in the torus $[-\pi,\pi]^d$. Any use of a polynomial in them as a multiplier will be within a cutoff strictly inside that cube.

## 51.1 Lattice representation

For a bounded function $c$ of the site labels, put $c_j=c(S_j\xi)$. An atom of an anchored symbol $b=b_0$ and its associated operator on lattice waves are given by
$$
 \begin{split}
          b(q',q)&=c\,e^{-i q'\cdot m+i q\cdot l},\qquad m,l\in\mathbb Z^d,\\
             (B u)_{j+m}&=c_j u_{j+l}.
 \end{split}                                                     \tag{51.1}
$$
Thus plane elements have the additional phase $e^{i(q-q')\cdot j}$ when the anchor is $j$. On stationary waves $u_j=e^{ip\cdot j}u(S_j\xi)$ the action at zero is $e^{ip\cdot(l-m)}c_{-m}u(S_{l-m}\xi)$, bounded on label $L^2$ by $\|c\|_\infty$. We use absolutely summable series of atoms. The adjoint replaces $b$ by $b^\dagger(q',q)=\overline{b(q,q')}$, with just the coefficients adjointed in a power series in $\tau$. Left and right composition with translation-invariant multipliers multiplies $b$ by their respective symbols at $q'$ and $q$. A product of atoms with indices $(m,l),(m',l')$ uses the second anchor at displacement $l-m'$ from the first. Its indices are $(m,l-m'+l')$ and coefficient $c\, c'_{l-m'}$. These formulas follow directly by (51.1). In using the product one can enforce the exterior supports of the two multipliers (or kernels). Indeed the symbol before centering is
$$
   \sum_j e^{i q\cdot j}
       \int b(q',v)\,e^{-iv\cdot j}\, b'_j(v,q)
                      \frac{dv}{(2\pi)^d},
                                                               \tag{51.2}
$$
where integrating the Fourier series enforces the index equality above.

Use any translation-invariant lexicographic order on sites and let $\Delta_i$ be the conditional expectation through $i$ minus that strictly before $i$. For a function of finitely many labels only those sites enter this difference decomposition. The deterministic mean is a multiplier of symbol $\mathbb E_a b(q,q)$, with the remaining operator represented by the **canonical** symbol
$$
               b^{\rm c}(q',q)=
                 \sum_{j\in\mathbb Z^d}
                    e^{i(q-q')\cdot j}\Delta_0 b_j(q',q).
                                                               \tag{51.3}
$$
Indeed decompose each atom and move the anchor of the part projected by $\Delta_i$ to $i$. The phase changes as displayed. The bounds below ensure absolute convergence, justifying this identity for series too. The operation commutes with adjoints and exterior multipliers. A canonical symbol already belongs to $\operatorname{ran}\Delta_0$ as a random variable, and is unchanged by repeating (51.3). In particular translates to distinct sites are orthogonal for **all** momenta. This representation will be used for centered insertions.

## 51.2 Size and dyadic families

For estimates we take $c$ continuous in finitely many labels lying in a union of at most $B$ lattice balls of radius $L\ge0$, with arbitrary centers. Let $H$ be one plus $|m|+|l|$ plus the largest distance of these labels from the anchor (zero for the empty list). At $0<t\le1$ and integer $M\ge0$ use the sum over atoms of
$$
                   \|c\|_\infty\, e^{c_0 L^\alpha}(1+tH)^M .
                                                               \tag{51.4}
$$
Here $\alpha>0$ can be decreased from the exponent of Section 45.1 and $c_0>0$ can be small. An estimate in $\|\cdot\|_{t,M}$ means a bound on such a decomposition. The decompositions can depend on the estimate. The constants $B,c_0$ are uniform in scales and may be increased and decreased respectively in the finitely many operations used below. For deterministic symbols of one argument use the ordinary analogous weighted Fourier sum without labels. For functions of labels alone use $m=l=0$.

Products at the same scale cost the product of the bounds, up to constants depending on $M$. Use (51.1), $H_{\rm new}\le C(H_1+H_2)$, the sum of the ball counts, and radius the larger of the two. For pointwise multiplication of symbols use addition of indices and the same estimate. Taking the mean, adjoint, or conditional expectation over any subset of labels is bounded in these estimates. For (51.3) each atom gives at most $CB(1+L)^d$ terms with a factor two in sup norm, and the distance and indices after moving the anchor are bounded by $CH$. The polynomial in $L$ is absorbed by decreasing $c_0$. Conditional expectation preserves continuity and may discard variables. This proves all the assertions about the operations, including in the original operator norm by summation.

A smooth cutoff supported on a ball of radius $C r\le C$ in one or both arguments, with uniformly bounded derivatives in rescaled coordinates through every fixed order, has deterministic Fourier bounds $C_M$ at $t\le r$. For $k$ total coordinates, integration by parts gives coefficients bounded by $C_J r^k(1+r|\nu|)^{-J}$, and we sum at $J>M+k$. A scale-independent smooth extension on the torus can be used at a bounded number of coarse scales. For localized polynomials of degree $j$ homogeneous about zero there is the extra factor $r^j$.

A family $b^{[\rho]}$, $\rho=1,1/2,1/4,\ldots$, belongs to $\mathcal A_s$, $s>0$, if
$$
 b^{[\rho]}=\sum_{t\ge\rho} b_{(t)},\quad
 b_{(t)}= b^{[t]}-b^{[2t]},\quad b^{[2]}=0,\qquad
                  \|b_{(t)}\|_{t,M}\le C_M t^s               \tag{51.5}
$$
for every fixed $M$ and the sums indexed by dyadic scales. In particular $b^{[\rho]}$ has bounded $\|\cdot\|_{\rho,M}$ since $t\ge\rho$. Products preserve the minimum exponent by taking first differences. The linear operations just discussed preserve the exponent. The limit $b^{[0]}$ exists uniformly with continuous dependence on labels and its jets at zero of integral degrees $j<s$ exist by summing $C t^{s-j}$ for the derivatives. Limits here can be taken before application of $\Delta_0$ in the uniform norm. A constant family with all ordinary moments in (51.4) belongs to all $\mathcal A_s$.

### Localized Taylor estimate

Let $h$ be a nonnegative integer, $\beta=1/2$, $b\in\mathcal A_{h+\beta}$, and write $x=(q',q)$. Suppose $b^{[0]}$ has vanishing Taylor terms of degrees $<h$ at zero for every label configuration. Denote its degree-$h$ homogeneous term by $P_h$. For $\rho\le r\le1$ use a smooth cutoff $\psi_r$ supported at $|x|\le C r$ with the rescaled bounds just stated. Let $E_\rho$ be conditional expectation keeping only labels within $1/\rho$ of the anchor. Then
$$
 \|\psi_r b^{[\rho]}\|_{\rho,M}\le C_M r^h,\qquad
 \|\psi_r(b^{[\rho]}- E_\rho P_h)\|_{\rho,M}\le C_M r^{h+\beta}.
                                                               \tag{51.6}
$$
Only small $r$ needs proof, and it suffices to use dyadic radii up to fixed factors.

First one can replace $b^{[\rho]}$ by $E_\rho b^{[\rho]}$ at cost $O_M(\rho^{h+\beta})$. In the increment at $t\ge\rho$, any affected atom has $H\ge 1/\rho$, so using moment $M+J$ at $t$ gains $C_J(\rho/t)^J$ in the $\rho,M$ estimate. Sum with $J>h+\beta$. The conditioned increments at $\rho\le t<r$ now cost $O_M(r^{h+\beta})$ directly. For $t\ge r$ expand each atom through degree $h$ about $x=0$. After the cutoff, the remainder of the exponential is bounded in the deterministic Fourier sum at scale $\rho$ by
$$
       C_M (rH)^{h+1}(1+\rho H)^M .
$$
For $rH\le1$ use the ordinary Taylor bound also for derivatives in the rescaled coordinates and the cutoff estimate. For $rH>1$ estimate the translated Fourier coefficients of the cutoff and the individual Taylor terms. The label weights can be included with the same estimate, increasing the constant or using $2M$ moments before the bound. This gives $C_M t^{h+\beta}(r/t)^{h+1}$ per increment, summable to $O_M(r^{h+\beta})$. The Taylor polynomials of the remaining $t\ge r$ terms add to $E_\rho P_h$ up to the polynomials of the omitted $t<r$. Their coefficients of degree $j\le h$ have a decomposition of size $\le C\sum_{t<r} t^{h+\beta-j}$ without distance weights. After conditioning all distances in those coefficients are at most $1/\rho$, so multiplication by the cutoff monomial costs just $C_M r^j$ in the desired estimate. The same reasoning bounds the cutoff of $E_\rho P_h$ by $C_M r^h$. This proves (51.6). Conditioning was used to avoid imposing large distance moments on a limiting Taylor coefficient. Also $E_\rho P_h\to P_h$ uniformly by the summable series of finite-label functions, and $E_\rho$ commutes with $\Delta_0$ by independence.

### Lifting lower polynomial terms

We record a complementary estimate. In the degree-$j$ Taylor polynomials, $2\le j<h$, of $b_{(t)}$, apply any fixed linear operations on their finite list of coefficients to form homogeneous polynomials of degree $j-2$. Multiply these by a fixed smooth cutoff at scale $t$, equal to one near zero. The sum of all these lifts over $t\ge\rho$ belongs to $\mathcal A_{h-2+\beta}$, and multiplying by either squared radius gives a family in $\mathcal A_{h+\beta}$. Indeed forming the coefficients costs $t^{-j}$ by (51.4) with $j$ more moments, and the two polynomial cutoff bounds give $t^{j-2}$ and $t^j$ respectively. The lifts have the specified jets in the limit through degree $h-3$ by convergence of the derivatives. After multiplying by a squared radius, their limiting terms through degree $h$ are exactly the corresponding polynomial multiples, with no degree-$h$ term. Derivatives on the cutoff at zero contribute zero at each scale. All the cutoffs can be chosen inside a prescribed fixed neighborhood of zero and symmetric in the two arguments.

## 51.3 Cumulants

We give an estimate for use with a **fixed** number of operations on the original kernels, followed by graph orders tending to infinity. For centered symbols bounded in every $\|\cdot\|_{\rho,M}$ uniformly, the unweighted joint cumulant estimate (16.10) holds with the same form $(Cl)^{Cl}$ at block size $l$, uniformly in momenta. For fixed $l$ all fixed derivatives in $\rho$-scaled momenta and all fixed powers of $\rho$ times anchor distances are allowed.

Indeed expand in atoms. Fix the atomic label sets and let the anchors vary. If the graph on the $l$ sets joining overlapping label sets is disconnected the joint cumulant vanishes by independence. Otherwise choose a connecting tree. There are at most $l^l$ choices. For each edge the relative shift of the child has at most $C B^2(1+L_i+L_j)^d$ possibilities by the two ball covers. The product of these factors is bounded by $(Cl)^{Cl}\prod_i e^{c_0 L_i^\alpha}$ since $\sup_{x\ge0}(1+x)^{dl}e^{-c_0 x^\alpha}\le(Cl)^{Cl}$. Use the elementary cumulant bound in Section 16.3 for each such choice and sum the coefficients. The overlap paths bound each anchor distance by $2\sum_i H_i$, so the polynomial and derivative assertions follow by (51.4) at fixed $l$. The frequency suprema are valid before summation. This proof does not assume independence of the unexpanded symbols.

**Numerical.** See the lattice product, covariance, and cutoff checks in [the test output](../data/check_harmonic.txt). In particular, moving the anchor without its change of Fourier phase would give the wrong identity in (51.3).
