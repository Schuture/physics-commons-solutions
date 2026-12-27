# 4D. Exponential bounds on averaged transmission and localization

**Proved.** This is a strengthening of the stretched exponential estimates in Section 4C. It uses the short transfer expansion, a finite change to approximately past-dependent coordinates, and an angle integration argument. It applies both to Section 1 and to the absolutely continuous diffraction version in Sections 14–15.1. For the former one may skip the details about auxiliary inputs and moving cuts. The only part of Section 4C needed for the transmission result is the setup in C1. We use Section 7 for a product estimate. That section only needs Section 4.2 and the stack results, independently of this file.

Let $\mathcal J$ be as in (C1), with the cutoff of Section 15.1 for that version, reducing $\epsilon_0$ if needed. In the same physical parameters, on the line with identical host leads, there are $c,C'>0$ such that
$$
 |\mathbb E\, t_N|^2\le \mathbb E\mathcal T_N
                 \le C' \exp(-c\epsilon^2 N),\qquad
 \epsilon=W^2/p,\qquad E\in\mathcal J .                       \tag{D1}
$$
Here $t_N$ denotes amplitude and $\mathcal T_N=|t_N|^2$. Constants are uniform if $k/p$ stays bounded away from zero, as it does for slabs in the specified compact contrast sets. Without that lower bound multiply the rightmost side by $(1+p/k)^2$. In particular this gives an exponential coherent amplitude bound of order $k^6$ in the rate at low frequency for every fixed nonzero slab contrast. The **mean power** rate has matching order from the other side by (4.1) and Jensen's inequality. We do not assert equality of these rates.

On every compact interval $J_0\subset\mathcal J$, with fixed physical parameters, the eigenfunction estimate improves to
$$
 \mathbb E\sum_{E_s\in J_0}\|\chi_j\psi_s\|_w\,\|\chi_m\psi_s\|_w
    \le C(J_0)\exp\left(-c\inf_{E\in J_0}\epsilon(E)^2\,|j-m|\right).
                                                               \tag{D2}
$$
This gives (C3)'s dynamical conclusion with exponential decay. The prefactor here can deteriorate as the interval approaches zero or the weak-scattering limit. The method does not use a bound on the amplification of a small error through an arbitrarily long product at real energy.

## D1. Coordinates and locality

Use $A_j$ as the independent uniform labels of the two laws and call all other independent inputs auxiliary labels, grouped by cell. Allow $A_j$ to range in $[a-\delta,2a+\delta]$ for a sufficiently small fixed $\delta>0$. The gap equation is recomputed. In Sections 14–15 keep the function $h$ **fixed**. It is only the original law which needs to give the prescribed uniform intensity. All geometric and strict contraction bounds, (2.9) with $0.51,0.19$ in place of $0.50,0.18$, and the uniform expansion (2.6) continue to hold on this enlarged set by the strict estimates and continuity, choosing $\delta$ small enough.

Write $B_j$ **in this file** for the real matrix $M'_j$ of (2.6), before the constant conjugation of Section 4.3. Its normalized difference $(B_j-R(p))/\epsilon$ is bounded with two bounded derivatives in the $A$ inputs, using the sum of absolute values of all entries of the first and second derivative arrays. The functions and their first derivatives in this norm change by $O_s((1+r)^{-s})$ for any $s$ if inputs at distance $\le r$ are unchanged. Also a first derivative in $A_i$ is $O_s((1+|i-j|)^{-s})$. These assertions are uniform in the small parameter. We give details because the derivative estimates will also be used for products in changed coordinates.

* The moment series estimates of Sections 1–2 and 14 allow any two displacement derivatives here by their factorial bounds. For the contracted variable, differentiate twice. The first derivative uses the summable convolution majorant for the inverse of the linearization. The second uses the same inverse applied to products of first derivatives and direct kernels with two derivatives. Thus the total second derivative bound follows by the triangle inequality on the two input sums. In a change of a far exterior, use the first derivative equation again. Its coefficients change rapidly little at the observation cell and throughout a box of half the radius by locality of the values and bounded second derivatives. Outside that box the convolution tails are rapidly small. This controls the difference in the **sum** norm, using the same inverse and uniformly bounded first derivative sums. In Section 14 only the auxiliary inputs enter $X$, with fixed finite range. Section 14 gives $h\in C^{2,1/2}$.
* Smooth convolutions in (2.5) and (15.3) preserve these properties by splitting at half the distance and using the summable derivative and moment bounds. The cell remainders in (2.2) and (2.6) admit the same estimates with two derivatives. For instance in physical coordinates the transfer is analytic in lengths and $W$ at fixed $p$, on a uniform neighborhood of all lengths and strengths involved. Changing derivative scale costs at most $C/p$ in the order-three remainder and its first two length derivatives. The order-one term is bounded by the zero-mass identity. The cancellation in (2.4) is an identity in the labels. Thus after division by $\epsilon$ all the bounds are uniform.

At a physical Dirichlet end, let the angle of the allowed line in the transformed coordinates be $\alpha$ on the left and $\beta$ on the right, modulo $\pi$. At a nominal fixed end these come from applying $e^{-WU_j}$ to the vertical line. For moving cuts also transport the line through the corresponding host length in scaled coordinates as in (15.1), before applying that matrix. The host factor is independent of $A$, uniformly bounded with bounded inverse since $E/p^2$ is bounded. It depends on auxiliary inputs of fixed range. The angle has first and second $A$ derivatives of size $O(|W|)$ with the preceding locality (for values compare with the host factor unchanged). The same is true for the derivative difference estimates just proved. Angles can always be lifted close to the untransformed host value.

## D2. A surrogate product with a moment bound

We first produce real unimodular matrices $\widetilde B_j$ on the same labels with
$$
  \|\widetilde B_j-B_j\|+\sum_i\|\partial_{A_i}(\widetilde B_j-B_j)\|
                 =O_s(\epsilon^s)\qquad\text{for every }s .
                                                               \tag{D3}
$$
They have bounded total second derivatives of size $O(\epsilon)$. For independent labels with the half-separation interval symmetrically enlarged by any $0\le r\le\delta$ sufficiently small, and arbitrary fixed exterior labels to the left and right of a length $N$ word, these matrices will satisfy
$$
 \mathbb E\|\widetilde B_{N-1}\cdots\widetilde B_0\|^{-q}
                    \le C e^{-c\epsilon^2 N}
                  \qquad\text{for some fixed }0<q<1 .          \tag{D4}
$$
Uniformity in the exterior means that the product uses actual values of the exterior, with expectation only over the word. The exterior is allowed throughout the enlarged set.

Use the finite version of the change in [Section 7.1](07-mean.md), with the same backward products but with $n=\lfloor\epsilon^{-1/8}\rfloor$. Use $B$ as the matrices, $x$ for all inputs and $r_-(x)$ for the configuration retaining only the strict past with all other inputs fixed at allowed reference values. Define
$$
 C_n(x)=P_{r_-(x)}(-n,0)^{-1}P_x(-n,0),\qquad
 A'(x)=C_n(\mathcal T x) B_0(x) C_n(x)^{-1}.
$$
Here $\mathcal T$ is the shift, distinct from the subscripted power. All products up to $n+1$ and their inverses are bounded uniformly since $\epsilon n=o(1)$. Their total first and second derivatives are $O(\epsilon n+(\epsilon n)^2)$ by the product rule. If $x,y$ agree on the strict past, successive differences of $P_y(-l,0)^{-1}P_x(-l,0)$ through $l=n+1$ are $O_s(\epsilon(1+l)^{-s})$ even in first derivative sum norm, when treating the common past as shared variables and the two futures separately. Indeed the new factor in the middle differs from identity by the difference of the two step matrices times a bounded inverse. This difference and its first derivatives have the indicated estimates by D1, including derivatives in the separate far inputs. Its second derivative sum is at most $C\epsilon$ without decay. For $C_n$ one has the stronger $O(\epsilon)$ total second derivative bound as well. In the preceding localization proof the difference in **second** derivatives of a single normalized step is rapidly small for shared inputs, including the tails of the two derivative arrays. To see the tails, multiply a majorant for each input path in the twice-differentiated contraction by $(1+\text{distance to that input})^s$ and use the finite moments of every convolution kernel along that path, including the inverse majorant. In comparing the second derivative equations in a common neighborhood the new coefficient $D^2h$ changes at most as a fixed positive power of the displacement difference. This again gives rapid decrease. Summing the successive differences proves the bound. Equivalently a polynomial bound in $\epsilon^{-1}$ on these second derivatives would suffice in the comparison below.

Thus $C_n-1=O(\epsilon)$ with uniform rapid locality of that size, by truncating its series at half the comparison radius and using D1 on the remaining products (at most a polynomial in the radius is lost). The transformed step $A'$ is $R(p)+O(\epsilon)$ with the same type of locality. If $x,y$ agree **through zero**, the finite ratios compose exactly, and the ratio for the shifted inputs equals
$$
 B_0(y)P_y(-n+1,0)^{-1}P_x(-n+1,0)B_0(x)^{-1}.
$$
The use of $n-1$ instead of $n$ costs $O_s(\epsilon^s)$ for all $s$ by the successive difference estimate. Thus the two values of $A'$ agree up to this error also in first derivatives, with the specified identification of variables. Freeze the inputs strictly after zero in $A'$ to give $A^{\rm p}$. Take
$$
            \widetilde B_0(x)=C_n(\mathcal T x)^{-1}A^{\rm p}(x)C_n(x)
$$
and use shifts. This proves (D3). It is the product of the $A^{\rm p}$ steps that can be estimated using the past.

Here are the details ensuring positive drift. For any of the specified iid laws on the enlarged intervals, (4.1) holds with its corresponding spectral density, uniformly bounded below. Indeed (2.12) applies with $0.19$ and the actual variance. The proofs through Section 4 use just the enlarged estimates above, the gap, and uniform averaging in labels of length bounded below. For Section 15 the physical cuts stay admissible. Conjugate $B$ by the constant matrix of Section 4.3, and use the resulting constant coordinates on $A'$ and $A^{\rm p}$ too. As in Section 7.1 the new mean may again be made a scaled rotation by $1+O(\epsilon)$, since now $\theta\sim p\gtrsim\epsilon^{1/3}$. The two renormalizations for $A'$ and $A^{\rm p}$ differ by $O_s(\epsilon^s)$ by (D3) and the explicit column formula in Section 4.3 (losses are polynomial in $1/p$). Their centered $b$ coefficients in (4.9) therefore have spectral densities at the respective doubled angles differing by $o(1)$ by uniform rapid covariance decay.

Apply Section 4.2 to $A'$ using the damped directions from Section 4.3 transported by these additional real coordinate changes. The $O(\epsilon^5)$ matrix error is unchanged in order. The remote-direction approximation is preserved since $C_n$ is uniformly rapidly local, and bounded real changes act on the disk with uniformly bounded Euclidean Lipschitz constants here. The exponent is the same up to (4.8) since these endpoint factors telescope. So the new coefficient in (4.10) for $A'$, and hence for $A^{\rm p}$, is bounded below. Sections 7.2–7.3 now give (D4). In those two subsections a bit can be any independent input vector. The only decay requirements are uniform $O(\epsilon^5)$ truncation at distance $\lfloor\epsilon^{-1/8}/10\rfloor$, and summability of the changes in the centered normalized coefficients upon changing the past at distance $l$. Uniform rapid locality gives both. The argument starts with an arbitrary prescribed past. The future exterior affects only the bounded endpoint changes in (D4).

## D3. Short blocks and a change of integration variables

Take $L=\lceil\epsilon^{-2/3}\rceil$. We use blocks of $L$ to $2L$ cells. Write $T_i$ for a block product of $B$ in consecutive blocks $i=1,\dots,M$ of lengths $L_i$. Use $v(t)=(\cos t,\sin t)^T$ on the real projective circle (angles modulo $\pi$), with Lebesgue measure $dt$ of total mass $\pi$. Let
$$
       f_i(t)=\arg T_i v(t),\qquad g_i(t)=\log\|T_i v(t)\| .
$$
Use the lift close to $t-p L_i$. In fact the angle error and $g_i$ are $O(\epsilon L)$ and all partial products within one block have norms and inverse norms $\le1+C\epsilon L$. For the labels of each block use coordinates $x_i$ equal to its first label $A$, with the remaining real coordinates the other $A$ labels **minus** its first. Denote these remaining coordinates by $z$. This has Jacobian one. At fixed $z$ differentiation in $x_i$ means simultaneous increase of the block's $A$ labels.

Starting with a fixed angle $t_0$, let $t_i=f_i(t_{i-1})$. We also allow the starting angle $t_0=\alpha$ and the last output $t_M$ replaced by $f_M(t_{M-1})-\beta$, as in the Dirichlet problem. In what follows regard the **internal** angles as separate variables, with equations
$$
          F_i(x,z,t)= f_i(t_{i-1})-\mathbf1_{i=M}\beta-t_i=0
                               \pmod \pi .
$$
Set $\beta=0$ for the fixed initial angle experiment. Auxiliary inputs and all exterior labels are held fixed. Use the real lifts in label differences. With $D_{ij}=\partial_{x_j}F_i$ at **fixed internal and output angles**, including derivatives of $\alpha,\beta$ when present, there are bounds
$$
         c\epsilon L\le D_{ii}\le C\epsilon L,\qquad
           \sum_{j\ne i}|D_{ij}|=o(\epsilon L).                 \tag{D5}
$$
These are uniform for arbitrary angles, on the entire enlarged label cube, without imposing the equations.

To see this first differentiate a block with respect to **all** half-separations. Its angular derivative is (4.4) on the transformed block with initial $v(t)$, divided by $\|T_i v(t)\|^2$, since $y^T J\,dy$ is squared radius times angular differential. Apply the proof of (4.3), with (C6) for open ends. The cross-term error relative to the scale $\epsilon L$ is $O((\epsilon+1/L)/p)=o(1)$ and the remaining positive margin is at least $0.49-0.19$ before lower-order errors. The size of the whole derivative is also at most $C\epsilon L$. Derivative costs for all exterior half-separations in absolute sum are at most $C\epsilon$ by summing the first moments of the local majorants of D1 across the two ends of the block, using bounded partial products. This proves both estimates since perturbations of $\alpha,\beta$ cost at most $C|W|=o(\epsilon L)$, by $|W|=\sqrt{\epsilon p}$. The bounds also apply to separate segments using their own fixed exterior labels. For the $\widetilde B$ matrices the same bounds follow by (D3) and the polynomial size of $L$.

For given $z$ the permitted $x$ form a rectangular box. The Jacobian of $x\mapsto(t_1,\ldots,t_M)$ in absolute value is $|\det D|$. Indeed the derivative of $F$ in the outputs is lower triangular with diagonal $-1$. This map is one-to-one. For given outputs, the differences of the lifted $F$ between two solutions would have to be multiples of $\pi$. By the small angular errors and small variations of $\alpha,\beta$ these differences would be zero. Integrating (D5) on the straight segment between the two points and taking a largest component of their difference proves uniqueness. The same argument applies on any rectangular product of intervals contained in the enlarged cube and to all replacements just described. Hence expectation in a finite word, even with positive weights depending on the trajectory, can be calculated by integrating over $z$ and the angles, with density
$$
           \left(\prod_{j\ \mathrm{in\ word}} |I_j|^{-1}\right)
                     \frac{\mathbf1_{\{\mathrm{solution}\}}}{|\det D|},
                                                               \tag{D6}
$$
where $I_j$ is the label interval for $A_j$, using the unique preimage. This uses only ordinary substitution, with box faces of measure zero. Integration over auxiliary inputs is unchanged.

### Stability of the angle integral

We give explicit comparisons to prevent long products or a constant to the power of the word length from entering the estimates. In either comparison below, continue the angle equations from $F$ to $F'$ for a replacement by linear interpolation of the lifts, and likewise interpolate the $g$'s. No representation of the interpolated equations by physical matrices is needed. Estimate (D5) holds throughout by convexity. Write $b_i$ for bounds on
$$
   \frac{|F_i'-F_i|}{\epsilon L}
$$
at the same labels and angles. The displacement of $x$ along continuation has speed bounded componentwise by the inverse of $D/(\epsilon L)$ in absolute value applied to these bounds. Its row sums are bounded by (D5) and the geometric series after taking out the diagonal. For the second comparison below we will also bound its off-diagonal decay. If the integrated displacement bounds fit inside the enlargement of each label interval, the continuation exists all the way by the implicit function theorem and compactness. One can use strictly wider intervals than those bounds. Thus the replacement integral counts every point needed in the original integral. The cost in the factor from interval lengths in (D6) is at most $\exp(C\sum_j r_j)$ for enlarging both ends of interval $j$ by $r_j$ (lengths bounded below).

At the two corresponding preimages let $D,D'$ be the angle Jacobian matrices and compare positive weights of the form
$$
         \exp\{-\textstyle\sum_i q_i g_i(t_{i-1})\},\qquad 0\le q_i\le2 .
$$
One has
$$
 \frac{|\det D'|}{|\det D|}
 \le \exp\!\left(\frac{C}{\epsilon L}\sum_{ij}|D_{ij}'-D_{ij}|\right),
 \qquad
 \frac{\text{old weight}}{\text{new weight}}
          \le\exp(2\textstyle\sum_i |g_i'-g_i|).                 \tag{D7}
$$
In the first estimate use $I+(D'-D)D^{-1}$, bound its absolute determinant by the product of its row lengths and then by the exponential of the sum of absolute perturbation entries. The row sums of $D^{-1}$ suffice. These comparisons allow any shared nonnegative test of the outputs. There is no differentiation through the long product.

**First comparison.** Replace $B$ by $\widetilde B$ throughout the word with fixed initial angle and no terminal subtraction. The bounds $b_i$ and the changes in each $g_i$ and each derivative row in sum norm at fixed inputs are $O_s(\epsilon^s)$ for every $s$. This follows from (D3) by the product rule on a single block with bounded partial products and their inverses. The total first and second derivatives per block in label sum norms are at most polynomial in $1/\epsilon$, again by the product rule. Thus the continuation displacements and the resulting changes in each derivative row and each $g_i$ are still smaller than every power of $\epsilon$. Use the same enlargement $r_j=\epsilon^6$ throughout. For $N$ cells the total comparison factor in (D6)–(D7) is at most $\exp(CN\epsilon^6)$.

Integrate also over the starting angle with normalized Lebesgue measure. For every unimodular real matrix $T$ and $0<q<1$,
$$
 \|T\|^{-q}\le \int\|T v(t)\|^{-q}\,\frac{dt}{\pi}
      \le C_q\|T\|^{-q},\qquad
 \int\|T v(t)\|^{-1}\,\frac{dt}{\pi}\le C_q\|T\|^{-q}.          \tag{D8}
$$
The first two follow by singular coordinates and integrability of $|\cos t|^{-q}$. For the last split at $|\cos t|=\|T\|^{-2}$ and use the bound $\|T\|$ on the small portion and $\|T\|^{-1}/|\cos t|$ on the rest. Use the weight with $q_i=q$ from (D4), then (D8) and (D4) in the enlarged law. Absorbing the factor $\exp(CN\epsilon^6)$ proves
$$
 \mathbb E\| B_{N-1}\cdots B_0\|^{-q}\le C e^{-c\epsilon^2 N} .       \tag{D9}
$$
This works with arbitrary fixed exterior labels, also for any identical symmetric enlargement of the iid intervals up to $\delta/2$. The exterior labels may be anywhere in the full enlarged set. Every $N\ge L$ can be partitioned as required. For $N<L$ use the bound one. Equation (3.2) and bounded endpoint changes give (D1), accounting also for the condition number of the change of derivative scale between $k$ and $p$. A sample with fixed physical faces differs by bounded partial cells on either end and possibly a bounded change in the number of whole cells. In the scaled coordinates these partial transfers are uniformly bounded since $E\lesssim p^2$ and $|W|\lesssim p^2$. One may choose the enclosed word deterministically by the bounded displacements, also for random origin.
**Second comparison.** For (D2), keep the $B$ matrices and split the word into a fixed bounded number of groups of blocks. Each group will be calculated from its own input labels with all inputs outside the group replaced by fixed labels, retaining the original fixed exterior of the whole word. Only the first and last groups have the outer Dirichlet angles $\alpha,\beta$, calculated the same way. Take at least one whole block per group, so the finite-range host factors at the two ends are unchanged when $\epsilon$ is small. We claim that (D6) with its weights is bounded as an integral by the decoupled version with comparison cost $\le C(J_0)$, **uniformly in the lengths**, using independent uniform labels with interval enlargements $r_j$ such that
$$
    0\le r_j<\delta/2,\qquad \sum_j r_j\le C(J_0).
                                                               \tag{D10}
$$
Moreover the enlargements can be chosen to tend rapidly to zero in the number of blocks from the nearest cut.

Here are details. Let $d_i$ be the block distance to the nearest block adjacent to a cut, with $d_i=0$ there. At fixed labels each block's total matrix change, and the change of the first derivative array in sum norm, are at most
$$
                C_s\epsilon(1+d_i)^{-s}
$$
by summing D1 from each affected boundary into the block. For example with $r$ cells between the observed cell and the first removed input use $C_{s+2}\epsilon(1+r)^{-s-2}$, and sum also the derivative tail in the removed inputs. The product rule costs a bounded factor by $\epsilon L=O(1)$ and bounded partial products. The corresponding end-angle changes have bound $C_s|W|(1+d_i)^{-s}$ at the first and last blocks. These bounds imply
$$
             b_i\le C_s\big(L^{-1}+|W|/(\epsilon L)\big)(1+d_i)^{-s}.
$$
The off-diagonal entries of every interpolated $D/(\epsilon L)$ have absolute bounds
$$
         C_s\big(L^{-1}+|W|/(\epsilon L)\big)(1+|i-j|)^{-s}
                   \quad (i\ne j).
$$
Use the same first-moment and distant-tail summations as for (D5). Its inverse has entries bounded by $C_s(1+|i-j|)^{-s}$, for small $\epsilon$ with no dependence of the smallness threshold on $s$. Indeed remove the diagonal and use the convolution powers of the absolute majorant for the remaining matrix, of mass less than $1/2$ by the estimate with $s=2$. One majorant of small mass with all moments finite is obtained by taking the infimum of the bounds. The moment argument of Section 1.2 applies. The same inverse estimate also follows directly by taking weighted row sums with any one fixed large power and decreasing the smallness threshold.

The continuation shifts thus have bounds of the form
$$
   (L^{-1}+|W|/(\epsilon L))\, H_*(d_i),
$$
with a single rapidly decaying envelope $H_*$ by convolution. Use twice a strictly positive such bound for $r_j$ on block $i$. This gives (D10) because the prefactor tends to zero and $L$ is bounded on a fixed compact interval. For (D7), direct derivative and log stretch changes at fixed labels are summable over the blocks, with bound $C(J_0)$, by the estimates above. To address the displacement itself, for any block the derivative sums with one specified differentiating block at distance $l$ have bound $C_s(J_0)(1+l)^{-s}$ for both first and second derivatives by D1 and its derivative tail argument in D2. Here the other differentiating index, if any, is summed in absolute value. This applies to $g$ and $F$ including endpoint angles. Integrate these bounds along the straight segment to the new preimage. Summing the absolute changes first over the observation blocks and then against the displacement bounds gives total $\le C(J_0)$. This proves the second comparison, uniformly in the fixed exterior and auxiliary inputs. In the replacement, groups really are independent upon integrating the auxiliary inputs because they too were set to fixed values outside each group. The internal angles still pass from group to group.

## D4. From angles to eigenfunctions

Work on a large Dirichlet interval of whole cells. Enlarge $J_0$ slightly to an interval $J_1$ compactly inside $\mathcal J$, with $\inf_{J_1}\epsilon^2\ge \tfrac12\inf_{J_0}\epsilon^2$. Use positive separations $m-j$ greater than a constant times $\sup_{J_1} L$, and later enlarge the prefactor for smaller distances. Take both observation cells far from the two ends by at least this same amount. Fix a continuous function $0\le\varphi\le1$ supported in $J_1$ and equal to one on an open neighborhood $O$ of $J_0$.

For a given environment at each energy take initial **transformed** data $v(\alpha)$ at the left Dirichlet end. Let $R_i$ now denote its propagated transformed norm at cell boundary $i$ (in particular $R_{\rm left}=1$), and $s_{\rm end}$ the angle at the right end minus $\beta$ modulo $\pi$. The zeros of this angle are the Dirichlet eigenvalues. At each zero, for the corresponding physical solution $u$ one has
$$
       |\partial_E s_{\rm end}|=\frac{\int w |u|^2}{p R_{\rm right}^2}.
                                                               \tag{D11}
$$
To see this, differentiate using a fixed derivative scale at the crossing. The boundary bracket of $u$ with its energy derivative is zero at the left Dirichlet end, and the outgoing bracket is minus the integral by (3.3). In scaled coordinates this divides by $p$. At the right end use that a real symplectic change preserves the bracket. The derivative of the energy-dependent change of coordinates there cancels that of the reference line in the angular **difference**, because the rays agree. The same applies to the change from fixed to variable derivative scale, so dividing by squared transformed radius gives (D11). Dependence on energy is smooth on this compact interval, including the gauge by the divided-difference bounds. All zeros are simple. Let $\eta_h$ be a nonnegative approximate identity of integral one supported within $h$ of zero on the projective circle.

At a zero, the two unnormalized cell norms are bounded above by $C(J_1) R_j,C(J_1) R_m$. Thus by (D11) and one-variable substitution near the finitely many zeros, the finite-volume eigenfunction sum weighted by $\varphi$ is bounded by $C(J_1)$ times
$$
 \lim_{h\downarrow0}\int \varphi(E)\,\eta_h(s_{\rm end})\,
                  \frac{R_j R_m}{R_{\rm right}^2}\,dE.          \tag{D12}
$$
Indeed the inverse angular derivative contributes $p R_{\rm right}^2/\int w |u|^2$, and $p$ is bounded below on $J_1$. The ratio inside the integral is exactly the weight in (D7) with $q_i=0$ to the left of $j$, $q_i=1$ between $j$ and $m$, and $q_i=2$ from $m$ to the end.

We bound its angular integral with the final test uniformly in $h$, at each $E$. Choose five groups in order:
1. the left tail up to $j-L$,
2. one block up to $j$,
3. the long group $[j,m)$,
4. one block up to $m+L$,
5. the rest of the right tail.

Subdivide each into admissible block lengths, possible by the distance choices above. Use the second comparison in D3. In the independent-group integral use the same angle equations, or return by (D6) to forward propagation with each group's own independent inputs. This gives the following bounds.

* The first group passes an arbitrary probability distribution of angles because $q_i=0$. Each single block in groups 2 and 4 sends **any** given input angle to a measure of density $\le C(J_1)$, with its weight included. Indeed in (D6) for one block the denominator is at least $c\epsilon L$. The volume of the $z$ box and the inverse product of interval lengths are bounded by $C(J_1)$ since $L$ stays bounded and the input intervals have length at least $a$. The weight is bounded. Thus each such block supplies a bounded density per unit incoming mass.
* The third group, entered with bounded density, has outgoing mass at most $C(J_1)e^{-c\epsilon^2(m-j)}$. For a fixed realization of this group (D8) with exponent one bounds the integral by $C_q$ times the inverse $q$th power of its product norm. For (D9) in the presence of (D10), keep a central part after removing a bounded number of blocks on both ends so that the enlargements in this central part are all $\le\epsilon^6$. Such a number is uniform on $J_1$ by the decay in (D10). Removing the end blocks costs $C(J_1)$ in inverse product norm by the bounded transfer norms and inverses. Condition on their labels. The remaining density is bounded by $\exp(C\epsilon^6(m-j))$ times that of the iid law with common enlargement $\epsilon^6$. Apply (D9), using the actual arbitrary exterior. Absorb the density cost as before. The case of an empty central part costs just another constant.
* The fourth group therefore gives a density bounded by $C(J_1)e^{-c\epsilon^2(m-j)}$. For any fixed labels in the fifth group, the weight with $q_i=2$ is exactly the angular Jacobian of that product, since $\partial_t\arg(T v(t))=\|T v(t)\|^{-2}$ by determinant one. The final subtraction is fixed for those labels, so the Lebesgue integral with that Jacobian and the terminal test equals one. This avoids any constant depending on the length of either tail.

Take expectations in (D12) using the lower-limit inequality for nonnegative integrands and integrate the bound in energy. This gives (D2) for finite-volume eigenfunctions in $O$, with constants independent of the size and exterior. The divisions into blocks were needed only for an estimate at a fixed $E$.

For completeness pass to the whole line by increasing Dirichlet intervals. At a fixed real shift below the spectra the shifted inverses, extended by zero, converge strongly. In the shifted form norm the solutions are projections of the whole-line solution on increasing form subspaces with dense union, by approximation by compactly supported functions. Hence bounded continuous spectral tests of compact support converge strongly as well, by uniform polynomial approximation in the shifted inverse with constant term zero. For disjointly supported continuous tests $\phi_i$ in $O$, $|\phi_i|\le1$, the sum
$$
                 \sum_i\|\chi_j\phi_i(H)\chi_m\|
$$
over any finite list is bounded by the liminf of the finite-volume eigenfunction sums, by strong convergence and the triangle inequality in the finite spectral expansions. Almost surely each eigenvalue in $J_0$ is simple since two square-integrable solutions would have zero constant Wronskian by (3.4). Approximate any finite list of their atoms by such disjoint tests shrinking to those energies and use strong convergence again. The rank-one norms give the corresponding terms of (D2). This pointwise argument holds for all finite lists on the same realization. Take the supremum and use the lower-limit inequality in expectation. Measurability also follows by using the countable piecewise linear tests with rational data and open intervals shrinking to $J_0$, since the local sums are finite by the bounds in C5. Distances too short for the five groups are covered by those same local bounds. For the moving cuts use C5 on the corresponding cells and a bounded enlargement for fixed physical cells. This finishes (D2).

**Numerical.** [check_angles.py](../scripts/check_angles.py) and [output](../data/check_angles.txt) cover the block Jacobian with transported end angles, implicit continuation across group cuts, finite past-coordinate approximations, (D8) and (D11). They use finite samples and do not certify a smallness threshold. The exponential estimates are analytical.
