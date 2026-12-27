# 29. A sign on the whole low-frequency space

**Proved.** Here we work with deterministic allowed inputs of Section 28. The proof uses no independence. The uniformity in the input is useful because some of the random variables will later be frozen. The derivative is with respect to a common addition $s$ to **all** $b_j$ in (28.7)–(28.8). The remaining inputs, including the function $h$, are fixed. We use the same estimates in ordinary physical space and on stationary space whenever the law is translation invariant.

## 29.1 Exact reduction

Choose a fixed small $b_0>0$, $4b_0<K$. Use $X=X(D)$ in this section for a real radial smooth Fourier cutoff between zero and one, equal to one on $|q|\le b_0/2$ and zero on $|q|\ge b_0$. This $X$ differs from the auxiliary displacements $X_j$. Write $H_0=A(D)$ with the two choices of (8.3). For $|z|$ small let
$$
 R_H=(1-X^2)(H_0-z)^{-1},\qquad
 K_z=\lambda I(1-zR_H\lambda I)^{-1}.
                                                               \tag{29.1}
$$
Only $z R_H$ need be analytic at $z=0$ in the Maxwell case. In particular there
$$
 -zR_H=(1-X^2)\left(\Pi(D)-\frac{z}{|D|^2-z}T(D)\right),
                                                               \tag{29.2}
$$
where $\Pi(q)$ is longitudinal projection for $q\ne0$, $T(q)=1-\Pi(q)$, and the expression is zero near zero frequency. The inverse in (29.1) exists uniformly by compression to the occupied subspace. At zero the compressed denominator is identity in the scalar case, and bounded below by $\min(1,1+\lambda)$ in the vector case. A small complex disk suffices by the multiplier estimates.

Use the bounded symbol $A_b$ equal to $A$ up to $2b_0$, obtained by continuing the factor $|q|^2$ smoothly to a positive constant for $|q|>3b_0$, with a lower bound $c b_0^2$ past $b_0/2$ (keep $T(q)$ for vectors). In fact for the spatial kernel estimates one may smooth out the transverse projection at very high frequencies as specified below. Set
$$
 S(z)=A_b(D)-z-z X K_z X
      = A_b(D)-z M-z^\mu X V_z X,\qquad
 \begin{array}{ll}
 M=1+\lambda\phi X^2,\quad
 V_z=\lambda^2 I(1-zR_H\lambda I)^{-1}R_H I
                                                &\text{scalar},\\
 M=1,\quad V_z=K_z                              &\text{Maxwell}.
 \end{array}                                                     \tag{29.3}
$$
For scalars the identity uses $X I X=\phi X^2$ exactly, by (14.4) since products of band-limited test fields see only the gap. This holds first for Schwartz fields, then on all $L^2$ by boundedness. For complex $z$ with positive imaginary part and $|z|$ small, the following identities are exact, writing $R=(H_0-zw)^{-1}$:
$$
 \begin{split}
 Y R Y &= Y S(z)^{-1}Y \qquad
      (Y\ \text{supported where }X=1),\\
 R &= R_0+z R_0\big[K_z+z K_z X S(z)^{-1} X K_z\big] R_0 ,
               \qquad R_0=(H_0-z)^{-1}.
 \end{split}                                                    \tag{29.4}
$$
Here $Y$ is a smooth real Fourier cutoff. Indeed for $B=z\lambda I$, $L=B(1-R_H B)^{-1}=zK_z$, the full scattering operator $B(1-R_0 B)^{-1}$ equals $L+L X(S(z))^{-1}X L$, by eliminating $R_H$ in $R_0=R_H+X R_0 X$ and multiplying out. The low inverse between $X$'s is unchanged by $A_b$ since the complementary frequencies do not couple. For the first identity insert the second between $Y$'s or use the same elimination with a low source. All inverses exist by the estimates below or self-adjointness for the original $R$.

For precision in subsequent spatial estimates, only $X S^{-1}$, $S^{-1} X$ and low inputs are needed. With $A_b$ as defined above, its symbol and every derivative are bounded, and its kernel between unit cubes at distance $>2\sqrt d$ decreases faster than any power by integration by parts of order $>d$ and then arbitrary higher orders. This uses decay of order $|q|^{-j}$ at infinity for derivatives of order $j$. Near cubes simply use the $L^2$ operator bound. Thus no modification of $T$ is needed. On the complementary subspace $|q|\ge b_0/2$ the free inverse of $A_b-z$ has norm $\le C/|z|$ for nonzero small $z$, even on longitudinal fields.

We prove for $\lambda$ fixed, appropriate $\rho,K,b_0,a$ and all sufficiently small $|z|$ the following inequalities of forms. Constants are allowed to depend on the final geometry. In the sign estimate the test $u$ is band-limited to $|q|\le b_0$:
$$
 \begin{split}
             -\operatorname{Im} S(E+i\eta)&\ge c\eta\,\mathbf1
                                     \qquad(\eta>0),\\
        \varsigma\langle u,(\partial_s V_0)u\rangle
                          &\ge c_* \|u\|^2,\qquad
 \varsigma=\begin{cases}
        -1&\text{scalar},\\
        -\operatorname{sgn}\lambda&\text{Maxwell},
         \end{cases}
                 \qquad c_*>0 .
 \end{split}                                                     \tag{29.5}
$$
The derivative is of the compressed form, **including** movement of both ends of its kernel.

## 29.2 Block estimates

We supply details of the regularity and localization used in the proof. Use normalized Lebesgue Fourier conventions, with inverse measure $(2\pi)^{-d}dq$. A block operator on unit cubes with block norms dominated by a function $g(i-j)$ of finite moments of all orders, including summable mass, is bounded by $\sum g$ on $L^2$, by the triangle inequality on the sequence of cell norms. It is also bounded on stationary fields by the same estimate, taking the $L^2$ norm of the output in one cell including the probability average. Products use convolution of such majorants. We will also use the blocks of the disjoint union of the labeled balls, grouped by cluster and written in coordinates relative to each center.

For a field with $|q|\le b_0<1/4$, denote by $u_j$ its value at the undisturbed midpoint $z_j^0=j+(1/2,\ldots,1/2)$. We use
$$
 \sum_j |u_j|^2=\|u\|^2,\quad
 \left(\sum_j\sup_{|x-z_j^0|\le C_1}|\nabla u(x)|^2\right)^{1/2}
                \le C b_0\|u\|,\quad
 \left(\sum_j\sup_{|x-z_j^0|\le C_1}|u(x)|^2\right)^{1/2}
                \le C\|u\| .                                  \tag{29.6}
$$
Here $C_1$ is any fixed bound large enough to cover a cluster. The first is Fourier series on $[-\pi,\pi]^d$. The others use a fixed smooth cutoff equal to one up through $|q|=1/4$, with rapidly decreasing kernel applied also to the gradient, followed by $\|\nabla u\|\le b_0\|u\|$. In stationary space replace sums by expected values per cell. The same equalities and inequalities follow as in (9.1), or for the first by periodizing the second moment of the lift. Its Fourier coefficients at $2\pi l\ne0$ vanish since the lift is band-limited, and the evaluation is continuous by the supremum estimate. These arguments also apply if a common origin phase is used in lifting stationary fields.

Let $J$ restrict a physical field to the balls in moving coordinates. Thus $J J^*=1$ on their direct sum and $I=J^*J$. The operator $J X$ is smooth in the centers, with rapidly decreasing block majorants for any fixed number of center derivatives by the cutoff kernel. Its norm is $\le C\sqrt f$ by (29.6), allowing a constant for the number of balls. For arbitrary bounded changes of the $b$'s, the centers have uniformly bounded derivatives in the supremum norm through order 18 at the chosen parameters, by differentiating the contraction (14.4). The first derivatives have size $O(a)$, with the part due to the projection bounded by $Ca(K+\|h\|_{C^1})$ by (14.13). For the common shift, in particular, with $\epsilon_g=K+\|h\|_{C^1}$,
$$
 \begin{split}
   x_{j,i,\sigma,+}-x_{j,i,\sigma,-}
           &= 2a b_j (e_i+O(\epsilon_g)),\\
   \partial_s x_{j,i,\sigma,\pm}&=\pm a e_i+O(a\epsilon_g).
 \end{split}                                                     \tag{29.7}
$$
Here $\sigma$ is either sign of the $\sqrt a$ offset. For two specifications of the raw inputs $b,X_j$ agreeing on a box, the changes of the corrected centers inside decrease faster than every power of the distance to the exterior, by (14.5). A fixed finite enlargement for the auxiliary inputs is harmless. This is a statement about the **values of $b$**, without any rapid decay requirement on their random correlations.

Use the compressed multipliers $J R_H J^*$ in the scalar case and $-J z R_H J^*$ for vectors. Their diagonal blocks on one ball are independent of its center. Off-diagonal kernels are smooth with all derivatives rapidly decreasing at large separation, uniformly on a complex disk of $z$, by integration by parts as for $A_b$. Away from zero this argument also works for spatial derivatives by integrating sufficiently many times, first with a smooth cutoff at infinity. At zero energy the singular parts of these two kernels are respectively
$$
 \Phi(x),\qquad Q(x)=-\nabla\nabla^T\Phi(x),\qquad
 Q(x)=\frac{\mathbf1-d\hat x\hat x^T}{s_d |x|^d}\quad(x\ne0),   \tag{29.8}
$$
where $s_d=|\mathbb S^{d-1}|$, $\Phi=-\log|x|/(2\pi)$ for $d=2$, $\Phi=1/(4\pi |x|)$ for $d=3$. The distributional self term is included in $Q$. This follows from $-\Delta\Phi=\delta_0$ by the flux normalization and from compact support in frequency of the subtractions at zero energy. Smooth remainders on bounded sets may depend on $b_0$. These observations prove the required majorants for the compressed multipliers with all fixed center derivatives, since the minimal off-diagonal separation is positive.

Here is a verification for the inverse. For vectors at $z=0$, retain on each single ball the free-space self operator $P$ obtained by restricting $Q$ to that ball. It is a positive contraction, and $(1+\lambda P)^{-1}$ has norm at most $1/\min(1,1+\lambda)$. On constant vectors $P$ is multiplication by $1/d$: $-\Delta(\Phi*\mathbf1_{B_r})=1$ inside the ball and the solution is radial and regular there, giving Hessian $-\mathbf1/d$. The two-ball interaction between partners has block norm $O(f a^{-d})=O(\rho^d)$ by (29.8), with the same bound for its first common-shift derivative. For different pairs in one cluster it is $O(f a^{-d/2})$, for other clusters or smooth corrections the total is $O_{b_0}(f)$ by separation and summation. These bounds for different pairs also apply to first shift derivatives, using their speeds $O(a)$. For the off-diagonal vector bounds constants in the singular terms are independent of small $K,b_0$. First fix $\rho$ small, then $K,b_0$, then $a$ small. After taking out the free self inverse, the remaining block majorant has mass below $1/2$. For scalars the inverse on the balls is identity at zero. The majorant inverse bounds persist on a small complex disk by continuity there in the block-majorant norm, using the kernel bounds above for all distant blocks and the Fourier operator norm for close ones. The inverse series has all fixed moments finite by the convolution-power estimate of Section 1.2. Differentiation in the centers, or $z$, is legitimate by the inverse identity and the preceding bounds. For estimates involving only the common shift, a fixed small $z$ disk and derivatives through order 16 suffice.

Consequently $X V_z X$, also with larger fixed smooth input and output cutoffs, has rapidly decreasing block majorants for the operator, its $z$ derivatives, and its derivatives in $b$ through order 16. Explicitly $K_z$ restricted at both ends equals
$$
              \lambda J^*(1-z\lambda J R_H J^*)^{-1}J ,
$$
and in the scalar $V_z$ insert $J R_H J^*$ once more on the balls and the extra factor $\lambda$. The exterior $J$ or $J^*$ in these expressions is always tested against smooth fields for a shape derivative. For $X$ at both ends the norms are $O(f)$ on a fixed disk for sufficiently small $a$ with $b_0,\lambda$ fixed, by (29.6) and (29.1). The same holds for the first $z$ derivatives on a smaller disk. Thus adjoint symmetry at real $z$ gives the first estimate of (29.5) by $M\ge\min(1,1+\lambda)$ and the small norm of the remainder derivative. If two raw geometries agree within distance $R$ of an observation region, then blocks within the region of these low operators differ by $O_N((1+R)^{-N})$ for every $N$, in block-majorant norm. To see this for the inverse, insert the difference of the compressed kernels between the two inverses. For products of the finitely many resulting factors use their rapid tails for jumps of size at least $R$ divided by twice the number of factors, and the rapid center change bound in the interior otherwise. This argument applies to the $z$ derivatives as well. Derivatives in momentum after twisting by a plane phase multiply the physical kernel by powers of $i(y-x)$, or equivalently give the corresponding commutators. They have the same properties by the finite moments and bounded within-cell coordinates, also for nondifferentiated singular blocks using the bounded coordinate multiplication on a cell. All the assertions with no shape derivatives hold for $K_z$ itself, except that a change of the input or output ball as a physical indicator does not have a small change in operator norm. In that case one uses its moving-coordinate formula with smooth input and output as described in Section 30.

## 29.3 Scalar sign

Differentiate $\lambda^2\langle Iu,R_H(0) Iu\rangle$ by writing the ball integrals in moving coordinates. Each ordered integral of the kernel differentiated on a single ball against itself vanishes when only the kernel is differentiated, since translations cancel. Derivatives falling on $u$ give a total
$$
 O_{b_0,\rho}\big(a f^2(a^{2-d}+|\log a|)\big)\|u\|^2 .
$$
Indeed the absolute kernel integral for a self term is bounded by $C_{b_0,\rho} f^2(a^{2-d}+|\log a|)$ by direct integration of (29.8). All other interactions use separation and summable tails. Use (29.6) and the speed bound. Derivatives of the kernel for other than partner interactions have total bound
$$
 C f^2 a(\sqrt a)^{1-d}\|u\|^2+C_{b_0} f^2 a\|u\|^2
$$
by the same summations for its gradient and the separation of pairs. The smooth part of each partner interaction satisfies the second bound.

In the singular partner terms with kernel derivative use $u_j$ at both ends, at total error $O(b_0) f^2 a^{2-d}\|u\|^2$, by (29.6) and the absolute derivative bound. The average of $\nabla\Phi$ over the two disjoint balls is its value at the center difference, by the mean-value property twice. Thus (29.7) gives
$$
 \langle u,(\partial_s V_0)u\rangle=
 -\frac{4(2d)\lambda^2 f^2 a^{2-d}}{s_d}
                \sum_j (2 b_j)^{1-d}|u_j|^2
  +f^2 a^{2-d}\,[O(b_0+\epsilon_g)+o_{a\to0}(1)]\|u\|^2 .       \tag{29.9}
$$
Here and below the $o(1)$ is at fixed $\rho,K,b_0$. Each pair contributes the two orders with relative speed $2a$. All constants multiplying $b_0+\epsilon_g$ can be taken independent of small $K,b_0$. This proves the scalar sign by (29.6).

## 29.4 Vector sign

For a Maxwell field there is a cancellation to address. Write $\alpha_\lambda=\lambda/(1+\lambda/d)$ and $Q_i=\mathbf1-d e_i e_i^T$. We claim
$$
 \begin{split}
  \langle u,(\partial_s V_0)u\rangle
   ={}&-\,\frac{8d\,\alpha_\lambda^3 d(d-1) f^3}{s_d^2 a^{2d}}
                   \sum_j\frac{(2 b_j)^{-2d}}{b_j}|u_j|^2\\
      &+f\,[O(\rho^{2d+1})+O_\rho(b_0+\epsilon_g)
                                   +o_{a\to0}(1)]\|u\|^2 .
 \end{split}                                                    \tag{29.10}
$$
The leading factor is a nonzero constant times $f\rho^{2d}$.

To see this, use the formula with the self inverses in Section 29.2. The terms in the inverse and its derivative involving any interaction other than self and singular partner cost $o_{a\to0}(1)$ in compressed operator norm, by the bounds given there and the inverse identity. In the two factors $Ju$ use the constant corresponding to $u_j$ for each of the balls of cluster $j$. This costs $O(b_0\sqrt f)\|u\|$ in each factor by (29.6). The derivative falling on $Ju$ costs $O(a b_0\sqrt f)\|u\|$. In the remaining isolated pair operator use center difference $2ab_j e_i$ and derivative $2a e_i$, at a cost $O(\rho^d\epsilon_g)$ in both the kernel block and its derivative, by (29.7), the explicit homogeneous kernel, and distance at least $a$ between the balls. All these estimates are also valid on stationary space.

For one pair expand $\lambda(1+\lambda P_{\rm pair})^{-1}$ in its two off-diagonal blocks about the free one-ball self inverses. The term with no interaction has zero derivative for constant vectors. The term linear in the off-diagonals, integrated against constants on both balls, is exactly
$$
            -2 f^2 \alpha_\lambda^2
                          \frac{Q_i}{s_d(2ab_j)^d}.
$$
Indeed the self inverses on the two ends act on constants and the mean-value property integrates $Q$ exactly on the disjoint balls. This identity also holds differentiated in $b_j$. Summing over axes with the same $b_j$ cancels it since $\sum_i Q_i=0$. This cancellation is the reason one more interaction is required.

For the quadratic term replace the kernel on a pair of balls by the constant $Q_i/(s_d(2ab_j)^d)$. The block error and its derivative cost $O(\rho^{d+1})$ by the mean-value bound on spatial derivatives of $Q$ and the fixed radius $\rho a$. In product with the other off-diagonal this costs $O(\rho^{2d+1})$. The center substitution maps constants to constants, so all three self inverses act by $(1+\lambda/d)^{-1}$. The resulting integrated term per pair is
$$
                  2 f^3 \alpha_\lambda^3
                       \frac{Q_i^2}{s_d^2(2ab_j)^{2d}} .
$$
Terms of degree three and higher and their first derivatives cost $O(\rho^{3d})$ in compressed norm by the geometric series with one differentiated factor. Restoring the two factors of norm $O(\sqrt f)\|u\|$, using two pairs per axis, $\sum_i Q_i^2=d(d-1)\mathbf1$, and differentiating gives (29.10).

Choose $\rho$ sufficiently small depending on $\lambda$ so the first error is strictly smaller than one quarter of the lower bound in absolute value from the leading term. Then choose $K$ small enough for (28.9) and for $\epsilon_g$ small, then $b_0$ as small as needed and $a$ sufficiently small at fixed cutoffs. This proves (29.5) for both models. We can use in all deterministic estimates the compact class of symmetric deformations with $\|h\|_{C^{20,1/2}}\le C_0 K$ from (28.9), with fixed $C_0$ chosen to include the actual solution. The geometry, gap and sign are uniform in this class.

**Numerical.** [The trace and scalar tests](../data/check_hierarchy.txt) check the derivative signs and scaling using the two-body multipole calculation and the interactions between all the pairs in small clusters. They also check the trace cancellation separately.
