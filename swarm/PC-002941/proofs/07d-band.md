# 7D. Uniformly through the entire first-order protected band

**Proved.** This variant gives a single fixed contrast and geometry with an estimate for **every** $0<k\le K/2$. It requires weak contrast but does not require taking the frequency small relative to the gap. The shorter row spacing keeps the host rotation away from internal mid-band and edge resonances.

## D1. Statement

In (5.1) replace $j+1/2$ by $\ell(j+1/2)$ with $\ell=1/3$ and take $0<R\le1/16$. Randomize the origin in the corresponding rectangular cell. The gap still has $K=2\pi$ since the pure vertical reciprocal spacing is $2\pi/\ell$ and the first transverse reciprocal length is $2\pi$. Separation is at least $\ell$, more than twice the diameter. Fix a cone $|s|\le s_0<1$, with $s$ as in Section 7B. The following is uniform in that cone and $0<k\le\pi$. For either (5.2) or (5.3), define
$$
 \epsilon=\begin{cases}
       k\lambda^2&\text{Maxwell},\\
       k^3\lambda^2&\text{scalar}.
       \end{cases}
$$
There is $\lambda_0>0$ such that for $0<|\lambda|\le\lambda_0$ the transmission satisfies
$$
 \|\mathbb E t_N\|^2\le \mathbb E\|t_N\|^2
        \le C e^{-c\epsilon^2 N},\qquad
 c_1\epsilon^2\le\gamma_i\le C_1\epsilon^2,
 \quad
       \sum_i\gamma_i=\frac{\epsilon^2}{2}
                     \left(\sum_{l\ge1}\|\Gamma_l\|_F^2+o(1)\right)
                                                    \quad(\lambda\to0).
                                                               \tag{7D.1}
$$
Here $\gamma_i$ are almost sure **amplitude** rates per row for the transmission singular values as $N\to\infty$, at each fixed set of parameters. Divide by $\ell$ for rates per physical distance. There are $d-1$ rates for the vector equation and one for the scalar equation. In particular even the weakest rate is bounded below, uniformly at the scale of the leading term. For the scalar problem the squared Frobenius norm is just the square. At normal incidence the two vector rates in 3D are equal by symmetry.

Use the odd transverse modes of (6.5) and set
$$
 Q_G=G+k s,\quad
 \alpha_G=\sqrt{|Q_G|^2-k^2},\quad
 F_G=\int_{B_R}e^{iG\cdot x+(\alpha_G-ik\tau)y}\,dx\,dy,
 \qquad \theta_0=k\tau\ell .
$$
In the vector case let $A$ have eigenvalues $\sqrt\tau$ parallel to $s$ and $1/\sqrt\tau$ transversely in the plane, $A=\mathbf1$ at $s=0$. This is the conversion from the lead $x$ coordinate to physical $U$, with $A^{-1}$ giving $V$ from the lead $y$ coordinate of Section 7B. Put
$$
 \begin{split}
 \Gamma_l&=\sum_{G\in\mathcal O}
        e^{-\alpha_G l\ell}\frac{|F_G|^2}{2\alpha_G}\,B_G,\qquad l\ge1,\\
 B_G&=
 \begin{cases}
 A(k^2\mathbf1-Q_G Q_G^T)A-|Q_G|^2 A^{-1}s s^T A^{-1}
                                                &\text{Maxwell},\\
 1/\tau                                         &\text{scalar}.
 \end{cases}
 \end{split}                                                    \tag{7D.2}
$$
The different power of $k$ for the scalar equation has been factored into $\epsilon$ already. The $\Gamma_l$ are real symmetric. The bounds are uniform including the continuous limit $k=0$. In fact $\alpha_G\ge c |G|$ for every nonzero order uniformly by $s_0<1$, and $|F_G|\le f e^{\alpha_G R}$, where $f$ here denotes ball volume.

A key fact is
$$
          \sum_{l\ge1}\|\Gamma_l u\|^2\ge c_* \|u\|^2
                               \qquad\text{for all complex }u. \tag{7D.3}
$$
If all $\Gamma_l u=0$, the sum of coefficients at each distinct $\alpha_G$ annihilates $u$: multiply the $l$-th expression by the inverse of the slowest exponential, pass to the limit using absolute summability at $l=1$, and continue by subtraction. The first axial modes $G=\pm2\pi e_j$ have $|Q_G|\le3\pi$ and all remaining odd modes have $|Q_G|\ge(2\sqrt5-1)\pi>3\pi$. Thus the matrix $\sum_{\rm axial}|F_G|^2 B_G$ would annihilate $u$ (multiply each isolated sum by $2\alpha_G$). For those modes
$$
       |F_G/f-1|
        \le \frac{e^{3\pi R}}{2}\,
           \frac{14\pi^2 R^2}{d+2}<\frac18 .
$$
Use the exponential remainder after the linear term, whose average vanishes, and the second moments of the ball in the complex linear form. For the stated endpoint the bound is less than $0.123$, using for instance $\pi<22/7$ and $e^{3\pi/16}<1.81$. Hence $(3/4) f^2\le |F_G|^2\le (13/10) f^2$. This already suffices for scalars. In the vector case $\sum_{\rm axial} Q_G Q_G^T=8\pi^2\mathbf1+2(d-1)k^2 s s^T$. Before the congruence by $A$, the positive term in the weighted sum is bounded by $(13/10)\,4\pi^2 f^2$ times identity and the subtracted $Q_G Q_G^T$ term is at least $6\pi^2 f^2$ times identity. The last term in $B_G$ is nonpositive. This proves negative definiteness of the axial sum and rules out any nonzero common null vector. Uniformity follows by continuity on the compact closed parameter set including $k=0$.

## D2. Near a common rotation

Use lead coordinates throughout. There is a real symplectic one-step transfer with uniform exponential locality and analytic dependence on $k,\lambda$ about this compact band at zero contrast. More precisely the analyticity is on a fixed small complex neighborhood, using the local branches of the roots. For vectors use (7B.2)–(7B.4); for scalars the determinant normalization (5.6) suffices. The inverse for the closed modes uses the separation just noted. For the anchored integral of the open equations use the host propagator, an orthogonal rotation of angle $k\tau y$ over distance $y$, on real parameters. This is the same variation-of-constants proof as in Section 5.3, with uniform bounds since the angular scalings are bounded here. At real parameters the matrices and their inverses approach rotations uniformly. Hence the two-sided to vacuum-tail comparison of Section 5.4 holds.

The first correction in $\lambda$ is deterministic on the occupied alphabet, since it only uses the common area profile. The random part is of size $\epsilon$, with uniform exponential locality of the quotients. Indeed vector transfers differ from identity by $O(k)$ at zero frequency. The closed part of the skew form differs from zero by $O(k\lambda^2)$ by (7B.3), since both nonzero Fourier fields start with a factor $\lambda$. In the scalar case the first random dependence uses a closed insertion of order $k^2$ and an outer forcing of order $k$. Analyticity gives the **joint** factors by first dividing in $\lambda$ and then using the vanishing Taylor coefficients in $k$ near zero. Determinant normalization preserves these factors. At $\lambda=0$ the host step in $z=x-i y$ is $e^{i\theta_0}$ on all channels.

Here is a deterministic rotation about which to expand the occupied symplectic steps $M_j$ (after flux normalization). Take the principal log and put $L=\mathbb E\log M_j$. The log series or the complex integral for an analytic function of a matrix is valid uniformly near these rotations, since $0\le\theta_0\le\pi/3$. The log is real Hamiltonian by transpose, the symplectic identity and $\log(M_j^{-1})=-\log M_j$. In the lead real coordinates $L=J Q$ with $Q$ symmetric and $Q=\theta_0\mathbf1+O(k|\lambda|)$. Thus $Q$ is positive definite. A bounded symplectic basis change makes $L$ a generator of individual rotations by $\theta_i=\theta_0+O(k|\lambda|)$ and approaches the set of orthogonal symplectic matrices uniformly as $\lambda\to0$. For a verification diagonalize the skew matrix $Q^{1/2} J Q^{1/2}$ by orthogonal $O$ to the form $J\Theta$ where $\Theta$ repeats the positive singular values in the two coordinate blocks. Such a basis follows by pairing eigenvectors of minus the square with their normalized images. The columns of $S=Q^{-1/2} O\Theta^{1/2}$ give the required change, since $S^T Q S=\Theta$ and $S^{-1}J S^{-T}=J$. Singular value comparison gives the angle bounds, and $S$ is within $O(|\lambda|)$ of $O$. All limiting bases in this compact family are orthogonal symplectic.

Write $\mathcal R$ for this diagonal complex rotation. In the new coordinates
$$
              M_j=\mathcal R(1+\epsilon X_j+O(\epsilon^2))
$$
with $X_j$ centered, Hamiltonian and uniformly exponentially local. To see the centering, use the linear term in the exponential of the log at $L$ applied to $\log M_j-L$ and remove the left rotation. Bounded analytic derivatives and the centered log deviation of size $\epsilon$ give the displayed remainder with the same locality after division. In particular the leading centered fluctuation can be calculated equivalently by centering the actual step, removing $\mathcal R$ and dividing by $\epsilon$, to error $O(\epsilon)$.

## D3. Rotating the martingale differences

Use the past change of Section 7.1 in the new symplectic coordinates. Those product ratios are now $1+O(\epsilon)$ with uniform exponential locality of the normalized deviations: for two occupied words the deterministic part cancels and the step differences carry the factor $\epsilon$. The proof there by truncating at half the agreement length also gives locality of the normalized changes. Write the change as $1+\epsilon B_j$. Thus the centered, adapted normalized fluctuation $H_j$ in the new step is
$$
               X_j+\mathcal R^{-1} B_{j+1}\mathcal R-B_j
                           +\text{constant}+O(\epsilon).
$$
For this display one can take $H_j$ to be the centered log after removal of the original $\mathcal R$, divided by $\epsilon$. Its mean correction before centering could have order one on this scale. To avoid such a correction **first** apply a constant change so the mean of $B_j$ vanishes to order $\epsilon$: left multiply all the past changes by $\exp(-\mathbb E\log(1+\epsilon B_j))$. This preserves adaptation and symplecticity, with new mean of $B_j$ of order $\epsilon$ by the log series. Hence the uncentered log divided by $\epsilon$ differs from $H_j$ by $O(\epsilon)$.

Put $\mathcal U C=\mathcal R^{-1} C\mathcal R$. Use (7C.2)'s construction with
$$
 V_j=\sum_{l\ge0}\mathcal U^l \mathbb E(H_{j+l}\mid\mathcal F_{j-1}),
 \qquad D_j=H_j+\mathcal U V_{j+1}-V_j
          =\sum_{l\ge0}\mathcal U^l\Delta_j H_{j+l}.
$$
These are uniformly exponentially local since $\mathcal U$ is an isometry. The additional change by $\exp(\epsilon V_j)$ now puts the exact step in (7C.3) with $k$ in the exponential replaced by $\epsilon$, the indicated $\mathcal R$, and
$$
        D_j=\sum_{l\in\mathbb Z}\mathcal U^l\Delta_j X_{j+l}
                   +O(\epsilon) .                               \tag{7D.4}
$$
This follows by the telescoping argument of Section 7C.1 since the error coefficients have uniform locality of their stated sizes, and constants are killed by $\Delta_j$. In particular $D_j$ is an exact centered Hamiltonian martingale difference. It need not be diagonal in channels. We compute its conjugate-linear part next.

## D4. The actual reflection noise

Evaluate (7D.4) as $\lambda\to0$, allowing $k$ and $s$ to vary on the indicated compact sets. We can work before the flux correction: the term of order $\epsilon$ contributed by it is a difference $\mathcal U B_{j+1}-B_j$ in the leading limit, which vanishes in the bilateral sum. In the scalar normalization its contribution is purely linear in $z$ (no $\bar z$) at that order, by the same determinant calculation as in (6.9). More explicitly the determinant differs from one by $O(\epsilon)$ since the deterministic open-only evolution preserves area and the first closed insertion is $O(\epsilon)$. Thus multiplying by its inverse square root changes only the linear term in the limit in the rotating basis. Centering, division by $\epsilon$ and the limits all have the uniform locality needed to pass through (7D.4), by D2. For subsequences where $S$ tends to an orthogonal symplectic matrix, the result is up to its constant unitary change of channels. Such a change acts on a conjugate-linear coefficient by unitary congruence, preserving the norms and the no-common-kernel property.

To derive the limit use lead coordinates before that constant change. In the order-two Duhamel term take a closed interaction between row $j$ and $j+l$, $l\ne0$. As for (6.9), these are the only random terms at that order and involve $\sigma_j\sigma_{j+l}$, $\sigma_j=(-1)^{\omega_j}$. The negative-traveling incoming physical polarization at zeroth order in the vector case is the column map
$$
                     \begin{pmatrix} A\\ s^T A^{-1}\end{pmatrix}
$$
times its plane phase. Indeed $V=-iA^{-1}x$ in that mode and $F_y=i s^T V$. Undoing the open rotation and taking the positive component in (7B.2) gives left forcing map $(ik/2)(A,-A^{-1}s)$ with the backward phase. For the closed kernel between separated balls the matrix multiplying $e^{-\alpha_G|y-y'|}/(2\alpha_G)$ is
$$
           \begin{pmatrix}
             k^2\mathbf1-Q_G Q_G^T & \pm i\alpha_G Q_G\\
             \pm i\alpha_G Q_G^T & |Q_G|^2
           \end{pmatrix}.
$$
The two signs are the same and reverse when $l$ is negated. Between the indicated maps (removing $ik/2$) this gives $B_G$ plus a skew-symmetric part odd in $l$. The scalar left factor instead is $ik/(2\tau)$ and the scalar multiplier $k^2$, as one sees using $Z=(u,u'/(k\tau))$. The remaining phase factors in either case give $e^{-i\theta_0(1+l)}|F_G|^2$ from the two ball integrals, by the opposite signs in the two vertical exponentials and reflection through the ball center.

Consequently after dividing out $\epsilon$, the raw conjugate-linear coefficient at site $j$ in the limit is
$$
        \frac i2 e^{-i\theta_0}\sum_{l\ne0}
              e^{-i\theta_0 l}(\Gamma_{|l|}+B_l^{\rm sk})
                      \sigma_j\sigma_{j+l},
$$
where $B_{-l}^{\rm sk}=-B_l^{\rm sk}$, zero for scalars. In $\Delta_0$ only a pair with later site zero survives. The two terms of the pair $(-l,0)$ for $l>0$ are twinned by the phase of $\mathcal U^{-l}$, which is $e^{2i\theta_0 l}$ on the conjugate-linear part in the common rotation limit. Thus the skew contributions cancel exactly. Writing $D_j z=L_j z+B_j^{\rm ref}\bar z$, the limiting symmetric matrix $B_0^{\rm ref}$ is, up to the unitary congruence just mentioned,
$$
                 i e^{-i\theta_0}\sum_{l\ge1}
                          e^{i\theta_0 l}\Gamma_l\,\sigma_0\sigma_{-l}.
                                                               \tag{7D.5}
$$
The limit here means along any converging subsequence of directions, frequency and limiting bases. The Taylor coefficients extend to $k=0$ by the joint factors already proved. The different pairs are orthogonal in probability. Thus
$\mathbb E\|B_0^{\rm ref}\|_F^2=\sum_{l\ge1}\|\Gamma_l\|_F^2+o(1)$,
and every limiting law satisfies
$$
                    \mathbb E\|B_0^{\rm ref}\bar v\|^2\ge c_*\|v\|^2
                                                               \tag{7D.6}
$$
by (7D.3). This gives the nondegeneracy used in [Section 7E](07e-band-products.md).

**Numerical.** [check_uniform_stack.py](../scripts/check_uniform_stack.py) compares (7D.2) to the order-two reflected transfer for two full oblique Galerkin rows, including off-diagonal entries in 3D. [Output](../data/check_uniform_stack.txt) also tests the first axial sums. The comparison uses the same transverse truncation on both sides.
