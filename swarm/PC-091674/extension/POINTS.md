# Calibration entirely inside the sub-Rayleigh support

**Theorem 29. Proved.** In the unknown-rotation experiment (J13) in [B9](SPLIT.md), the sufficient budget uses **only ordinary point inputs inside the object support** at every noise power, with no mode probes or extensions of the tilt range. The necessary budget allows the larger reference class in B7. Thus the same sharp two-resource criterion applies with or without the extra calibration options in B8.

This result is asymptotic. Some fixed constants in this proof are very large. The separate small-order protocols in part D have their own nonasymptotic proofs.

### Reason for the construction

At large angular order, calibration of the response to a small object can be as hard as the estimation problem itself. Trying to learn a full channel by inversion of the point responses would require uncontrolled precision. We instead estimate its action accurately on almost all the relevant directions. Only a **fixed number** of top directions are left. Select measurements sensitive to them modulo the lower directions, robust to the remaining error. Calibrate these few scalar tests on the original point inputs, using the same reference samples to estimate many coefficients. In this last step the errors multiply bounded input coordinates rather than potentially large polynomial coefficients of an optical contrast.

Write $a=\Delta/m$. When $z\le e^{-L/2}$ the previous proofs already use only point inputs on the support. Assume $z>e^{-L/2}$. By B8–B9 we have both budget types of at least the order
$$
                   M=C_0 z/(m S^2)                              \tag{P1}
$$
with $C_0$ as large a fixed constant as needed. We divide them into a fixed number of batches, changing constants. Thus $e^{1.4L}\le M\le e^{2.1L}$ for all sufficiently large $m$.

### Initial information from ordinary points

Use B8 §1 to get a preliminary $\widehat\mu$. Let $D=\rho_\mu-\rho_{\widehat\mu}$, $t_q=\Delta^q/q!$. Outside a set of probability at most $e^{-m}$ we have
$$
    \|D\|_1\le m^{12}/\sqrt M,\qquad
       |D_{ij}|\le \frac{m^{12}}{\sqrt M}
                      \big(t_{\min(i,j)}+\sqrt z\big)
                    \quad(0\le i,j\le6m).                          \tag{P2}
$$
We can also obtain, for each $1\le j\le m$, estimates of $\Pi\mathcal E(D_j)\Pi$ with simultaneous trace norm error at most $m^{12}/\sqrt M$. Here $D_j$ are the fixed B1 signed images. To check that the polynomial factors do not involve $\Delta$, the response interpolation in B8 uses $O(m^3)$ settings including all probes and index pairs. Use a multiple of $m$ in the tail exponent of (K7). On each setting the error is $O(m^2(t_q+\sqrt z)/\sqrt M+m^4/M)$ with $q$ the smaller index. Interpolation costs $O(m)$, and $O(m^2)$ entries suffice to bound the trace norm by absolute summation. The order-$8m$ and order-$6m$ Taylor tails are $o(1/M)$ uniformly. Also $\sqrt{Mz}\ge e^{0.4L}$ here. This verifies the displayed loose powers by the proof of (J8), and the additional estimates follow by integrating the interpolated settings against $C_j d\nu$. Use separate records for any subsequent shot-noise comparisons.

## 1. Intermediate powers, $z\le a^{1200}$

In this range we can still use B8 §2.1 without any extra process estimate. To see why, put $T=\min\{j:t_j\le m^{-100}\}$. Then $1\le T=O(\log m/\log\log m)$ by Stirling, even for very small $\Delta$. We have
$$
               s_{4T}\ge a^{500},\qquad s_{4T}/s_{2T}\le m^{-200}.
$$
Indeed $t_{T-1}>m^{-100}$ gives $(\Delta/T)^{T-1}\ge e^{-2T}m^{-100}$ by the factorial lower bound, also for $T=1$. Apply $s_{4T}\ge(\Delta/(16T))^{4T}$ to get the first inequality. For the second use $s_{4T}/s_{2T}\le t_T^2$.

Every entry of $D$ with larger index at least $2T$ is controlled by entries with both indices at least $T$ and a multiplier at most $3^T$. Indeed use (F5) in its three-term form only while the smaller index is below $T$. The total is at least $2T$ and cannot decrease, so the gap is then at least two. The smaller index increases at each step. Stop also at exit from the $6m$ square, where the ideal projection tail suffices. Thus (P2) gives
$$
  \|P_{\ge 2T}D\|_1\le m^{-80}/\sqrt M,\qquad
     \sqrt z\,\|K P_{<2T}\|\lesssim m^{-80} w(K)
$$
for $w(K)=r(K)+\sqrt z\|K\|$. For the second bound apply B8 (J10)'s synthesis estimate with cuts $2T,4T$. The low part costs $C\sqrt z\,r(K)/s_{4T}$, the higher inverse columns cost at most $C\sqrt{s_{4T}/s_{2T}}\,\sqrt z\|K\|$ by summing geometric ratios. As a result
$$
             |\operatorname{tr} K(\mathcal E-I)(D)|
                     =o(1)\,w(K)/\sqrt M
$$
by the expansion in B8 and (P2). With $\widetilde K=K$ this gives (J9). The final matched point sampling of B8 proves the assertion in this range.

## 2. A bounded number of unknown directions, $z>a^{1200}$

Use $d=3000$ fixed and $m>2d$. Write $I=\{1,\ldots,m\}$, $U=\{m-d+1,\ldots,m\}$ and $I_0=I\setminus U$. Denote the B1 §5 positive-index matrix at $2\Delta$ by $B$. Define exact input combinations and their compressions
$$
      \Psi_j=\sum_{i\in I}(B_{II}^{-1})_{ij}D_i,\qquad
              V_j=\Pi\Psi_j\Pi\quad(j\in I).
$$
The column sum of absolute multipliers is at most $C/\sqrt{S S_j}$ by the scaled inverse in B1 and summability of the geometric ratios. The corresponding polynomial kernel $b_j$ in B1 §5 is supported on $\Pi$. Equation (L8) gives
$$
 \|\Psi_j-b_j\|_1\lesssim\sqrt m\sqrt{S_{m+1}/S_j},
 \qquad \|\Psi_j\|_1\lesssim\sqrt m,\qquad
 \|\Psi_j-V_j\|_1\le e^{-4L}.                                     \tag{P3}
$$
For the last use the projection error $O(t_{6m+1})$ on each signed image and the column multiplier sum. In particular for $j\in I_0$ the first error is $\le a^{1400}$ since $S/S_{m-d}\le a^d$ for large $m$. For $j\in U$ it is $o(\sqrt m)$.

### Effective input coordinates and the precision actually needed

Let $c_j$ be the difference of the two object integrals of $C_j$, and $x=B_{I,\cdot}\,c$ the first $m$ kernel coefficients of $D$. Put $p=B_{II}^{-1}x$. All quantities are real in the phased convention of B1. Then
$$
 \begin{aligned}
 D&=\sum_{j\in I}x_j\Psi_j+R=\sum_{i\in I}p_i D_i+R,\qquad
                           \|R\|_1\lesssim\sqrt m S_{m+1},\\
 |p_i-c_i|&\lesssim\sqrt{S_{m+1}/S_i},\qquad
        |p_i|\le 4,\quad
        \max_{i\in I_0}|p_i|\le a^{800},\qquad
        \max_{j\in I}|x_j|\le a^{-640}S .                         \tag{P4}
 \end{aligned}
$$
These estimates refer to the event (P2). The first two are the Schur complement estimates of (L10) without restricting parity. Indeed $|c_j|\le2\sqrt2$, the discarded columns have summable $\sqrt{S_j}$, and each output row $k>m$ in the Schur complement has coefficient bounded by $C\sqrt{S_k S_{m+1}}$. The entry bound on $p_i-c_i$ follows by the same scaled matrix multiplication. Hence $|p_i|\le4$ for large $m$.

To see the bound on $x$, approximate the ideal kernel of $D$ by its Taylor polynomial of degree $6m$ in $(s-t)/2$. The sup error is $o(S^2)$. Its Hilbert–Schmidt norm is at most $\|D\|_1+o(S^2)$, so its supremum is at most $C m^2$ times this norm by the triangular density and polynomial derivative argument of B8 §2.2. Chebyshev coefficients are bounded by a constant times the supremum. Now $1/\sqrt M\lesssim \sqrt m S a^{-600}$, proving the stated bound. Finally
$$
      |p_i|\lesssim \frac{\max |x_j|}{\sqrt{S_i S}}                \tag{P5}
$$
by the scaled inverse. For $i\in I_0$ this gives $O(a^{860})$, as needed.

Recovering target differences from $p$ instead of $c$ incurs $o(1)$ in vector norm, by summing the second estimate of (P4) with weights $C\sqrt{m-i+1}$ for Legendre conversion. Thus the compact set
$$
 \mathcal C=\{\,p\in\mathbb R^m:\ |p_i|\le4,\quad
       |p_i|\le a^{800}\ (i\in I_0),\quad
                    \|B_{II}p\|_\infty\le a^{-640} S\,\}
$$
contains a suitable input vector with **bounded** sum of absolute coefficients. Throughout this proof constants may depend on the fixed $d$.

### Partial process calibration

On the Hermitian matrices supported on $\Pi$ write $G(X)=\Pi\mathcal E(X)\Pi$. Then $\|G-I\|_{1\to1}\le\delta=2\sqrt z\le1/4$. From the preliminary data one can find a real linear map $\widehat G$ on this space satisfying
$$
       \|\widehat G-I\|_{1\to1}\le\delta,\qquad
        \max_{i\in I_0}\|(\widehat G-G)V_i\|_1\le a^{800}.         \tag{P6}
$$
Indeed use the estimated signed-image outputs from (P2), combine the columns for $\Psi_i$ and use (P3). The errors for $i\in I_0$ are at most
$$
       C\,m^{12}/\sqrt{M S_i S}+e^{-4L}\le C a^{880}+e^{-4L}.
$$
The term $e^{-4L}=a^{4m}$ is negligible. Minimize the maximum residual on these observations over the compact ball of maps in (P6). The true map witnesses feasibility, so a measurable approximate minimizer within $a^{850}$ suffices. Finite-dimensional dense searches are enough. The ball is specified even on the exceptional set.

Put $T_*=\widehat G^{-1}G$. On the compressed space
$$
       \|T_*-I\|_{1\to1}\le 2\delta/(1-\delta)\le2/3,\qquad
       \max_{i\in I_0}\|(T_*-I)V_i\|_1\le2a^{800}.                \tag{P7}
$$
We emphasize that the first inequality can be a poor approximation to the unknown channel on the high directions. A bounded perturbation in that norm is enough.

## 3. Tests for the remaining directions

We give a bounded number of Hermitian observables $K_r$ on $\Pi$, chosen from the preliminary information, with
$$
 \begin{gathered}
   \|K_r\|\lesssim 1,\qquad r(K_r)\lesssim\sqrt z ,\\
 \sqrt m\,\max_{j\in U}|x_j|
   \ \lesssim\ \max_r\left|\operatorname{tr} K_r
              \mathcal E\left(\sum_{j\in I}x_j\Psi_j\right)\right|
                       +o(\sqrt m S)                              \tag{P8}
 \end{gathered}
$$
for every real vector $x$ with $|x_j|\le 2a^{-640}S$ on the event (P6). Use $K_r=(\widehat G^{-1})^*O_r$ for tests $O_r$ on the compressed space, with trace adjoint. Then $\|K_r\|\le(4/3)\|O_r\|$ and $\|K_r-O_r\|\lesssim\sqrt z\|O_r\|$. Test responses in (P8) are the pairings of $O_r$ with $T_*\sum x_j V_j$ up to $o(\sqrt m S)$ by (P3).

First use the tests $O_r=\sqrt m\,\Pi M_{r,\lfloor r/3\rfloor}\Pi$, $r\in U$, from B6. They have bounded norm, $r(O_r)\le C t_{\lfloor r/3\rfloor}=o(\sqrt z)$, and pair with the $b_j$ on $U$ by an upper triangular matrix with diagonal $\sqrt m$ and all entries $O(\sqrt m)$. Every $b_j$ for $j\in I_0$ pairs to zero. Consequently
$$
    \max_{r\in U}|\operatorname{tr}O_r\sum_{j\in U}x_j V_j|
               \ge c_d\sqrt m\max_{j\in U}|x_j|                   \tag{P9}
$$
by inversion in fixed dimension and (P3). The low directions $T_*V_j$, $j\in I_0$, pair to at most $C a^{800}$ by (P3), (P7), so their total effect for the stated $x$ is negligible. On the high directions the change due to $T_*-I$ costs at most $C_d\sqrt z\sqrt m\max_U|x_j|$. Thus for all $z\le z_0$ for a sufficiently small **fixed** $z_0>0$, the tests already prove (P8).


### Larger fixed powers

Let $\mathcal L=\operatorname{span}\{V_i:i\in I_0\}$ over the reals. Write $q(X)=\inf_{\ell\in\mathcal L}\|X+\ell\|_1$. On the span of the remaining $V_i$,
$$
          q(X)\asymp_d\sqrt m\,\max_{j\in U}|x_j|,\qquad
                         X=\sum_{j\in U}x_j V_j .                 \tag{P10}
$$
For the lower bound take a minimizer $\ell$, which has $\|\ell\|_1\le 2\|X\|_1$. On $\mathcal L$ one has
$$
  \max_{i\in I_0}|y_i|\lesssim m^2\|\ell\|_1,\qquad
                                      \ell=\sum_{i\in I_0}y_i V_i .
$$
In fact for $\sum y_i b_i$ this follows from the polynomial supremum estimate of (P4). The error $C m^3 a^{1400}\max|y_i|$ from replacing $b_i$ by $V_i$ is absorbed on the left. Thus the ideal tests in (P9) pair with the minimizing $\ell$ to at most $C m^3 a^{1400}\|X\|_1$. Equation (P9) gives (P10), using $\|X\|_1\lesssim_d\sqrt m\max|x_j|$ by (P3) for the upper bound.

The perturbation bound of (P7) preserves a fixed fraction of this **quotient norm** even when $z>z_0$. Use the minimum representative $X+\ell$ in the previous paragraph. By the same bound on its coefficients, $\|(T_*-I)\ell\|_1\le C m^3 a^{800}\|X\|_1$. Therefore
$$
 \begin{aligned}
   q(T_*X)&\ge q(X)-\|(T_*-I)(X+\ell)\|_1-\|(T_*-I)\ell\|_1\\
          &\ge \tfrac13 q(X)-C m^3 a^{800}\|X\|_1
           \ \gtrsim_d\sqrt m\max|x_j| .                          \tag{P11}
 \end{aligned}
$$
A test attaining the quotient norm of $X$ itself is an operator-norm contraction $O$ annihilating $\mathcal L$ with $\operatorname{tr}O X=q(X)$. It exists by finite-dimensional separation or extension of the norming functional from the quotient line. For this very test
$$
           \operatorname{tr} O T_*X\ge\tfrac13 q(X)
                                     -C m^3 a^{800}\|X\|_1
$$
by the same calculation. Thus the test need not know $T_*$. Choose such an $O$ for each point of a sufficiently fine fixed net in the unit $\ell^\infty$ sphere of the $d$ coefficients. This gives a fixed finite list with the lower bound up to a factor two, since $|\operatorname{tr} O T_*X|\le C_d\sqrt m\max|x_j|$ uniformly. Low terms in (P8) cost $o(\sqrt m S)$ again by (P7). In this range $z>z_0$ the bounded norms of the $O$ imply $r(K_r)\lesssim\sqrt z$. This proves (P8) in both regimes.

## 4. Final experiment and statistical errors

For each of the bounded number of tests $K_r$ use fresh independent samples to estimate
$$
        f_r=\operatorname{tr}K_r\mathcal E(D),\qquad
            g_{ri}=\operatorname{tr}K_r\mathcal E(D_i)
                                             \quad(1\le i\le m).
$$
Use the difference of scene and point references drawn from $\widehat\mu$ for $f_r$. For the whole row of $g$ draw probes $\Delta u$ from arcsine probability in $u$. Multiply each measurement by $C_i(u)$, using this **same data for every index**. This is legitimate for an incoherent object and a stable linear channel. By (P8), (J7) and $|C_i|\le\sqrt2$, each estimate has conditional rms error at most $C_d\sqrt{z/M}$ using the known exposure normalizations. Dependence between estimates in a row is immaterial.

Over $\mathcal C$ minimize
$$
         \max_r\left|\widehat f_r-\sum_i\widehat g_{ri}p_i'\right|
$$
to within $a\sqrt m S$, for instance by first near-minimizer in a dense sequence. The uniform perturbation of this criterion is bounded by
$$
 \mathcal R=\sum_r\left[
  |\widehat f_r-f_r|+
        4\sum_{i\in U}|\widehat g_{ri}-g_{ri}|
          +a^{800}\sum_{i\in I_0}|\widehat g_{ri}-g_{ri}|\right].
$$
Conditional on good preliminary information, $\|\mathcal R\|_{L^2}\lesssim_d\sqrt{z/M}$ by the triangle inequality and $m a^{800}\le1$. This bound avoids any factor growing with $m$ from fitting the unknown gains.

The vector $p$ in (P4) witnesses a noiseless residual $O(\sqrt m S_{m+1})$. Hence for the output $p'$ and $x'=B_{II}p'$ the maximum absolute test response in (P8) on $x'-x$ is at most $2\mathcal R+O(a\sqrt m S)$. Indeed apply the criterion at $p$ and the approximate minimizer, using the common $f$ and the identity $\sum_i(p_i'-p_i)D_i=\sum_j(x_j'-x_j)\Psi_j$. Thus
$$
              \max_{j\in U}|x'_j-x_j|
                    \lesssim_d \mathcal R/\sqrt m+o(S).
$$
To recover the desired Legendre vector difference from $p'$, the error relative to $p$ is bounded using B1 by
$$
 \begin{aligned}
   C\sum_{i\in I}\sqrt{m-i+1}\,|p_i'-p_i|
     &\lesssim \sum_{j\in I}\frac{|x'_j-x_j|}{\sqrt{S S_j}}\\
     &\lesssim_d \mathcal R/(\sqrt m S)+o(1).
 \end{aligned}
$$
Here $\sum_{i\le m}\sqrt{m-i+1}/\sqrt{S_i}\lesssim1/\sqrt S$ by geometric summability. For the right side, the terms with $j\in I_0$ are negligible by the constraints on $B_{II}p'$ and (P4), and $S/S_{m-d}\le a^d$. Add the exactly known target for $\widehat\mu$ and project to the B8 ball. By (P4), the conditional root mean squared error is at most $C_d/\sqrt{C_0}+o(1)$. Projection covers the exceptional probability as in B8. Taking $C_0$ large enough proves the claim.

Thus even if the only probe allowed is a point at a chosen location in the small object field, B7's obstruction is sharp. The linear-optical tests require mode control at the receiver. The result prices the reference photons. It makes no assertion that the number of settings or the precision needed to synthesize the observables is practical at the asymptotic constants.

