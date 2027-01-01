# High precision and exact bias removal

**Proved, additional results.** Keep the rectangular pupil and the same positive image class. There are two distinct statements here.

1. For **every** $m\ge1$, $0<\Delta\le1/4$, $0<\tau\le1/10$, put $k=\lceil m/2\rceil$. Then with absolute constants,
$$
 n_Q\asymp \frac{1}{\tau^2 s_k(\Delta)^2},\qquad
 n_{\rm par}\asymp n_{\rm adj}\asymp
 \frac{4^{\lfloor m/2\rfloor}}{\tau^2 s_k(\Delta)^2}.
 \tag{P1}
$$
There is a countable one-photon measurement with exactly unbiased estimates and the indicated variance order. This is an option in the ideal model. The *finite* receiver in [NOTES.md](NOTES.md) already attains the requested fixed-tolerance asymptotics.
2. For **fixed** $m\ge1$ and fixed $0<\Delta\le1/4$, the small-tolerance camera threshold obeys
$$
 n_D\asymp_{m,\Delta}\frac{1}{\tau^2}
 \left(\frac{\log(1/\tau)}{\log\log(1/\tau)}\right)^{2m-1}
 \qquad(\tau\downarrow0). \tag{P2}
$$
Thus the increase in precision alone forces a growing gap. In particular no exactly unbiased camera estimator at a finite sample size can have uniformly finite total variance. Otherwise averaging independent blocks of that size would contradict (P2).

## 1. Countable quantum receiver

Use (5)–(6) in [NOTES.md](NOTES.md) at $c=\Delta$ with the negative sign. This time choose a *separate* cutoff $j$ for each $v_j$, so $f_j=\langle v_j,\psi_u\rangle$ has low Chebyshev coordinates exactly those of $T_j$ through degree $j$. We have $\|v_j\|\lesssim 1/s_j(\Delta)$. Write the full uniformly convergent expansion
$$
 f_j=T_j+\sum_{r\ge1} e_{jr}\frac{d_{j+2r}}{d_j}T_{j+2r}.
$$
We give explicit constants for the effect of all the higher coordinates. Put $t=\Delta/2\le1/8$ and
$$
 u_1=t/2,\qquad u_r=t^r/r!\ (r\ge2),\qquad
 q_0=1,\qquad q_r=1.4\,u_r\ (r\ge1).
$$
Then
$$
 |e_{jr}|\le q_r\quad(j\ge1),\qquad |e_{0r}|\le2q_r . \tag{P3}
$$
To prove this, denote by $K=X^\lambda Z (X^\nu)^\mathsf T$ the scaled matrix before multiplying by the leading-coefficient diagonals of NOTES §1. There $X^\lambda_{i,i+2r}\le u_r$ for $r\ge1$, because at $r=1$ the extra ratio $\sqrt{(i+1)(i+2)}/(i+3/2)$ is at most 1. For $X^\nu$ the analogous first off-diagonal is at most $t/\sqrt2$. Hence the off-diagonal row and column sums are bounded respectively by
$$
 e^t-1-t/2<0.071,\qquad e^t-1-t+t/\sqrt2<0.097.
$$
The bounds use $e^{1/8}<1.1332$ by the exponential series. It follows that on every finite principal section, $K$ differs from $Z$ in maximum row sum by at most $1.071\cdot1.097-1<0.18$. Its inverse therefore has maximum row sum at most $1/0.82$. For $i\le j$ and $r\ge1$, $|K_{i,j+2r}|\le1.097\,u_r$ by the triangular product and monotonicity of $u_r$. For $I=\{0,\ldots,j\}$, the entry $(K_{II}^{-1}K_{I,j+2r})_j$ is consequently bounded by $1.4u_r$. Returning to the matrix $B$ introduces $d_{j+2r}/d_j$ and the ratio $\Lambda^\nu_{j+2r}/\Lambda^\nu_j$, the latter equal to 1 except $\sqrt2$ at $j=0$. Conversion of the low target and the high response from $C$ to $T$ gives one more such ratio. This proves (P3). In particular all $f_j$ are uniformly bounded.

For each $l\ge1$ use the same observable $O_l$ as in NOTES §2, now with these separate cutoffs. Set $a=\lfloor l/2\rfloor$, $b=\lceil l/2\rceil$, $w_l=s_b(\Delta)$ and measure $w_l O_l$. Its second moment is at most an absolute constant by the amplitude and norm bounds just given. Put $\xi_j=w_j\int T_j\,d\mu$, $j\ge1$. The mean vector of all settings is a known constant vector plus $G\xi$, where the constant is the contribution from $T_0$. Both $G$ and the constant can be computed directly by the cosine product formula.

We now show $\|G-I\|_\infty<0.71$ in maximum absolute row sum. The ideal product $\gamma_l T_aT_b$ gives $T_l$ and for $l\ge2$ also $T_{b-a}$. After removing the constants it contributes an off-diagonal term only at odd $l\ge3$, of size $s_b/s_1\le\Delta/8$. For each pair of corrections $r,s\ge0$ with $h=r+s>0$, the two resulting Chebyshev indices are at most $l+2h$. For either positive index $i$,
$$
 \frac{w_l}{w_i}\frac{d_{a+2r}d_{b+2s}}{d_a d_b}
 \le\frac{(b+1)_h}{\sqrt{(a+1)_{2r}(b+1)_{2s}}}
 \le\sqrt{1+h}.
$$
Indeed the product of the two factorials in the denominator before cancellation is smallest at the most balanced split $a+h,b+h$. This gives 1 at even $l$ and $\sqrt{(b+h)/b}$ at odd $l$. Use $e_{j0}=1$. The exception for $a=0$ in (P3) is covered by $\gamma_1=1$ instead of 2. Thus the additional row sum is at most
$$
 2\sum_{r+s>0}(1+(r+s)/2) q_r q_s
 =2\left[(1+x)^2-1+(1+x)y\right],\qquad
 x=\sum_{r\ge1}q_r<0.1,\quad y=\sum_{r\ge1}r q_r<0.112 .
$$
Here $y=1.4(t e^t-t/2)$. Including $\Delta/8$ proves the bound. The known constant vector is bounded by boundedness of the responses.


The Neumann series gives an inverse with absolutely summable rows, uniformly bounded in row norm. Apply it after subtracting the known constants. Divide each of the first $m$ coordinates by $w_j$, and convert from $T_j$ to $a_j$ by (8) in NOTES. This gives a known affine estimator of the target vector in terms of all setting means, with columns $z_l$. We have
$$
 \sum_{l\ge1}\|z_l\|\lesssim
 \sum_{j=1}^m \sqrt{m-j+1}\,w_j^{-1}\lesssim s_k(\Delta)^{-1}.
$$
The last inequality follows by grouping equal $w_j$ and using the geometric decay of successive $s_j$. Choose each setting with probability $\pi_l$ proportional to $\|z_l\|$, omitting zero columns. Report the vector $z_l$ times the scaled outcome divided by $\pi_l$, plus the known affine constant. Absolute row summability gives unbiasedness, and the uniform second moment for each scaled measurement gives total variance at most $C s_k^{-2}$ per photon. Each realized setting uses finitely many pupil modes. Truncation to a sufficiently large finite list also works at any positive tolerance by the same absolute summability, with tail bias bounded by a constant times the omitted column norm sum.

For the adjacent sorter the same conclusion at its own scale follows directly from [SORTER.md](SORTER.md). Use all pair outputs and invert the positive-index block in (S2) on bounded sequences after subtracting the known constant term. Its Neumann series has uniformly absolutely summable rows. Apply each row to the per-photon response estimates of that file. The series converge absolutely in expectation and in the sense of summable $L^2$ norms. On division by $v_j$ from that file and conversion to Legendre coefficients, this gives exact unbiasedness and total variance $O(v_m^{-2})$ per photon, by the same column sum bound used there.

For the matching lower bounds, in NOTES §3 multiply the perturbation $T_m/2$ by $10\tau\le1$. The spectral interval for the Cholesky estimate is unchanged and the squared distance in (12) acquires the factor $(10\tau)^2$. In the sorter lower bound multiply the two perturbations of the midpoint by the same factor, keeping the endpoint masses unchanged. Its chi-squared bound acquires the same squared factor. In both tests the separation is at least $10\tau/\sqrt2$, so TV at most $1/2$ forces risk strictly greater than $\tau^2$. This proves (P1).

## 2. The cost of precision for a camera

Keep $m,\Delta$ fixed throughout this section. Constants may depend on both. The camera measures a bandlimited density. Its comparison norm in (14) of NOTES controls one derivative. Recovering the $m$th moment involves taking $m$ derivatives at a point. We quantify this distinction for both directions of the minimax problem.

### 2.1 Size of a polynomial derivative

On any fixed symmetric bounded interval with positive length, the norm of the functional $R\mapsto R^{(r)}(0)$ on polynomials of degree $\le M-1$ in the $L^2$ norm is
$$
 \asymp_r M^{r+1/2} \quad(M\to\infty,\ r\ge0\ \text{fixed}), \tag{P4}
$$
where the fixed interval may affect the constants. Indeed rescale to $[-1,1]$ with uniform probability. In the orthonormal Legendre basis $a_j$ the squared functional norm is $\sum_{j<M}|a_j^{(r)}(0)|^2$. Only $j\ge r$ with the same parity contribute. By Rodrigues' formula, writing $j=2l+r$,
$$
 |a_j^{(r)}(0)|=\sqrt{2j+1}\frac{(2l+2r)!}{2^{2l+r}l!(l+r)!}
 \asymp_r (l+1)^r ,
$$
so (P4) follows. An optimizer can be taken real with parity $r$, by using a multiple of the row of these signed derivative values.

### 2.2 Camera upper bound

Write $a_j=\sum_{l=0}^j b_{jl} u^l$. For a Hermitian function $P$ of frequency ($P(-z)=\overline{P(z)}$) define
$$
 \mathcal L_j(P)=\sum_{l=0}^j b_{jl}(2i\Delta)^{-l}P^{(l)}(0).
$$
For the characteristic function $H(z)=\int e^{2i\Delta zu}d\mu(u)$ these functionals give exactly $\beta_j$. Let $P_M$ denote its Taylor polynomial of degree $M\ge m$. Then $\mathcal L_j(P_M)=\beta_j$.

As in NOTES §6, estimate by weighted projection. Use all $\mathcal P P$ with $P$ a Hermitian polynomial of degree at most $M$, including the constant. Apply $\mathcal L_j$ to the projected polynomial. Explicitly for any real $L^2(w\,dx)$ orthonormal basis $\mathcal P P_i$ of this space, use the average of
$$
 \sum_i w(X)(\mathcal P P_i)(X)\,\mathcal L_j(P_i).
$$
On $[-1/2,1/2]$, the $L^2$ norm of $P'$ and the absolute value of $P(0)$ are bounded by $C\|g_P'\|_2$ since $g_P=(1-|z|)P$ vanishes at the two band edges and $1-|z|\ge1/2$ on this subinterval. Using (P4) on $P'$ and then (14), the norm of $\mathcal L_j$ in the projection metric is $O(M^{j-1/2})$ for $j\ge1$. This gives total variance $O(M^{2m-1}/n)$ by $w p_\mu\lesssim1$. The norm of the projection error contributed by $H-P_M$ is at most
$$
 \|\mathcal P(H-P_M)\|_w
 \lesssim (M+2)(2\Delta)^{M+1}/(M+1)!
$$
by Taylor's theorem and (14). Multiply by the functional norms to bound bias. For $T=\log(1/\tau)$ choose $M=\lceil 2T/\log T\rceil$. By Stirling's formula the bias norm is at most $\exp(-(2+o(1))T)=o(\tau)$. This proves the upper bound in (P2).


### 2.3 Camera lower bound with positive densities

Choose $M=\lfloor T/(2\log T)\rfloor$, $N=2M$, and take $R$ from (P4) on $[-1,1]$ at order $m-1$ with unit $L^2$ norm. Set $P(z)=i^m\int_0^z R(v)\,dv$. This polynomial has degree at most $M$, is Hermitian, has zero constant, and is bounded on the interval by Cauchy–Schwarz. We have
$$
 \|\mathcal P P\|_w\lesssim 1,\qquad
 |\mathcal L_m(P)|\gtrsim M^{m-1/2}.
$$
The first follows from (14), the second from (P4) for the top derivative and its upper bound for the lower derivatives. In particular the leading contribution cannot be canceled by those lower derivatives for large $M$.

Define a real linear functional $\ell$ on degree-$N$ polynomials by
$$
 \ell(u^j)=(2i\Delta)^{-j}P^{(j)}(0),\qquad 0\le j\le N .
$$
This pads all moments strictly above $M$ through $N$ with zero. As $\ell(1)=0$, the signed measure $g\,d\nu$ with $g=2\sum_{j=1}^N \ell(T_j)T_j$ represents this functional by cosine orthogonality. Its mass is zero. Then
$$
 \|g\|_\infty\le C^M M!.
$$
Indeed the absolute sum of monomial coefficients of $T_j$ is at most $3^j$ by its recurrence. A bounded polynomial $P$ of degree $M$ has each Chebyshev coefficient bounded by $2\|P\|_\infty$, so its monomial coefficients are bounded by $C^M$. Thus all values $\ell(u^j)$ are bounded by $C^M M!$ and expanding $T_j$ for $j\le2M$ proves the claim with a changed constant.

The characteristic function of $g\,d\nu$ agrees with $P$ in its first $N+1$ Taylor coefficients. As above, its remaining part contributes to the camera norm at most
$$
 C^M M!(N+2)(2\Delta)^{N+1}/(N+1)!=o(1).
$$
The padding is useful here to keep the tail small after the moment inversion. Denote the resulting signed camera density by $p_g$. Then $\|p_g\|_w\lesssim1$, so $\int p_g^2/p_\nu\lesssim1$ by (13). Use
$$
 d\mu_\pm=(1\pm\epsilon g)d\nu,\qquad
 \epsilon=\frac{5\tau}{|\mathcal L_m(P)|}.
$$
These are probability densities dominating $\nu/2$ for large $T$ since $\epsilon\|g\|_\infty\le\exp(-(1/2+o(1))T)$. Their last target separation is $10\tau$. Their chi-squared divergence per photon is at most $C\epsilon^2$. The same product testing argument as in NOTES §7 forces at least $c/\epsilon^2$ photons. This proves (P2).

