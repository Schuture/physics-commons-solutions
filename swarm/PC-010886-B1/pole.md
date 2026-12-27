# Uniform isolation at small transverse momentum

**Proved.** This file deduces the following statement from [the renewal equation](renewal.md). Use $\xi=1/\mu$ and dimensionless transverse momentum $p$, unrelated to the critical exponent denoted by the same letter elsewhere. For each real $p\in[-\pi\xi,\pi\xi]^2$, write
\[
 T_n(p)=\frac{e^{\mu n}}{H(0)}
                \sum_{u\in\mathbb Z^2} G(n,u)e^{\mathrm i p\cdot u/\xi}.
\]
These are moments $\int q^n\,d\pi_p(q)$ on $[0,1]$ of a nonnegative measure of mass at most one, as in [the proof of Z5](spread.md), using unit steps. Indeed after multiplying by $e^{\mu n}$ the moments remain bounded by 1, so the rescaled spectral support is in $[0,1]$.

For some $r,c>0$ independent of sufficiently small $t=\beta_c-\beta>0$ there are functions $h_\beta(p),d_\beta(p)$, even and invariant under the symmetries of the square, holomorphic and uniformly bounded in a complex neighbourhood of the closed square $[-r,r]^2$. For real $p$ there,
\[
 \begin{split}
    T_n(p)&=h_\beta(p)e^{-(n/\xi)d_\beta(p)}
                    +O(e^{-cn/\xi}),\\
     1/2\le h_\beta(0)&\le1,\qquad h_\beta(p)\ge c,\qquad
        d_\beta(0)=0,\qquad c|p|^2\le d_\beta(p)\le C|p|^2 .
 \end{split}                                                         \tag{V16}
\]
The first term is exactly the contribution of a single isolated atom in the measure. The rest is supported on $q\le e^{-c/\xi}$. For real momenta in the whole fundamental square **outside** $[-r,r]^2$, all the measure is supported on $q\le e^{-c/\xi}$, with a possibly reduced $c$. The assertion is about the spectral measure of the spin. It does not assert simplicity or a gap on a full Hilbert space.

## V8. Normalization of the kernel

For the construction in (V7), denote the operator-valued generating functions by
\[
  (A(z,\theta)f)_s
     =\sum_{k,v,r} z^k e^{\mathrm i\theta\cdot v/R} A_s(k,v,r) f_r,
           \qquad B(z,\theta) f =
          \sum_{v,r} z^K e^{\mathrm i\theta\cdot v/R} B(K,v,r) f_r .
\]
Here $B$ is a scalar functional. Write $\mathbf1$ for the constant vector, $P=A+\mathbf1 B$. Operators act on bounded sequences. Define $X(z,\theta),E(z,\theta)$ by the analogous sums in $j,u$, as vectors. By (V9) the operators and $E$ are holomorphic with uniform bounds depending on $L$ on $|z|\le1+c_L$, $|\operatorname{Im}\theta|\le c_L$ with $c_L>0$ small. Use smaller radii in the exponential weights to dominate differentiated series. The series for $X$ converges for $|z|<1$ at real momenta and satisfies $X=P X+E$ there.

Take a coordinatewise convergent subsequence of the Cesàro averages of $(\sum_u X_s(j,u))_s$ over $j=0,\ldots,m$ as $m\to\infty$. This uses only countably many graphs at a fixed temperature. Its limit $h$ satisfies
\[
                 c\mathbf1\le h\le C\mathbf1,\qquad P(1,0)h=h.         \tag{V17}
\]
Indeed the equation follows by taking limits through the sums with (V8), (V9) and the bounded plane masses. All constants here are independent of $\delta,L$ in (V8). No uniqueness of the vector is needed.

Write $b_*=B(1,0)h\asymp b=\delta/L$, and use $\|f\|_h=\sup_s |f_s|/h_s$. Let $|A|_0$ denote the operator summing the absolute values of the **individual** kernel entries at unit weights. Then
\[
             |A|_0 h\le h-\tfrac34 b_*\mathbf1.                       \tag{V18}
\]
Indeed $A(1,0)h=h-b_*\mathbf1$ and twice the weighted negative entry sum is at most $C\delta b+C e^{-cL}$. Choose $\delta$ sufficiently small, then $L$ sufficiently large. The same freedom to decrease $\delta$ and increase $L$ holds in the estimates below. Thus $U=(I-A)^{-1}$ exists by its series at $|z|\le1$ for real frequencies, with norm at most $C/b$, and is uniformly bounded for fixed choices on a slightly enlarged complex domain by (V9). Wherever the scalar denominator is nonzero, the generating function continues as
\[
 X= U E+(U\mathbf1)\frac{B U E}{1-Q},\qquad Q=B U\mathbf1 .              \tag{V19}
\]
This is obtained by applying $B$ to the equation for $X$. The right side agrees near $z=0$, and hence gives a meromorphic continuation.

## V9. A simple zero and a spectral interval

In this paragraph evaluations are at $(1,0)$. Since $U\mathbf1=h/b_*$, $Q=1$. Its $z$ derivative satisfies
\[
               Q_z= B U P_z h/b_* \ \ge\ c K/b_* .                   \tag{V20}
\]
The identity follows by differentiating $U$ and using $B_z=K B$. To see the sign, $P_z h=K h+O(e^{-cL})$ in sup norm since the excess delays have exponentially small total first moment by (V8). Also $B U$ is a signed functional of total mass 1 and negative mass at most
\[
                   C b (C/b)^2(C\delta b+C e^{-cL}).
\]
Indeed replace $A$ by its nonnegative part in the series for $U$, using the same bound for the new inverse by (V18), and use the difference-of-inverses identity. Thus $B U h\ge c$ by (V17) with our choice of constants. This proves (V20).

For fixed such $\delta,L$, the scalar function $1-Q(z,\theta)$ has a unique simple zero $z_0(\theta)$ in a disk of fixed positive radius about 1 for small complex $\theta$, and $z_0$ is holomorphic with $z_0(0)=1$. For clarity, bound all second derivatives by a common constant using the enlarged domain, take the disk small enough that at $\theta=0$ the nonlinear remainder is at most a quarter of the linear term on its boundary, and take the momentum neighbourhood so that the perturbation is smaller than a further quarter. Counting zeros by the argument principle gives the assertion, and the no-small-denominator estimate on the boundary is uniform. Thus derivatives and values of the residue and of the regular part on a smaller disk are uniformly bounded by Cauchy's formula.

In the empty state $o$ at real $\theta$ the function $a_o X_o$ is the moment series for $T_{jR}(\theta\xi/R)$ with only the first $N$ terms omitted. The measure here is the pushforward of $\pi_{\theta\xi/R}$ under $q\mapsto q^R$. At $\theta=0$ it has an atom of mass at least $1/2$ at one by (W2). In the continuation write its possible polar term in the form
\[
                   \frac{h_0(\theta)}{1-z/z_0(\theta)} .
\]
In particular $h_0(0)\ge1/2$ by multiplying by $1-z$ and taking the real limit from below. It follows by uniform derivative bounds that $h_0$ stays bounded away from zero near zero momentum.

Here is the spectral inference in detail. For real $\theta$ the full moment series has the form $\int(1-zx)^{-1}\,d\lambda(x)$ with $0\le x\le1$. It is real under conjugation. The continuation in this disk shares this symmetry by equality inside the unit disk. The unique pole is therefore real and $z_0\ge1$. Put $w=1/z$ and divide by $w$ to get the Stieltjes transform $\int(w-x)^{-1}d\lambda(x)$. Away from the pole the continuation is real analytic on a real interval about 1 of uniform size. Its negative imaginary part at $s+\mathrm i\epsilon$ is the integral of $\epsilon/((s-x)^2+\epsilon^2)$. Integrate over any closed subinterval avoiding the pole and let $\epsilon\downarrow0$. The analytic continuation makes this integral tend to zero, while for each $x$ in the interior the integral of the kernel tends to $\pi$. Thus there is no mass in the open interval. This use of the transform in the upper half-disk follows by the identity theorem there. At the pole $1/z_0$, multiplying by $w-1/z_0$ and approaching vertically identifies the atom with $h_0$ by bounded convergence. The remaining support is at most $1-c_1$ for some uniform $c_1>0$. Omitting or restoring finitely many moments does not change the inference.

Since $q\mapsto q^R$ is injective on this support, the result holds at **all** separations with
\[
 h_\beta(p)=h_0(pR/\xi),\qquad
        d_\beta(p)=(\xi/R)\log z_0(pR/\xi)
\]
using the branch near one. The symmetries follow from those of the pair on the real slice, then analytic continuation. In particular the Hessian of $d_\beta$ at zero is a scalar matrix. The scalar is bounded above and below by positive constants. Indeed, with $n\to\infty$ at each fixed temperature, $T_n(p\sqrt{\xi/n})/T_n(0)$ tends to $\exp(-p^T d_\beta''(0)p/2)$. In one coordinate the difference of this quotient from one in absolute value is between $c p_1^2-C p_1^4$ and $C p_1^2$ for small real $p_1$, by the second and fourth moment bounds of [U9 and U7](diffusion.md) and the Taylor inequalities for cosine. This gives the assertion and hence the two-sided bound throughout a small square by uniform analyticity.

## V10. The other real frequencies

Fix a small $r>0$ for which the preceding proof applies on the closed square, with slack. Use **another** construction (V7), if necessary, keeping $\delta$ small and making $L$ sufficiently large depending on $r$. Write $\theta=pR/\xi$ for real $p$ outside the small square in the fundamental square. The convolution in (V8) gives a factor of absolute value at most $1/4$ in $B(z,\theta)$ for $|z|\le1$. Indeed some coordinate has $|\theta_i|\ge c r$, $|\theta_i|\le \pi R$. A uniform translate by $[-m,m]$ in that lattice coordinate has multiplier bounded by $1/((2m+1)|\sin(\theta_i/(2R))|)$ for $m=\lfloor\sqrt L R\rfloor$, which is at most $C/(r\sqrt L)$. This also bounds the operator entrywise by a quarter of $B(1,0)$ in absolute value. By (V18),
\[
                  |P(z,\theta)f|\le (h-\tfrac12 b_* \mathbf1)
                              \|f\|_h .
\]
This contraction persists on $|z|\le1+c_L'$ with uniform $c_L'>0$ by (V9). Therefore $X=(I-P)^{-1}E$ is bounded and analytic on that disk. The moment sequence of the full graph has exponential decay in $j$ by Cauchy's formula. Positivity of its spectral measure implies support bounded away from one in $q^R$, as claimed. The fixed low-frequency radius was chosen **before** taking this second kernel. This avoids any competition between two small radii.

This proves (V16) and the high-frequency assertion. For example $H(n)e^{\mu n}/H(0)$ tends to $h_\beta(0)$ with error $C e^{-cn/\xi}$, uniformly as $\beta\uparrow\beta_c$.

**Computer-assisted (certified for finite cases) and numerical.** [pole.py](tests/pole.py) and [output](tests/pole.txt) check the normalization, a signed delayed example, inverse identity and scalar derivative by rational arithmetic, and the translation multiplier numerically. [layers.py](tests/layers.py) and [spread.py](tests/spread.py) test the spectral premises in small cylinders.
