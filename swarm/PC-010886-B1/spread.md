# A uniform bound on transverse spread

**Proved.** Use $G=G_\beta$, $\mu=1/\xi$, $A=g_R$, $R=R(\beta_c-\beta)$ and the norm $\rho_\beta$ from [directional.md](directional.md). Uniformly in small positive $\beta_c-\beta$ and $n\ge R$,
\[
 \boxed{
 \begin{aligned}
  \sum_{u\in\mathbb Z^2}|u|^2 G(n,u)&\le C n R\, H(n),\\
                  G(ne_1)&\ge c\,(R/n)\,A\,e^{-n\mu},\\
  \rho_\beta(1,w)&\ge\mu+(c/R)\min(|w|^2,|w|)
                      &&(w\in\mathbb R^2).
 \end{aligned}}                                                       \tag{Z1}
\]
Here $\rho_\beta(1,w)$ means the norm of the vector $(1,w)$, and $H(n)=\sum_u G(n,u)$. This improves the uniform prefactor in [N12](path.md) along an axis to the power appearing in [Campanino, Ioffe and Velenik, Theorems A and B, (1.3)–(1.5)](https://arxiv.org/pdf/math/0111274) at **fixed** temperature. The argument gives a lower bound in position space and an upper bound for transverse variance. The [continuation](diffusion.md) gives the matching uniform upper bound by a separate path argument. No analyticity with a uniform radius at the mass shell is assumed. The proof uses [BR2, first line](curvature.md), [N9–N11](directional.md) and reflection positivity. It does not require a rate of convergence to rotational symmetry.

The idea is to compare plane sums tilted by a real exponential at different scales. The Fourier plane sum at a fixed real frequency is a positive Laplace transform in the plane separation. Taking high differences at a frequency varying with the step of differencing and integrating gives a constraint also at imaginary frequencies. If the growth rate of the tilt divided by its square increased without bound, each sufficiently large factor of increase would cost a fixed positive drop in a bounded monotone function.

## Z1. Tilted planes

Take separations $jR$, $j=0,1,\ldots$, and use the measures on one transverse coordinate
\[
  \nu_j=\frac{e^{\mu jR}}{H(0)}
       \sum_{u\in\mathbb Z^2} G(jR,u)\delta_{u_1/R},\qquad
  M_j(\lambda)=\int e^{\lambda y}\,d\nu_j(y).
\]
They are even. Their masses are in $[1/2,1]$ by (W2). We first establish for some $\lambda_0>0$ and $0\le\lambda\le\lambda_0$ that
\[
   c e^{j h(\lambda)}\le M_j(\lambda)\le C e^{j h(\lambda)},\qquad
   h(\lambda)=\lim_{j\to\infty}j^{-1}\log M_j(\lambda).                  \tag{Z2}
\]
All constants are uniform. The function $h$ is convex, nonnegative, bounded by a constant and vanishes at zero. Indeed the bound $G(x)\le C A e^{-c|x|/R}$ outside $Q_R$ from (I5), the critical upper bound inside and $H(0)\asymp R^2 A$ show $M_j\le C e^{C j}$ on such an interval. We take $\lambda_0$ sufficiently small for all the exponential tail estimates below.

For $j,k\ge4$, apply (N11) to the plane at $jR$ between $0$ and $( (j+k)R,u)$. To see that this is allowed, use the layer of a max cube with this plane as its front face, centered on the first axis and containing $0$ in its interior. For fixed endpoints let its radius increase to infinity. Replace each summand by the sum on its rectangle times $C/R^2$ by (N9), and use exponential decay to discard all other faces. Thus
\[
 G((j+k)R,u)\le \frac{C}{R^2 A}
             \sum_z G(jR,z)G(kR,u-z),\qquad M_{j+k}\le C M_j M_k.       \tag{Z3}
\]
This gives the limit and lower bound in (Z2) by subadditivity of $\log(C M_j)$ from index 4 on. To use any fixed step $j\ge4$ leave a final interval in $[4,4+j)$. The remaining assertions about $h$ follow by the bounds and Hölder.

We also have
\[
                 \sum_{l=0}^j M_l M_{j-l}\le C(1+j)M_j .               \tag{Z4}
\]
For $j\ge100$ omit the two end terms first. At $x=(jR,u)$ the sum of products of rows through all the intermediate planes is bounded by
\[
   \frac{C}{R}\sum_{z\in\mathbb Z^3}G(z)G(x-z)
                \le C(j+|u|/R) R^2 A\,G(x).
\]
For the first inequality thicken each plane by $R/4$ in the axial coordinate. All rows remain comparable by (N9) and I2, which cover also distances at least $R/2$. For the second use (BR2). Multiply by the weights in $M_j$ and divide by $H(0)$ for the extra normalization. The factor $|u|/R$ costs at most $C j$ on average. Up to $|u|\le C_0 jR$ this is immediate. Above this, take $C_0$ sufficiently large and use (I5), $\mu R\asymp1$ and small $\lambda_0$, for an exponentially small absolute contribution in the normalization of $M_j$, whereas $M_j\ge1/2$. This proves (Z4) since $M_l\le C$ for bounded $l$.

For $b_j=e^{-jh}M_j$ put $B(z)=\sum b_j e^{-jz}$, $z>0$. It converges by the limit already proved, is at least $c/z$ for small $z$ and satisfies $B^2\le C(B-B')$ by (Z4). Hence $(1/B)'\ge 1/(2C)$ on some fixed interval next to zero. Integration gives $B(z)\le 2C/z$ there. In particular $\sum_{l\le j} b_l\le C'(j+1)$. For large $j$, some $l$ in $[j/3,2j/3]$ has both $b_l,b_{j-l}$ bounded by a fixed constant, by counting. Equation (Z3) proves the upper bound in (Z2).

## Z2. An analytic comparison

We prove $h(\lambda)\le C\lambda^2$ near zero. We give details of the comparison since the fixed-frequency Fourier positivity is available for **real** frequencies. The real exponential tilt in (Z2) by itself does not have that positivity property.

Introduce the Poisson average
\[
 Q_s(z)=e^{-s}\sum_{j\ge0}\frac{s^j}{j!}
                       \int\cos(\sqrt z\, y)\,d\nu_j(y),\qquad
             g(\lambda)=e^{h(\lambda)}-1 .
\]
There is no choice of sign in the even integrand. Analyticity holds for $|\operatorname{Im}\sqrt z|<\lambda_0$ by (Z2), locally uniformly, including at zero. We have
\[
 \begin{split}
       c e^{s g(\lambda)}&\le Q_s(-\lambda^2)\le C e^{s g(\lambda)},\\
                  |Q_s(z)|&\le C\exp(s g(|\operatorname{Im}\sqrt z|)).
 \end{split}                                                         \tag{Z5}
\]
The function $g$ in this file is a tilt rate, distinct from the critical sequence $g_r$. For each $z\ge0$, $Q_s(z)$ is a positive mixture of $e^{-s r}$ with $0\le r\le1$. Indeed for the phase $e^{\mathrm i\sqrt z\, u_1/R}$ use the positive contraction of [W1](layers.md) on large transverse squares, with the phase in the spin sum and its conjugate at the other end. Absolute summability and overlap fractions give the Fourier plane sums at all separations. After dividing by $H(0)$ and multiplying by $e^{\mu jR}$ the $j$-th terms are moments of a positive measure supported in $[0,1]$, since they are bounded by $\nu_j(\mathbb R)\le1$. Taking the Poisson sum gives the assertion.

Fix a value $0<\lambda_*\le\lambda_0$ at which $g(\lambda_*)=K\lambda_*^2$, where $K\ge1$ and
\[
     g(\lambda)\le K\lambda^2\quad(\lambda_*\le\lambda\le\lambda_0),
          \qquad b=(K\lambda_*^2)^{-1}\ge 10 .
\]
For smaller $\lambda$, convexity gives $g(\lambda)\le K\lambda_*\lambda$. Use a sufficiently small fixed $\delta>0$, independent of these parameters. We claim that for $4\le a_1\le a_2\le b$,
\[
 \begin{split}
  I(a_2)&\le I(a_1)+C/a_1,\\
  I(a)&=\int_0^\infty 2^{-s/a} Q_s\left(\frac{\delta}{K}
                     \left(\frac1b-\frac1{a-1}\right)\right)\frac{ds}{a}.
 \end{split}                                                         \tag{Z6}
\]
For example, this integral converges since the growth rate in (Z5) here is at most $C\sqrt\delta/a$ by the two bounds on $g$.

### A positive difference

Set $W_a(t)=t/(t+a)$ and $z(t)=(\delta/K)(1/b+1/(1+t))$. For integer $k\ge1$ use
\[
 \frac1{B_k}\int_0^\infty \big(W_{a_1}(t)-W_{a_2}(t)\big)
       \sum_{l=0}^k(-1)^l\binom{k}{l}Q_{(k+l)t}(z(t))\,\frac{dt}{t}
                         \ge0,\qquad B_k=\frac1{k\binom{2k}{k}} .         \tag{Z7}
\]
This is nonnegative pointwise by the mixture just proved. The difference on an exponential is $e^{-k r t}(1-e^{-r t})^k$. The integral is absolutely convergent even term by term with the weight difference. Make the substitution $s=(k+l)t$ separately for each term. Define
\[
 \begin{split}
 P_k(v)&=\prod_{j=k}^{2k}\frac{j}{j-v},\qquad
 Z_s(v)=\frac{\delta}{K}\left(\frac1b+\frac{v}{s+v}\right),\\
 F_a(v)&=\frac{s}{s+a v}Q_s(Z_s(v)),\\
 T_k(a,s)&=\frac1{B_k}\sum_{l=0}^k(-1)^l\binom{k}{l}F_a(k+l).
 \end{split}
\]
Thus (Z7) is the integral of $T_k(a_1,s)-T_k(a_2,s)$ in $ds/s$. The residue of $P_k$ at $k+l$ equals $-(-1)^l\binom kl/B_k$. Accordingly $T_k(a,s)$ is the negative of the sum of residues at the positive nodes of $P_k F_a$. We estimate the part $s\le k$ and the tail separately.

### The pole at $-s/a$ for $s\le k$

For $\operatorname{Re} v\ge -s/2$ one has $|v/(s+v)|\le1$. In this half-plane $Q_s(Z_s(v))$ is analytic and bounded by $C e^{C\sqrt\delta s}$ by (Z5), also if the argument $v/(s+v)$ is replaced by any number of modulus at most 2. Here and below we decrease $\delta$ so the frequencies are in the analytic region, using $K\ge1$. Subtract its value with this argument replaced by 1. By Cauchy's derivative estimate the remainder has modulus at most
\[
                         C e^{C\sqrt\delta s}\frac{s}{|s+v|}.
\]
For the constant part the sole additional pole at $-s/a$ gives $T_k$ exactly by the sum of residues of the rational function. For the remainder move to the line $\operatorname{Re} v=-s/2$, closing to the right, where the arc integral vanishes by the decay of the rational factors. The additional pole is included with positive sign. Its contribution after recombining the two parts is
\[
                 \frac{s}{a}P_k(-s/a)Q_s(z(-a)).                       \tag{Z8}
\]
On the line $|P_k|\le(1+s/(4k))^{-k-1}\le e^{-s/5}$ for $s\le k$ and $|s/(s+a v)|\le C s/(a|v|)$. Since $|s+v|=|v|$, integration of the remainder on the line gives an error bounded by $C (s/a)e^{-c s}$ for $\delta$ small enough. It integrates in $ds/s$ to at most $C/a$.

For $s\le k$, $P_k(-s/a)\le e^{-s/(3a)}$ by the product. For fixed $s,a$ it tends to $2^{-s/a}$ by summing the logarithms. Thus (Z8) integrated over $0<s\le k$ tends to $I(a)$ by (Z5) and domination. It is important here to keep the upper cutoff until taking the limit.

### The tail $s\ge k$

Here we only need convergence to zero for each fixed choice of the two $a$'s and the tilt parameters. Enclose the positive nodes by the rectangle with real interval $[-r k,8k]$ and imaginary interval $[-8k,8k]$, using one of $r=1/8,1/4,3/8$ such that both $s/a_i$ have distance at least $k/20$ from $r k$. Each $s/a_i$ rules out at most one choice. On the boundary $|P_k|\le e^{-k/25}$ by the product. Inside and on the rectangle, $|s+v|\ge 5s/8$ and $|v|\le12k$. Thus
\[
 \left|\operatorname{Im}\sqrt{Z_s(v)}\right|
   \le C\sqrt{\delta/K}\min\left(\sqrt{k/s},\sqrt b\, k/s\right).
\]
For the first bound square the imaginary part of the square root of $1/b+w$, which is at most $|w|$. For the second use the difference from $1/\sqrt b$ choosing the square root with nonnegative real part. Hence (Z5) gives $|Q_s|\le C e^{C\sqrt\delta k}$ throughout. Indeed use the first bound in the quadratic estimate and the second in the linear one, with $\lambda_*=1/\sqrt{Kb}$. On the boundary,
\[
  \left|\frac{s}{s+a_1v}-\frac{s}{s+a_2v}\right|
              \le C_{a_1,a_2} k/s
\]
by the separation from the poles for $s\le 30 k\max_i a_i$, and by direct subtraction above that. Thus the integral of the absolute error from the rectangle contour over $s\ge k$ in $ds/s$ is $O_{a_1,a_2}(k e^{-c k})$, decreasing the fixed $\delta$ as necessary. Each extra pole inside has $s/a\le3k/8$, so its contribution is bounded by $C(s/a)e^{-c s/a}$ from (Z8), the product for $P_k$ and (Z5). The integral from $s=k$ of this last bound tends to zero as well. This proves (Z6).


## Z3. Bounding the growth rate

Keep $\delta$ as in (Z6), taking it less than $1/4$. Define
\[
              L(a)=\int_0^\infty 2^{-s/a}Q_s(0)\,\frac{ds}{a}.
\]
This is nonincreasing in $a$ by the positive mixture after (Z5) and lies in $[1/(2\log 2),1/\log 2]$. At the scale
\[
                      a_*=1+\frac{\delta}{1+\delta} b
\]
the argument in $I(a_*)$ is $-\lambda_*^2$. We consider only $b$ sufficiently large that $4\le a_*\le b$. By (Z5), $Q_s(-\lambda_*^2)\ge c e^{s/b}$. Thus on $[D b,2D b]$ it exceeds $Q_s(0)$ by at least one, choosing $D$ fixed large. Everywhere else it is at least $Q_s(0)$ by evenness. It follows that
\[
                             I(a_*)\ge L(a_*)+\epsilon                  \tag{Z9}
\]
for some fixed $\epsilon>0$ independent of the tilt and temperature.

Here is the precise counting argument. For the given temperature, move from $\lambda_0$ down toward zero, taking the **first** point where $g(\lambda)/\lambda^2$ reaches each successive level $K_j=K_0 B^j$, $j=0,1,\dots$, as long as it is reached. The constants $K_0,B$ will be large and independent of the temperature. The starting ratio lies below $K_0$, using boundedness of $h$ (work on a slightly smaller interval if necessary for continuity). Write $\lambda_j,b_j,a_j$ for the parameters $\lambda_*,b,a_*$ at those levels, using $b_j$ only in this paragraph and the next for these scales. Each level satisfies the required bound on all larger tilts. Since $g(\lambda)\le C\lambda$ by convexity, $b_j\ge c K_j$. Also
\[
  \lambda_{j+1}\le\lambda_j/B,\qquad b_{j+1}\ge B b_j
\]
by monotonicity of $g(\lambda)/\lambda$. Thus $K_0$ can be chosen to ensure all conditions on $b,a_*$ and also that $C/a_j\le\epsilon/4$ in (Z6).

Apply (Z6) with the parameters **of level $j+1$** and endpoints $a_j,a_{j+1}$. In $I(a_j)$ the magnitude of the imaginary frequency is at most $C\lambda_j/\sqrt B$ by the scale formula. Since $\cosh(v y)-1$ is convex in $v$ and vanishes at zero,
\[
 I(a_j)-L(a_j)\le \frac C{\sqrt B}\int_0^\infty
                  2^{-s/a_j} Q_s(-\lambda_j^2)\,\frac{ds}{a_j}
                \le \frac{C'}{\sqrt B}.
\]
Use $a_j/b_j\le 1/10+1/4<\log 2$ in the last step. Choose $B$ so this is at most $\epsilon/4$. From (Z9) and (Z6) we get $L(a_j)-L(a_{j+1})\ge\epsilon/2$ at every step. The number of steps is bounded by a uniform constant. By continuity on positive tilts and the first-level rule this proves
\[
                       0\le h(\lambda)\le g(\lambda)\le C\lambda^2 .
                                                                         \tag{Z10}
\]
This argument does not assume a finite limit of the quotient at zero.

## Z4. Spatial consequences

By (Z2), (Z10) and evenness, taking $\lambda=c/\sqrt j$ bounds $\int y^2\,d\nu_j(y)\le C j$ for $j\ge1$ since $\cosh u\ge u^2/2$. More precisely the plane probability proportional to $G(jR,u)$ has
\[
   \Pr(|u|>v R)\le C\exp\big(-c\min(v^2/j,v)\big)\qquad(v\ge0).
\]
Use both transverse coordinates and the exponential bound with $\lambda$ a sufficiently small constant times $\min(v/j,1)$. For arbitrary $n\ge R$ use the plane at $\lfloor n/R\rfloor R$ and (N9) pointwise, with (W2) for the masses. This proves the first line of (Z1). By Chebyshev, a transverse disk of radius $C\sqrt{nR}$ contains at least half the plane mass. Its largest row value is at most $G(ne_1)$ by axial comparison. Now (W2) and $H(0)\asymp R^2 A$ prove the second line.

For the third take $n=jR$ with $R$ fixed at the temperature in question and let $j\to\infty$. Keeping just the term at $\lfloor n w\rfloor$ in a tilted plane with the appropriate sign and larger transverse coordinate gives
\[
                 R(\rho_\beta(1,w)-\mu)\ge\lambda\|w\|_\infty-C\lambda^2
                              \qquad(0\le\lambda\le\lambda_0).
\]
Optimize up to the cutoff. In particular (N7) gives an upper bound $C A e^{-\mu n-c\min(|u|^2/(nR),|u|/R)}$ on individual rows when $n\ge R$. There is no factor $R/n$ asserted in this last upper estimate.

**Numerical and finite checks.** [spread.py](tests/spread.py) with [output](tests/spread.txt) tests the plane and Fourier comparisons on small transverse tori and the change of variables and contours in (Z7) on a Gaussian example with two spectral components. For finite transverse squares it uses displacement between two actual positions, so phases are allowed also away from the dual grid. The rational partial fractions and constant-term residue are **computer-assisted (certified for those finite examples)**. A failed numerical integration that continued (Z8) to $s=\infty$ at finite $k$ grows exponentially in that example. The pole contributes on the short interval, and the large-$s$ contour needs the other terms. The tests do not establish uniform constants.

