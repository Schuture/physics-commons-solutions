# A sharper bubble bound by shifting the two predictors

**Proved.** With $B(R),D_R,g$ as in [faster.md](faster.md),
\[
  \limsup_{R\to\infty}D_R<5\cdot10^8,\qquad
  \frac{g(R)}{g(r)}\ge c_0(R/r)^{-3/2+10^{-9}}\quad(1\le r\le R). \tag{O1}
\]
This proof uses the finite inequalities of [finite.md](finite.md) and the profile theory of [profiles.md](profiles.md). We use U1–U2 of [faster.md](faster.md) only for scaling details and qualitative finiteness. In particular there is no input that an exponent exists.

The geometric observation is that for a test on just one side, deleting a separator has exactly the same effect as deleting the separator **and everything beyond it**. This permits using the entire opposite side in (F8), while using an arbitrarily thin separator in (F4). We also improve the fourth-moment error in (F8).

## O1. One-sided prediction error

On a finite graph take nonnegative tests $Z,P$, the latter a probability supported on a deletion set $T$. For a site $l$ in the support of $P$ and any graph made by deleting a subset of $T$, suppose the probability that its two-vacuum component exits $T$ is at most $e$ (zero if the site was deleted). Write
\[
      A_V=G(P,V)J(P,V,V,V),\quad
      L_T(Z)=G(Z,Z)-G_{-T}(Z,Z).
\]
Then for $b>0$,
\[
 L_T(Z)\ge 2bG(P,Z)-b^2G(P,P)
      -2b e^{1/4}\left(\sqrt{A_Z}+\frac{b^2}3\sqrt{A_P}\right)^{1/2}. \tag{O2}
\]
As in (F8) minimize the quadratic on $Z-tbP$ over all those graphs. At a minimizer with Gram matrix $K$, use (F2). The loss $D_l$ from erasing the two-vacuum component is entrywise nonnegative. In the signed quadratic, discarding the mixed term gives an upper bound $D_l(Z,Z)+t^2b^2D_l(P,P)$. On confinement the original signed loss is nonpositive by minimality. Thus Cauchy–Schwarz on escape with (F2) and the monotonicities from (F1)–(F3) gives
\[
 \big|K(P,Z-tbP)\big|^2
 \le\sum_l P_l[K(l,Z-tbP)]^2
 \le\sqrt e\,(\sqrt{A_Z}+t^2 b^2\sqrt{A_P}).
\]
For the last inequality use Cauchy–Schwarz in $l$ on each summand separately. Integrate the derivative of the minimum from 0 to 1 as in (F8), using concavity of the square root on the time average. This proves (O2).

## O2. Record profile and tests

Let $L=\limsup D_R$, finite by U2. Suppose $L\ge5\cdot10^8$. Take radii with $D_R\to L$ and extract the profile $k(t)=F(t)/t$. As in (U3),(U6), with $\tau=10^{-7}$ we have
\[
 I_\tau=\int_\tau^1 F(t)^2\,dt<110000,\qquad
 F(t)\ge\begin{cases}.9998t^{-1/2}&\tau\le t\le1,\\
 t^{-1/2}&t\ge1.\end{cases} \tag{O3}
\]
For $t\ge1$ the numerator of $D_{\lfloor tR\rfloor}$ is at least that of $D_R$ and its limsup ratio is tested against the same $L$, so $t F(t)^2\ge1$. For $t\le1$ the corresponding bound is $1-I_\tau/L$. Put $c=C(1,1)$ in the notation of P3. Then $1.413\le c\le2$, and with $d=c-1.413$,
\[
 \int_0^2 (F(t)-t^{-1/2})_+\,dt\le 2d,\qquad
 k(t)\le (1.10+1.34 d/\sqrt t)t^{-3/2}\quad (0<t\le1). \tag{O4}
\]
Indeed the integral of $\min(F(t),t^{-1/2})$ over $[0,2]$ is at least $2\cdot .9998(\sqrt2-\sqrt\tau)>2\cdot1.413$. Use convexity of $F$ to upper bound its value at $t$ by its mean on $[t/4,7t/4]$. The mean of the pure power is at most $1.10/\sqrt t$. We will use the same budget in
\[
 \frac{C(t,t)}{k(t)}\le1+\kappa,\qquad
     \kappa=\min(1,.42+2.51d)\qquad(.16\le t\le1).
 \tag{O5}
\]
This follows from $H(2t)\le 2\sqrt{2t}+2d$, (O3) and (P5). The power series proof of (P5) then gives $C(s,t)/k(t)\le1+\kappa(s/t)^2$ for $s\le t$ in the same range of **outer** radius $t$.

Use the constants and tests
\[
 \begin{split}
 a&=.16,\quad b=5,\quad h=.07,\quad p=1+h,\quad m=1-h,\quad \lambda=.8/c,\\
 f&=\pi_a,\qquad l=\pi_b/k(b),\qquad P_f=\pi_p,\qquad P_l=\pi_m .
 \end{split}
\]
Here $\pi_s$ is uniform spherical probability at radius $s$ and $p$ locally denotes a radius. As in U1 use $G$ on continuum tests with kernel $k$ and write $H_V(t)$ for a test potential.

**A small upper bound at the distant test.** We have
\[
       H_l(1)=C(1,b)/k(b)\le1.014 . \tag{O6}
\]
To see this use the positive exponential mixtures approximating $F$ from P3. For a single exponential $e^{-xt}$, $x\ge0$, the excess of the mean on $[4,6]$ over the value at 5, divided by the value at 1, is
\[
 e^{-4x}(\sinh x/x-1)
 \le e^{-4x}x^2/6+e^{-3x}x^4/120
 \le 1/(24e^2)+256/(120\cdot81e^4).
\]
The expression at $x=0$ is read by continuity, and $e$ here is the base of the natural logarithm. The first inequality follows by bounding the tail series by $x^4\cosh(x)/120$. The estimate passes to positive mixtures and their uniform limits on $[1,6]$. Apply $F(1)=1,\ F(5)\ge 1/\sqrt5$. This proves (O6).

## O3. Thin separator, shifted predictors

Use a shell of lattice width two about radius $R$ as separator $S$. As in U1, approximate all test spheres by smooth radial averages and use lattice Riemann weights, sending the smoothing width to zero **after** scaling. The scaled loss on $f+l$ from deleting $S$, divided by $g(R)$, has upper limit
\[
                (H_f(1)+H_l(1))^2/c
\]
by (F4),(P4). It equals the two separate scaled losses plus twice the scaled mixed entry, which tends to $2G(f,l)\ge2$. The separate losses are exactly unchanged if the deletion set for $f$ includes all sites beyond the shell, and that for $l$ includes all the sites inside the shell. This equality holds already on finite graphs by separation.

Use these larger sets in (O2) with coefficient $\lambda$ and predictor $P_Z$ for $Z=f,l$. The escape bounds, in units of $g(R)$, have upper limits at most
\[
 \begin{split}
 e_f&=6k(1.6h)\le161(1.10+4.01d),\\
 e_l&=12k(1.15h)\le526(1.10+4.73d). \tag{O7}
 \end{split}
\]
For the second cover by six axial mirrors at distance $1.15h R/2$ up to lattice rounding, since $1.15\sqrt3/2<1$. Use (F7) separately. For the first, at an outside predictor point use the unit vector towards the centre. It is a nonnegative combination of at most three unit axial or signed face-diagonal directions with sum of coefficients at most $\sqrt{3/2}$. Indeed order the absolute coordinates $x\ge y\ge z$ and restore signs at the end. If $x\ge y+z$, use coefficients $x-y-z,\sqrt2 y,\sqrt2 z$ along the first axis and the first two diagonals involving it. Their sum is bounded by $\sqrt{1+2(\sqrt2-1)^2}$. Otherwise use the three diagonals with coefficients such as $(x+y-z)/\sqrt2$, summing to at most $\sqrt{3/2}$. To get inside, a projection along one of the directions must increase by at least $hR/\sqrt{3/2}$ up to an error from smoothing and rounding. Use mirrors at $.8h R$ and (F7). For the diagonals the same proof works with a site mirror since nearest-neighbour steps cannot jump it and reflection preserves the lattice. In the last step of that proof retain the full-lattice pair to the reflected site and apply (P3) at its Euclidean separation. The margins permit first taking sufficiently small fixed smoothing widths. The remaining inequalities in (O7) are from (O4).

### Integrals controlling the errors

For $Z=f,l$ use $P=P_Z$. We need upper bounds $I_Z^*,I_P^*$ such that, for $V=Z,P$, the rescaled mixed cumulant in $A_V$ has upper limit at most $(6.1/L)I_V^*$ after smoothing is removed. The following suffice:
\[
 I_f^*=45(1+4.4d)^4,\qquad I_l^*=114,\qquad I_P^*=20 . \tag{O8}
\]
Indeed (F6), exactly as in (U4) with denominator $L-I_\tau$, gives the bound
\[
 \frac{6}{L-I_\tau}\int_0^\infty r^2 H_P(r)H_V(r)
              \left(\sup_{|u-r|\le\tau,\ u\ge0} H_V(u)\right)^2 dr .
\]
We use explicit upper envelopes for $H_V$ whose logarithmic slopes in $r$ (derivatives of $\log$ of the envelope) are bounded in modulus by 25. Thus maximizing the envelope in the above neighbourhood costs at most a factor $1.001$, and $6\cdot1.001^2 L/(L-I_\tau)<6.1$. The integral estimates below bound $\int r^2 H_P(r) \overline H_V(r)^3 dr$, using the corresponding envelope $\overline H_V$.

For $f$, set $U=1.10+3.35d$ and $z=\min(r/a,a/r)$. Use the continuous envelope
\[
    \overline H_f=U\max(r,a)^{-3/2}\max(1,\sqrt r)(1+\kappa z^2).
\]
This follows from (O4),(O5) up to $r=1$ and (P5) beyond, since $F(r)\le1$ there and $1+a^2<1.10$. The predictor satisfies $H_{P_f}\le1+r^2$ for $r\le1$ and $H_{P_f}\le2/r$ beyond, by (P5). The contribution above 1 is at most $2U^3(1+a^2)^3\le2.2U^3$. Below 1, substitute $x=r/a$ to bound by $U^3 a^{-3/2}J_0(\kappa)$, where
\[
 J_0(w)=\sum_{j=0}^3{3\choose j}w^j\left[
 \frac1{3+2j}+\frac{1}{1.5+2j}
        +a^2\left(\frac1{5+2j}+b_j\right)\right],
 \qquad b_0=3,\quad b_j=\frac1{2j-.5}\quad(j\ge1).
\]
Here the two upper limits above $x=1$ are extended to infinity except in the term with $b_0$, where the integral of $x^{-1/2}$ ends at $1/a$. By convexity between $.42$ and 1 and the endpoint values below $1.92,3.86$ respectively, $J_0(\kappa)\le 2+8.5d$. This proves the bound in (O8) for $f$.

For $l$ use the envelope
\[
 \overline H_l(r)=
 \begin{cases}
 1+(r/b)^2&r\le b,\\
 (b/r)\,[1+(2-r/b)_+^3]&r\ge b .
 \end{cases}
\]
For $b\le r\le2b$ split the average of $F$ on $[r-b,r+b]$ into the symmetric part $[r-b,3b-r]$ about $b$ and the remainder, on which $F\le F(b)$. Use (P5) on the first part. For $r\ge2b$ monotonicity suffices. Direct integration gives
\[
  \int_0^\infty r\overline H_l^3\,dr
       \le b^2\left(15/8+1+3/4+3/7+1/10\right)<4.16 b^2.
\]
For the last three terms drop the factor $x^{-2}$ on $1\le x=r/b\le2$ in the integrals involving $(2-x)^3$. Now $H_{P_l}\le2.54$ below radius 1 using $k(m)\le m^{-16/5}<1.27$, and $H_{P_l}\le(1+1/r^2)/r$ above. Beyond the last display this costs at most
\[
 2.54(1+b^{-2})^3/3+\log b+3/2+3/4+1/6+8/3<10 .
\]
Indeed split at 1 and $b$, using $\overline H_l\le2b/r$ in the last range. This proves the $114$ bound.

For a predictor $P=\pi_s$, $s=m,p$, use
\[
 \overline H_P(r)=k(s)\min(1,s/r)\left(1+\min(r/s,s/r)^2\right)
\]
by (P5) and monotonicity of $F$. The fourth-power integral is bounded by
\[
     m^{-9.8}\sum_{j=0}^4 {4\choose j}
               \left(\frac1{3+2j}+\frac1{1+2j}\right)<20,
\]
since $s^3k(s)^4\le m^{-9.8}$. All three stated envelopes are continuous with the claimed slope bounds on each piece, including at zero by a right limit.

## O4. Closing the estimates

For the leading terms of (O2) we have
\[
 \begin{gathered}
 H_f(1)\le 1+(c-1)a^2,\qquad H_l(1)\le1.014,\qquad
 .903\le p^{-3/2}\le G(P_f,f),\qquad 1\le G(P_l,l),\\
 G(P_Z,Z)\le1.06,\qquad G(P_Z,P_Z)\le 2.32,\qquad
 \frac{G(P_f,P_f)+G(P_l,P_l)}{2c}\le1.012 .
 \end{gathered} \tag{O9}
\]
Use (P5) with its Taylor argument, (O3),(O6). For the self-energies bound $H(2p)/2\le c+hF(2)$ and $H(2m)/2\le c-hF(2)$, dividing respectively by $p^2,m^2$. For their sum use $F(2)\ge.7$ and $c\le2$.

The total error in (O2) for $Z$ in units of $g(R)$ has upper limit $2\lambda E_Z/L^{1/4}$ or less, where
\[
 E_Z^4=6.1 e_Z (1.19 I_Z^*+5.25).
\]
Indeed $\lambda^2/3<.11$ and in bounding
$(\sqrt{1.06 I_Z^*}+.11\sqrt{2.32\cdot20})^2$ use the inequality $(u+v)^2\le1.12u^2+(1+1/.12)v^2$. Thus by (O7),(O8)
\[
   E_f\le16.1(1+4.4d)^{5/4}\le16.1+110d,\qquad
   E_l\le27(1+4.4d)^{1/4}\le27+30d.
\]
Use the secant on $[0,.6]$ for the first function, the tangent at zero for the second.

Apply the upper and lower loss estimates of O3, divide by $2\lambda$, and use (O9). This gives
\[
 \begin{split}
 \frac{E_f+E_l}{L^{1/4}}
 &\ge \frac{c-(2.014+(c-1)a^2)^2/2}{.8}+1.903-.8\cdot1.012\\
 &>.297+1.18d .
 \end{split}
\]
The last inequality follows from concavity and the two endpoints $c=1.413,2$. But $L^{1/4}>149$ and $149(.297+1.18d)>43.1+140d$. This contradiction proves the first assertion of (O1).

### From the bubble bound to the exponent

By (U3) and $F\ge1$ on $(0,1]$, $\liminf D_R\ge1$. For each fixed $K>1$,
\[
 \liminf_{R\to\infty} \frac{B(R)-B(R/K)}{B(R)}
                   \ge\frac{1-1/K}{L}.
\]
Use floors in the arguments of lattice sums. The assertion also holds along real $R$ using the profile argument at $\lfloor R\rfloor$. Since $\lim_{K\downarrow1}(1-1/K)/(2L\log K)>10^{-9}$, for some fixed $K$ and all sufficiently large $R$ we have
$B(R)/B(R/K)\ge K^{2\cdot10^{-9}}$.
Iterate, using monotonicity and absorbing bounded radii. Since $B(R)\asymp R^3g(R)^2$, this proves (O1). The same argument uses only the profiles and record properties specified in M1 of [massive.md](massive.md) to give the same bound uniformly in that regime.

**Computer-assisted (certified) arithmetic and finite tests.** [onesided.py](tests/onesided.py), [output](tests/onesided.txt) give the rational calculations. [erasure.py](tests/erasure.py), [output](tests/erasure.txt) check the signed minimum and one-sided inequality on a chain and a ladder, computing the excursion probabilities from connected double-current weights. These are obtained from the square of the zero-field partition function on each subset by removing the contributions of proper components.

**Numerical.** [shifted.py](tests/shifted.py) and [output](tests/shifted.txt) check the continuous bounds on sample kernels and illustrate the sensitivity to a change of predictor radius. These computations do not enter the estimates above.
