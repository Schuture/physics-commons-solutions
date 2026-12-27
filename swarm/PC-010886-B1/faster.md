# Excluding fast spin decay with a number

**Proved.** We show
\[
 \limsup_{R\to\infty} D_R<10^{18},\qquad
 D_R=\frac{B(R)}{4\pi R^3 g(R)^2},\qquad B(R)=\sum_{|x|\le R} G(x)^2. \tag{U1}
\]
Here balls are Euclidean and radii in (U1) are integers. Consequently, with an unspecified multiplicative constant but a specified exponent,
\[
 \frac{g(R)}{g(r)}\ge c_0 (R/r)^{-3/2+10^{-19}}\qquad(1\le r\le R). \tag{U2}
\]
The argument starts from Huang's two-way comparison of the bubble and the fourth cumulant. We replace a qualitative rigidity implication by a quantitative test in a band at an extremum of $D_R$. See [finite.md](finite.md) and [profiles.md](profiles.md) for the ingredients. The constants target a rigorous bound and are far from the numerical estimates.

## U1. A shell inequality

Along a profile subsequence in (P3) write $D_R\to L$, allowing $+\infty$. For every fixed $0<\tau<1$,
\[
 \frac{B(R)-B(\lfloor \tau R\rfloor)}{4\pi R^3g(R)^2}\ \longrightarrow\
       I_\tau=\int_\tau^1 F(t)^2\,dt, \qquad F(t)=t k(t).
 \tag{U3}
\]
The integral on the right is bounded by $32\tau^{-1/2}$ by (P6). We work only where $L>I_\tau$.

Let $\pi_s$ denote uniform spherical probability. Use the scaled tests
\[
 f=\pi_a,\qquad l=\pi_b/k(b),\qquad P=\pi_1,\qquad
 0<a<1-h<1+h<b,\quad 0<h<1/4 .
\]
In the next displays $G$ on tests denotes continuum energy with kernel $k$, and $H_Z(r)$ is the potential of $Z$ at radius $r$. In particular $H_P(1)=c$, with $1\le c\le 2$. Use the lattice annulus $1-h\le|x|/R\le1+h$ as separator. Let
\[
 M=\max_{|r-1|\le h} (H_f(r)+H_l(r)),\qquad
 e=\min_{|s-1|,|t-1|\le h}C(s,t).
\]
For $Z=f,l$, write $Y=Z+P/c$, and put
\[
 \begin{split}
 W_Z&=\frac{6}{L-I_\tau}\int_0^\infty
        r^2 \left(\sup_{u\ge0,\ |u-r|\le\tau}H_Y(u)\right)^2 H_P(r) H_Y(r)\,dr,\\
 E_Z&=\frac{2}{c}\left(12 k(h)[H_Z(1)+1]W_Z\right)^{1/4}.
 \end{split} \tag{U4}
\]
The convention at $L=\infty$ is zero. We claim
\[
                 1\le\frac{M^2}{2 e}-\frac1c+\frac{E_f+E_l}{2}. \tag{U5}
\]

Here are the scaling details. First replace the spheres by smooth radial averages of nearby spherical probabilities, retaining the same multipliers. Approximate a density on the lattice by Riemann weights $R^{-3}$, normalizing to its specified total mass. For each fixed smoothing width the scaled rows $G(Z,x)/g(R)$ converge locally uniformly to the continuum potentials by (P2)–(P3). This follows by truncating small relative distances and bounding the discarded sum by $O(\epsilon^{1+\alpha_0})$ for scaled distance $<\epsilon$ as $R\to\infty$. At large relative distances $r$ the scaled rows are bounded by $C/r$ uniformly by (P2). Thus for (F6) using neighbourhood radius $\lfloor\tau R\rfloor$, the upper limit of the mixed cumulant $J(P,Y,Y,Y)/g(R)^2$ is at most $W_Z$. In detail, the numerator sum divided by $R^3 g(R)^4$ has limsup bounded by $4\pi$ times the integral in (U4). The tail above $r=A$ is $O(1/A)$ by shell summation. The denominator divided by $4\pi R^3 g(R)^2$ tends to $L-I_\tau$ by (U3).

In (F8) take coefficient $1/c$ and buffer $s=\lfloor hR/2\rfloor$. For sufficiently small smoothing width this fits since $\sqrt{3}/2<1$. Divide by $g(R)$, so the product inside the fourth root uses four powers of $g(R)$. The scaled loss for $Z$ has lower limit at least
\[
       2H_Z(1)/c - 1/c - E_Z\ \ge\ 1/c - E_Z
\]
after removing the smoothing, by (P5). Here $g(2s)/g(R)\to k(h)$. The scaled loss for the sum $f+l$ is at most $M^2/e$ in the upper limit, by (F4) and (P4). Its mixed part is exactly twice the cross energy since deletion disconnects the two supports. That energy in the limit is $C(a,b)/k(b)\ge1$ by (P5). Removing smoothing in these inequalities is valid because $C(s,t)$ is jointly continuous for positive radii and continuous down to $t=0$ for $s$ in a compact subset of $(0,\infty)$. The row convergence of the continuum averages to the spherical rows is uniform on compact sets, with the same integrable tail in (U4). This proves (U5). There is no exchange of the small-neighbourhood limit with the bubble limit in this argument.

## U2. Record scales

Suppose first that $D_R$ is unbounded. Choose successive running maxima tending to infinity and pass to a profile subsequence. For $0<t<1$,
\[
 \left(\frac{\lfloor tR\rfloor}{R}\right)^3
       \frac{g(\lfloor tR\rfloor)^2}{g(R)^2}
 \ \ge\ \frac{B(\lfloor tR\rfloor)}{B(R)}
 \ \longrightarrow 1 .
\]
Thus $F(t)\ge t^{-1/2}$ there. In particular $H(1)=\int_0^1F\ge2$ and $c=H(2)/2>1$. But in (U5) the errors vanish, so sending $h\downarrow0$ gives $1\le(H_f(1)+H_l(1))^2/(2c)-1/c$. Now $a\downarrow0$, $b\uparrow\infty$ make both potentials tend to one by (P5). This forces $c\le1$, a contradiction.

Now let $L=\limsup D_R$ be finite and suppose $L\ge10^{18}$. Take a subsequence realizing $L$ and its profile. For $\tau=10^{-8}$ and every $t\in[\tau,2]$ we have
\[
 t^3 k(t)^2\ge 1-10^6/L,\qquad F(t)\ge .999\, t^{-1/2}. \tag{U6}
\]
Indeed for each such $t$ the limsup of $D_{\lfloor tR\rfloor}$ is at most $L$. By (U3) the scaled numerator of that ratio in the original units is at least $L-I_\tau\ge L-10^6$ in the limit, also for $t\ge1$ by monotonicity. This is where using the limsup rather than just a one-sided record is helpful. In particular $c\ge1.4$.

## U3. Constants

Use $h=1/1000$, $a=1/8$, $b=12$, keeping $\tau=10^{-8}$. The arithmetic in this section is checked with fractions in [tests/upper.py](tests/upper.py).

* On the band, (P5) and $k(r)\le(1-h)^{-16/5}$ give $H_f\le1.019$ and $H_l\le1.007$, whence $M\le2.03$.
* For $e$ use the integral defining $C$. From (U6) one gets
\[
 e\ge .999(\sqrt{2-2h}-\sqrt{2h+\tau})/(1+h)^2\ge 1.36.
\]
Also $H(2-2h)\ge2c-2h$ by monotonicity of $F$, and $H(2h)\le 2c h^{1/4}$ by (P6). Thus $e\ge .818 c$.
* Bound $H_f(r)$ by $U_f(r)=2k(\max(r,a))$, $H_l(r)$ by $U_l(r)=2\min(1,b/r)$, and $H_P(r)$ by $U_P(r)=2\min(1,1/r)$ using (P5) and monotonicity of $F$. These upper envelopes grow by at most $1.001$ if maximized within distance $\tau$ of $r$, by the logarithmic derivative bound in P4 and $(1-\tau/a)^{-16/5}<1.001$.
* Use the $L^3$ norm with measure $r^2 U_P(r)\,dr$. Then
\[
 \begin{split}
 \|U_P\|_3^3&=64/3,\\
 \|U_l\|_3^3&\le24 b^2<16^3,\\
 \|U_f\|_3^3&\le16\big[3.4^3 a^{-9/4}(1/3+4/9)+1\big]<38^3 .
 \end{split}
\]
For the second line split at $1,b$. For the third use $k(t)\le 3.4 t^{-7/4}$ below 1, splitting at $a,1$. Consequently $W_Z\le(6.1/L)(\|U_Z\|_3+2)^3$. This is at most $400000/L$ for $f$ and $40000/L$ for $l$.
* We have $12k(h)<8000000$ by (P6). Hence $E_f<.075$, $E_l<.044$. The right side of (U5) is at most
\[
 \frac{2.03^2/2-.818}{1.36}+\frac{.075+.044}{2}
   =\frac{132337}{136000}<1 .
\]
This proves (U1).

Finally $\liminf D_R\ge1$ by (U3) with $F(t)\ge1$ for $t\le1$, followed by $\tau\downarrow0$. The part from radii $R/2$ to $R$ alone has liminf at least $1/2$ in the normalization of (U1). Hence $B(2r)/B(r)\ge (1-4\cdot10^{-19})^{-1}$ for all sufficiently large integer $r$. Iteration, monotonicity and (U1) give (U2), absorbing bounded radii and dyadic rounding in the constant. In this conversion $-\log(1-4\cdot10^{-19})/(2\log 2)>10^{-19}$.

