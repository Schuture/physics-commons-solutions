# Fractional power from the dark fringes

**Proved.** Write $L=\log(1/\Delta)$, $m=n+1$ in this appendix. The $n$ here indexes polynomials. The factor $r_m$ defined in (3) of [NOTES.md](NOTES.md) satisfies
$$
 \log (r_m/m)=\frac L3+
 O\left(1+L\sqrt{\frac{L+\log m}{m}}\right) \tag{F1}
$$
uniformly for $\log 4\le L\le c_*m$, with some absolute $c_*>0$, as $m$ increases. In particular for any fixed $C_*$, uniformly for $L\le C_*m^{1/3}$,
$$
 n_D\asymp_{\tau,C_*}
 \frac{\Delta^{2/3}}{m^2}\,[m!(2/\Delta)^m]^2 . \tag{F2}
$$
The fractional exponent in the dark-fringe correction is different from the fixed-order power 1. In the much narrower regime $L/m\to\infty$, $\log(r_m/m)\sim L/2$. The exact finite Gram formula in the main result also covers the intermediate regime and all sequences oscillating between regimes.

**Mechanism.** Positive frequency $z$ and negative frequency $z-1$ in (3) have magnitudes $z$ and $1-z$. For a high-degree polynomial the angular phase $\arccos z$ varies faster on the outer part $z>1/2$ than $\arccos(1-z)$. Lower degrees on the outer part can imitate an oscillation from the inner part. The reverse imitation fails for the leading harmonic. The outer part $|\cos\theta|>1/2$ has angular fraction $2/3$. This is why $2/3$ of the logarithmic sensitivity enhancement from the zeros survives in (F2).

### 1. Two elementary reductions

In (3) it suffices by reflection to take $H$ of parity $m$ with leading coefficient $2^{m-1/2}$. Write $H(z)=zD(z)$, with $D$ of parity $n=m-1$, leading coefficient $\sqrt2\,2^n$. Put $W(z)=z(1-z)$ for $0\le z\le1$ and $\sigma=(-1)^n$. Exactly,
$$
 \|H\|_A^2=2\int_0^1|(WD)'|^2+
 e^L\int_0^1|(W(z)(D(z)-\sigma D(1-z)))'|^2\,dz . \tag{F3}
$$
Here and below an integral on $[0,1]$ is in $dz$. For real smooth $f$, integration by parts gives
$$
 \int_0^1 |(Wf)'|^2=\int_0^1(W^2|f'|^2+2W|f|^2).
$$
Consequently $R=D'$ satisfies
$$
 \|W R\|_2\le \|H\|_A,\qquad
 \|W(z)(R(z)+\sigma R(1-z))\|_2\le e^{-L/2}\|H\|_A. \tag{F4}
$$

For the second reduction, retain just the folded term of (3). Before the derivative the image of $z^j$ is $(1-z)z^j+z(z-1)^j$ with leading term $(1-j)z^j$ for $j\ge2$, and zero for $j=1$. These polynomials vanish at both endpoints. Thus the derivatives for $2\le j\le m$ span all polynomials of degree $\le m-1$ with integral zero on $[0,1]$. The smallest possible $L^2$ norm of the folded derivative at the prescribed leading coefficient is attained by a multiple of the shifted Legendre polynomial of degree $m-1$, giving
$$
 f_m=\frac{m(m-1)2^{m-1/2}}{\sqrt{2m-1}\binom{2m-2}{m-1}}
 \asymp m^2 2^{-m}\quad (m\ge2).
$$
Hence $e^{L/2} f_m\le r_m\lesssim m e^{L/2}$, proving the large-$L/m$ assertion. For fixed $m\ge2$, $\sqrt\Delta\,r_m\to f_m$ by using any fixed polynomial minimizing the fold. Below we analyze the other regime.


### 2. Separating the two frequencies

Take $0<a\le 1/40$ and assume
$$
 n a^2\ge K_0(L+\log(n+1)) . \tag{F5}
$$
All constants in the proof are absolute. The constant $K_0$ can be chosen sufficiently large once at the end. In particular an error $C n^C \exp(CL-cna^2)$ with fixed $c>0$ in any of the finitely many estimates can be made at most $e^{-L}n^{-2}$. We will prove
$$
 c n e^{L/3-CaL}\le r_m\le C n e^{L/3+CaL} . \tag{F6}
$$

Here is a useful cutoff and its quantitative frequency separation property. Write $b=1/2+2a$, and form the entire function
$$
 M(z)=\sqrt{Kn/\pi}\int_b^\infty e^{-Kn(z-y)^2}\,dy .
$$
Take a sufficiently large absolute $K$. On the real line $0\le M\le1$, with derivative $\sqrt{Kn/\pi}\,e^{-Kn(z-b)^2}$, and for $x\in\mathbb R$
$$
 |M(x)-\mathbf 1_{x>b}|\le e^{-Kn(x-b)^2}.
$$
The last bound follows by translating the Gaussian tail. We have $|M(z)|\le e^{Kn(\Im z)^2}M(\Re z)$ as well. There is an absolute $\varepsilon>0$ such that for $s=\varepsilon a$, $0\le j\le n$ and every real $\theta$,
$$
 e^{-ns}\left|M(z)T_j(1-z)\right|\le e^{-cna^2},
 \qquad z=\cos(\theta\pm i s). \tag{F7}
$$

To verify this put $x=\cos\theta$, so $|\Re z-x|\le s^2$, $|\Im z|\le2s$ for small $s$. If $x\ge1/4$, $\phi(\theta)=\arccos(1-\cos\theta)$ is analytic in a fixed complex neighborhood of this real arc with bounded second derivative, because $1-x\in[0,3/4]$. Hence
$$
 |T_j(1-z)|\le\exp\{n(s v(x)+C s^2)\},\qquad
 v(x)=\frac{\sqrt{1-x^2}}{\sqrt{2x-x^2}}.
$$
Since $1-v^2=(2x-1)/(2x-x^2)$, for $x\ge1/2+a$ we have $v\le1-c a$. The exponent after multiplication by $e^{-ns}|M|$ is at most $n[-c a s+(C+4K)s^2]$. For $1/4\le x<1/2+a$, write $h=b-x\ge a$. Now $v\le1+C h$ and the exponent is at most $n[C h s+(C+4K)s^2-Kh^2/4]$, using $s^2\le h/2$. Finally if $x<1/4$, use $|T_j(1-z)|\le 7^n$ by the three-term recurrence and $|1-z|\le3$. The corresponding exponent is at most $n[\log 7+4Ks^2-K/64]$. Choosing $K$ large and then $\varepsilon$ small makes all three bounds at most $-c' n a^2$. This proves (F7). The same crude real-axis estimate shows
$$
 |M(x)T_j(1-x)|\le e^{-c n},\qquad -1\le x\le0,
$$
also for the first derivative after decreasing $c$. For instance on $|y|\le 2$ the derivative of $T_j(y)$ is bounded by $7^n$ on applying the Cauchy estimate on the circle of radius 1.

Two uses of (F7) will suffice. Let $\|[T]P\|_1$ be the sum of absolute Chebyshev coefficients of a polynomial of degree at most $n$. If $g$ has only nonnegative frequencies and is analytic and bounded in the upper half-plane, continuous and $2\pi$-periodic up to its boundary, shifting the contour by $+is$ gives
$$
 \left|\int e^{i(n-1)\theta}g(\theta) M(\cos\theta)P(1-\cos\theta)\,d\omega\right|
 \le C\|g\|_\infty\|[T]P\|_1 e^{-c n a^2}, \tag{F8}
$$
where $d\omega=d\theta/(2\pi)$ on the circle. Shifting by either sign similarly bounds the Fourier coefficient at $|l|\ge n$ of $M(\cos\theta)P(1-\cos\theta)$ by
$$
 \|[T]P\|_1 e^{-c n a^2-s(|l|-n)}. \tag{F9}
$$
All such contour uses have periodic integrands, so vertical ends cancel.

### 3. Analytic weights

For either sign let $\chi$ be the smoothed indicator of $|\cos\theta|\ge 1/2\pm4a$, obtained by convolution with the normalized Fejér kernel of order $d=\lceil a^{-2}\rceil$. Explicitly the kernel is $d^{-1}|\sum_{l=0}^{d-1}e^{il\theta}|^2$ with measure $d\omega$. It is nonnegative, of integral one, and its integral outside angular distance $a$ of zero is $O(1/(da))=O(a)$ by the geometric sum formula. Thus $0\le\chi\le1$ and it agrees with the indicator up to $O(a)$ wherever $|\cos\theta|$ is at least $a$ away from the threshold. Its mean is $p=2/3+O(a)$ by the arc lengths. It is even and $\pi$-periodic. Its coefficients obey $|\widehat\chi_l|\lesssim 1/l$ for $l>0$ by integration of the indicator over a bounded number of arcs and the multiplier bound 1.

Set
$$
 U(\theta)=2\sum_{l=1}^{d}\widehat\chi_l e^{il\theta},
 \qquad A_\pm(\theta)=\exp(\pm L U(\theta)/2).
$$
Thus $\Re U=\chi-p$ on the real axis. The $A_\pm$ have only nonnegative even frequencies, real Fourier coefficients and constant term one. Their absolute values are $\exp(\pm L(\chi-p)/2)$ and $|A_\pm'|\lesssim Ld|A_\pm|$ on the real circle. They are bounded in the upper half-plane by their boundary maxima, by the disk maximum principle applied in the variable $e^{i\theta}$.

When needed, truncating either $A_\pm$ to frequencies $0,\ldots,n$ changes its value and first derivative by at most $e^{-L}n^{-2}$ uniformly. Indeed, on $\theta-i/d$ the change in $U$ from real $\theta$ is bounded by $C\sum_{l\le d}(e^{l/d}-1)/l\lesssim1$. Contour shifting therefore bounds coefficient $l$ by $\exp(C L-l/d)$. Sum the tail with weights $1+l$ and use (F5), since $1/d\ge a^2/2$. Also $Ld\lesssim n$.


### 4. Lower bound

Take $R=D'$ from (F4). A crude bound used only against exponentially small errors is
$$
 \|[T]R\|_1\lesssim n^4\|H\|_A . \tag{F10}
$$
For this, on $[-1,1]$ we have $\|R\|_\infty\le C n\|R\|_{L^2}$ by the Legendre expansion and $|P_j|\le1$ on this interval. The latter classical inequality also follows by averaging $(x+i\sqrt{1-x^2}\cos t)^j$ in $t$ over the circle, which gives $P_j(x)$ by summing the generating function. Remove neighborhoods of $-1,0,1$ of radii $c/n^2$ for small enough $c$. They contain at most half the squared $L^2$ norm by the sup bound, and on the rest $W(|x|)\gtrsim n^{-2}$. Use parity and (F4), then bound each Chebyshev coefficient by twice the sup norm.

Choose the higher threshold $1/2+4a$ in §3 and put
$$
 Q(\theta)=(1-e^{4i\theta})^3,\qquad g=Q A_+.
$$
The purpose of $Q$ is to give a bounded functional on the weighted norm in (F4). Indeed for either half of the circle in $x=\cos\theta$ one has, for $f$ on $[0,1]$,
$$
 \int |Q(\theta) f(|x|)|\,d\omega\lesssim\|W f\|_2.
$$
Use $|Q|=64|x|^3(1-x^2)^{3/2}$ and Cauchy–Schwarz after changing variable. On $|x|\le1/2+3a$, $|A_+|\le e^{-L/3+CaL}$. Everywhere $|A_+|\le e^{L/6+CaL}$.

The constant coefficient of $g$ is 1. The leading coefficient of $R$ is $n\sqrt2\,2^n$. Therefore
$$
 2\sqrt2\,n=\int e^{i(n-1)\theta} g(\theta)R(x)\,d\omega .
$$
Split the integral with the three factors $1-M(x)-M(-x)$, $M(x)$ and $M(-x)$. The first part has modulus at most $C e^{-L/3+CaL}\|H\|_A$, by the small bound on $A_+$ in the inner region and exponential smallness of this first factor for $|x|\ge1/2+3a$. The other two integrals agree by parity under $\theta\mapsto\theta+\pi$.

In the $M(x)$ integral replace $R(x)$ by
$$
 [R(x)+\sigma R(1-x)]-\sigma R(1-x).
$$
For the bracket on $x\ge0$, (F4) bounds the integral by $C e^{L/6+CaL} e^{-L/2}\|H\|_A$. On $x<0$ the mask absorbs exponential growth, using the real-axis estimate after (F7) and (F10). The last term over the whole circle is bounded by (F8), (F10) and (F5). This proves the lower bound in (F6).

### 5. Upper bound

Choose the lower threshold $1/2-4a$ and let $A$ be $A_-$ truncated as in §3. Define a polynomial by
$$
 D_0(\cos\theta)=2\sqrt2\,\Re\{e^{in\theta} A(-\theta)\}.
$$
It has parity $n$ and leading coefficient $\sqrt2\,2^n$. Write $B_0=e^{L/3+CaL}$ and $B_1=e^{-L/6+CaL}$. With an appropriate absolute $C$ the value and angular derivative of $D_0$ are bounded by $C B_0$ and $C n B_0$, respectively, and on $|x|\ge1/2-3a$ by $C B_1$ and $C n B_1$. This follows immediately from the absolute values and derivative estimates in §3.

Now correct the slower oscillation from the other half, using
$$
 E(x)=\sigma M(x)D_0(1-x)+M(-x)D_0(1+x).
$$
Take $D=D_0+E_{<n}$, where $E_{<n}$ retains the Chebyshev degrees below $n$. The correction has parity $n$ and does not change the leading coefficient. By (F9) and its translate by $\pi$, the tail of $E$ and its angular derivative are bounded uniformly by
$$
 C n B_0 e^{-c n a^2}\sum_{l\ge n}(1+l)e^{-s(l-n)}\le e^{-L}
$$
by (F5). Here $\|[T]D_0\|_1\lesssim n B_0$. The real-axis bound after (F7) handles the term with $M(-x)$ on $x\ge0$, including its derivative. Hence for $0\le x\le1$ we have
$$
 D(x)=D_0(x)+\sigma M(x)D_0(1-x)+e(x), \qquad
 |e(x)|+\sqrt{1-x^2}|e'(x)|\lesssim e^{-L}. \tag{F11}
$$

We detail the bounds on this correction. Use $|M'|\lesssim\sqrt n$ and $W(x)=W(1-x)\le\sqrt{1-x^2}$ on the positive half. Equation (F11) gives
$$
 |D|+ W|D'|\lesssim n B_0 .
$$
For $x\ge1/2$, the folded difference in (F3) equals
$$
 (1-M(1-x))D_0(x)-\sigma(1-M(x))D_0(1-x)+e(x)-\sigma e(1-x).
$$
Its absolute value plus $W$ times the absolute derivative is $O(n B_1)$. For the first term use the outer bounds on $D_0$. For the second term, when $x\le1/2+3a$ the reflected argument $1-x$ still lies in that outer region. At larger $x$ use $|1-M(x)|+|M'(x)|\lesssim (1+\sqrt n)e^{-Kna^2}$ and (F5). Reflection handles $x\le1/2$ as well. Equation (F3) therefore yields $\|H\|_A\lesssim n(B_0+e^{L/2}B_1)$, proving (F6).

Finally take $a=\sqrt{K_0(L+\log(n+1))/n}$, which is at most $1/40$ for large $n$ if $c_*$ is sufficiently small. This proves (F1) and (F2).

### 6. Exact leading factor for fixed and polynomial widths

**Proved.** Write $R_m(c)$ for the residual (3) with fold multiplier $c$ instead of $1/\Delta$. In particular $r_m(\Delta)=R_m(1/\Delta)$. For all sequences $c\ge1$ with $\log c=o(m^{1/3})$,
$$
 R_m(c)^2\sim C_0 m^2 [(1+c)(1+2c)]^{1/3},\qquad
 C_0=4\pi\exp\!\int\log\frac{W(|\cos\theta|)^2}{|\sin\theta|}\,d\omega
 =\frac{\pi}{2}\exp(-8G/\pi),
 \tag{F12}
$$
where $G=-\int_0^{\pi/4}\log(\tan t)\,dt$ is Catalan's constant. The product inside the cube root is a consequence of a local quadratic completion at the two frequencies. Its geometric mean over the pupil angle gives the leading factor.

**Pair decomposition.** Put $a_o=1+c$, $a_i=(1+2c)/(1+c)$, $\lambda=c/(1+c)$. On $x\in[0,1]$ call $x>1/2$ outer and $x<1/2$ inner. Set $w_e(x)=a_o$ on the outer interval and $a_i$ on the inner, extending evenly. For a $D$ as in (F3) put
$$
 D_e(x)=D(x)-\sigma\lambda {\bf1}_{x>1/2}D(1-x)\quad(x>0)
$$
and extend with parity $n$. Use piecewise derivatives only. Completing the square in (F3) gives exactly
$$
 \|H\|_A^2=\int_{-1}^1 w_e(x)
 \left[W(|x|)^2|D_e'(x)|^2+2W(|x|)|D_e(x)|^2\right]dx .
 \tag{F13}
$$
Here the norm uses the multiplier $c$. For example the two positive arguments $x>1/2$ and $1-x$ in the derivative term have form, after factoring $2W^2$,
$U^2+V^2+c(U+\sigma V)^2=a_o(U+\sigma\lambda V)^2+a_i V^2$.
The nondifferentiated form has the opposite sign. This uses the integration by parts identity following (F3) on the original smooth functions, prior to the piecewise completion.

Put
$$
 B=a_o^{2/3}a_i^{1/3},\quad L'=\log(a_o/a_i),\quad
 b_R=W(|\cos\theta|)^2|\sin\theta|,\quad
 b_D=W(|\cos\theta|)^2/|\sin\theta|.
$$
Use $\mathfrak g(f)=\exp(\int\log f\,d\omega)$ for positive almost everywhere weights here. Thus $\mathfrak g(b_R)=\mathfrak g(b_D)/4$ by the circular log sine integral. For clarity, the mean of $\log|\sin\theta|$ is $-\log 2$ by the double-angle identity and symmetry. The sum of the integrals of $\log\sin t$ and $\log\cos t$ on $[0,\pi/4]$ is $-(\pi/2)\log 2$, and their difference is $-G$. Using $1-\cos\theta=2\sin^2(\theta/2)$ on $[0,\pi/2]$ gives $\log\mathfrak g(b_D)=-3\log2-8G/\pi$. This verifies the constant in (F12).

**Weights and oscillatory averaging.** Choose $a=a(n)\to0$ so slowly relative to the lower bound in (F5) that
$$
 na^2/(1+\log c+\log n)\longrightarrow\infty,\qquad a(1+\log c)\longrightarrow0 .
$$
This is possible since $(1+\log c)^2(1+\log c+\log n)=o(n)$. Use the masks of §§2–3 with this $a$. For the analytic weights $A_+,A_-$ use $L'$ in place of $L$, and the higher threshold for $A_+$ and the lower one for $A_-$. Then
$$
 \frac{B |A_+|^2}{w_e}\le 1+o(1),\qquad
 \frac{w_e |A_-|^2}{B}\le1+o(1)
 \tag{F14}
$$
uniformly on the circle. Indeed for $A_+$ the indicator being smoothed is contained in the outer region with a margin $4a$. Thus $\chi\le{\bf1}_{\rm outer}+O(a)$ and its mean is $2/3+O(a)$. For $A_-$ reverse this inclusion and inequality. Also $|A_\pm'|/|A_\pm|=O(L' \lceil a^{-2}\rceil)=o(n)$. The estimates with exponential errors in §§2–3 are now smaller than any fixed negative power of $nc$.

We use the following elementary approximation. For a continuous even $\pi$-periodic weight $f\ge0$ with integrable logarithm, and any $\epsilon>0$, there is a fixed polynomial $P$ in $e^{2i\theta}$ with real coefficients and constant 1 such that $\int f|P|^2d\omega\le\mathfrak g(f)+\epsilon$. First replace $f$ by $f+\delta$. Approximate its log uniformly by an even $\pi$-periodic trigonometric polynomial using Fejér convolution and uniform continuity. For the approximant $p_0+2\sum_{j\ge1}p_j\cos(2j\theta)$ use the Taylor truncation of $\exp(-\sum_{j\ge1}p_j e^{2ij\theta})$, whose squared modulus before truncation cancels all nonconstant terms of the approximated log weight. Truncation converges uniformly. Letting $\delta$ decrease to zero gives the claim by integrability of $\log f$.

For either sign, oscillatory squares of the form $(\Re\{e^{il\theta}Q A_\pm\})^2$ below may be replaced in their integrals by $|Q A_\pm|^2/2$ up to $o(1)$ after the indicated normalization, when $l=n$ or $n-1$. This also holds for imaginary parts and $A_\pm(-\theta)$. To see this for the lower bound take a fixed polynomial $Q$ divisible by $Q_0=(1-e^{2i\theta})^3(1+e^{2i\theta})$, and weight $B/(b_R w_e)$. For the upper bound take any fixed $Q$, and weight $b_D w_e/B$. The term to discard involves the integral at frequency $2l$ of the corresponding weight times $Q^2 A_\pm^2$. Both $Q^2/b_R$ in the first case and $b_D Q^2$ in the second are bounded and piecewise continuously differentiable with bounded one-sided derivatives. In fact $b_R=\cos^2\theta\,|\sin\theta|^5/(1+|\cos\theta|)^2$ and $b_D$ has power 3 instead of 5. The quotient has removable one-sided singularities by the zeros of $Q_0$. Now (F14) bounds those normalized integrands and their jumps by constants, and the derivative bound gives total variation $o(n)$ on the fixed finite set of arcs. Integrating by parts proves the assertion.

**Lower bound.** Use $R=D'$, and $Q=Q_0 P$ with $P$ chosen by the approximation above for $f=|Q_0|^2/b_R$. This continuous weight after removal of singularities has integrable logarithm and geometric mean $1/\mathfrak g(b_R)$, since $\int\log|Q_0|\,d\omega=0$. Thus
$$
 \int |Q|^2/b_R\,d\omega\le 1/\mathfrak g(b_R)+\epsilon .
$$
Let $l(\theta)=\Re\{e^{i(n-1)\theta}Q(\theta)A_+(\theta)\}$. As in §4, $\int l R(\cos\theta)\,d\omega=2\sqrt2\,n$. In this integral we can replace $R$ by $D_e'$ at cost $o(\|H\|_A/\sqrt B)$. Here are details of that replacement. By parity it suffices to control the integral of $l R(1-x)$ on $x=\cos\theta>1/2$. Replace the indicator by $M(x)$ from §2 over the whole circle. The resulting integral is negligible by (F8), (F10) and the present choice of $a$. On $1/2\le x\le1/2+3a$ the replacement error is at most $C\sqrt{a/B}\,\|H\|_A$ by Cauchy–Schwarz and (F4), since $W(1-x)$ is bounded below there and $|A_+|\le C/\sqrt B$ by the higher threshold. On the rest of $0\le x\le1$ the indicator discrepancy is exponentially small by the Gaussian tail and (F10). On $x<0$ use the real estimate after (F7). This proves the replacement.

Cauchy–Schwarz and the angular change of variables in (F13) now give
$$
 2\sqrt2\,n\le \frac{\|H\|_A}{\sqrt{\pi B}}
 \left[\left(\frac{1/\mathfrak g(b_R)+\epsilon}{2}+o(1)\right)^{1/2}+o(1)\right].
$$
Here we used the oscillatory averaging and (F14) on $l^2 B/(b_R w_e)$. Let $\epsilon\downarrow0$ after the limit. This gives the lower squared norm $16\pi n^2 B\mathfrak g(b_R)(1-o(1))$.

**Upper bound.** Choose a fixed $Q$ by the same approximation with $f=b_D$, giving $\int b_D|Q|^2\,d\omega\le\mathfrak g(b_D)+\epsilon$. Let $A$ be the truncation of $QA_-$ to frequencies through $n$, with negligible error in value and derivative by §3. Set
$$
 D_0(\cos\theta)=2\sqrt2\,\Re\{e^{in\theta} A(-\theta)\}.
$$
By the derivative bound, oscillatory averaging and (F14),
$$
 \int_{-1}^1 w_e(x) W(|x|)^2 |D_0'(x)|^2\,dx
 \le 4\pi n^2 B\,[\mathfrak g(b_D)+\epsilon+o(1)] .
$$
Indeed in angular coordinates the squared derivative has weight $\pi b_D w_e$, the $in$ term gives the displayed bound, and the term differentiating $A$ has norm $o(n\sqrt B)$. The other term with weight $2W w_e$ in (F13) costs $O(B)$ by (F14).

Take $D$ as in §5 with the correction $E_{<n}$ there multiplied by $\lambda$. Its leading coefficient and parity are unchanged. On $x\ge0$ equation (F11) now has $\sigma\lambda$ in the correction, with the error and weighted first derivative smaller than any fixed negative power of $nc$. On $0\le x\le1/2$ the correction itself is negligible as $M(x)$ and its derivative are exponentially small. On $x>1/2$ this gives
$$
 D_e(x)-D_0(x)=\sigma\lambda(M(x)-1)D_0(1-x)
       +\text{negligible error}.
$$
Here negligible includes the derivative after multiplication by $W$ as in (F11). For $x\ge1/2+3a$ the entire right side is negligible. In the transition interval of length $3a$, both $x$ and $1-x$ lie in the suppressed region for the lower threshold, so $|D_0(1-x)|\lesssim\sqrt{B/a_o}$ and $|D_0'(1-x)|\lesssim n\sqrt{B/a_o}$. Since $|M'|\lesssim\sqrt n$, the error norm in (F13) on that interval is $O(\sqrt a\, n\sqrt B)$. Parity handles negative $x$. Thus $D_e$ may be used in place of $D_0$ at norm cost $o(n\sqrt B)$. Taking $\epsilon\downarrow0$ completes the upper bound. Since $B=[(1+c)(1+2c)]^{1/3}$ and $\mathfrak g(b_D)=4\mathfrak g(b_R)$, this proves (F12).

