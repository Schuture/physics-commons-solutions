# Polynomial sampling at all fillings for sufficiently weak squeezing

**Proved analytically on the side $\beta>1$, using the first integer certificate for the other side.** There is an **absolute** $s_0>0$ such that the full lossless threshold law has a polynomial classical sampler for every fixed $0<s=\sinh^2 r<s_0$ and **every** fixed $0<\alpha\le1$. The TV and Haar tolerances can be arbitrarily small positive constants. The degree and finite fallback size can depend on the parameters. We do not estimate the absolute constant or assert a common cost as parameters go to zero.

This is a joint extension to a corner of the phase diagram where there is no lower bound on the active fraction. In particular it includes the examples with positive maximal-spin exponent in [opposite.md](opposite.md), taking $c$ sufficiently small and then $u$ sufficiently small as in that file.

## 1. The correct simultaneous limit

Only $\beta>1$ remains by containment.md. Use [subspace.md](subspace.md). Put $c_0=\ell/u$, with $u=a/t$ as in recenter.md, $t=(1+u)^{-1}$, $X=1-z$, and $w=x/(x+\alpha)$. Then
\[
 \rho=u(1+(1+u)c_0),\quad x=u X,\quad
 w=\frac{X^2(1+u)^2/(1+x)^2-x/\rho}{1-x/\rho},\qquad
                  s=\frac{\rho w}{x(1-w)}.                      \tag{1}
\]
The formula for $w$ follows by (5) of recenter.md. Along any sequence in question with $s\to0$, $u,\ell\to0$ since $\rho\le s$. We claim also $c_0\to0$. If a subsequence has $c_0\to c\in(0,\infty)$, then with $Y$ unit exponential
\[
            X\to X_c=\mathbb E(1+cY)^{-1}>1/(1+c)
\]
by dominated convergence in $z=\mathbb E[T/((1+u)e^T-1)]$ with $T=\ell Y$, and strict Jensen. Thus $w$ has a positive limit by (1), contradicting $w\le s/(1+s)$. If $c_0\to\infty$, use the same integral and $(1+u)e^T-1\ge u+T$ to get $X\ge\mathbb E(1+c_0Y)^{-1}$. Hence $(\rho/u)X\to\infty$ by integrating for $Y$ between $1/c_0$ and $1$. But (1) gives
\[
             \frac{s}{1+s}=\frac{\rho w}{x(1-w)+\rho w}
\]
and already $s\ge(\rho/u)X-1$ since $w\ge X^2-x/\rho$. This too is impossible. Thus $u,c_0$ both tend to zero.

## 2. The quadratic and cubic gaps

We verify the sufficient inequality (1) of subspace.md in the full simultaneous limit $u,c_0\to0$ through physical points. All the following limits test a strict inequality of functions of fixed parameters, taken after the large-mode limit. Let $v=y/x\in[0,1]$. We use the upper bound (3) there and the number tilt $\delta=0$.

First
\[
        xF''(x)=-(1-w)/2+\frac{x(1-p)}{(p+x)(1+x)}
                           =-(1/4+o(1))c_0 ,\qquad
                 \frac{C_+-B_p}{x}=O(c_0^2).                   \tag{2}
\]
For the first assertion the Taylor expansion
\[
                   z=c_0-2(1+u)c_0^2+O(c_0^3)
\]
is uniform for small $u$. Indeed divide the exponential denominator by $u$ in $z$ and expand in $c_0$. The integrand $u c_0Y/((1+u)e^{u c_0Y}-1)$ has uniform Taylor remainder bounded by a constant times $c_0^3Y^3$ for $c_0Y\le1$, and the same remainder bound follows from boundedness and the Taylor polynomial otherwise. In (1) divide numerator and denominator of $w$ by $c_0$. The limiting denominator at $c_0=0$ is $2+u$. Thus one has an expansion through the term linear in $c_0$ with continuous coefficients at $u=0$ and uniform quadratic remainder. At $c_0=0$ the value is $u(3+u)/((1+u)(2+u))$, giving zero constant in $xF''(x)$ identically. At $u=0$ the limiting $w$ is $c_0/2+O(c_0^2)$ by the same expansion. The limiting second summand in $xF''(x)$ is $X_{c_0}/(1+c_0+X_{c_0})=1/2-c_0/2+O(c_0^2)$. This proves the first assertion.

For the second, at clicks the moments (7) of recenter.md obey
\[
               |n_i-(1+u)|+|b_i|\le C\, c_0Y .
\]
Use $1-R\ge u/(1+u)$ and $T=u c_0Y$ in that formula, with $1-e^{-T}\le T$. The conditional click density in $Y$ is bounded by $C(1+c_0Y)e^{-Y}$ since $(1-R)/u\le1+c_0Y$ and $p/u\to1$. Use the variance of $n_i$ given click and the conditional mean square of $b_i$, multiplying by $p/x$. This proves (2).

At any fixed exponential number base the moment bound in Section 3 of opposite.md is uniform once $u$ is small enough, at all field values, and for fixed $Y$ the clicked state tends to $|1\rangle\langle1|$ as $u,c_0\to0$. This follows by the same expansion as for (8) there, now with $W=c_0Y\to0$. Hence $G(0,\sigma)/x\to\log\cosh\sigma$ for each fixed $\sigma$, with convergence of any fixed derivative on bounded intervals. Use the preceding conditional density bound, uniform exponential moments at a larger fixed base and the lower bound one on the trace by Jensen and centering. In particular the third derivative at zero tends to zero, since the limit is even. Also $xF''(x t')$ tends with fixed derivatives near $t'=1$ to $-1/(2t')+1/(1+t')$. Its derivative at one is $1/4$.

We can therefore use the three bounds (6) of fixedplane.md uniformly in this simultaneous limit. To restate the key step, take $\sigma=2xv/C_+$. The upper bound in (1) of subspace.md divided by $x$ is at most
\[
 \left(\frac{x F''(x)}2+\frac{x}{B_p}-\frac{x}{C_+}\right)v^2
                         -(c_1-o(1))v^3+O(v^4)
\]
near zero for an absolute $c_1>0$. This is just Taylor of the lower-number tangent gap, the even flat rate, and the measurement log transform. The bounded fourth derivatives for the flat terms follow by $x/p\to1$, also from the formula below. The quadratic coefficient is strictly negative by (2), and the cubic loss gives a **uniform** interval $0<v\le v_0$ of strict negativity for sufficiently small positive $u,c_0$.

## 3. All other spins

For $v\in[v_0,1]$ use the limit with fixed $\sigma$ of the very same upper bound. With $f_0(w)=(1+w)\log(1+w)-w$, the lower-count term (3) of subspace.md divided by $x$ tends to
$-\tfrac12 f_0(-v)+2 f_0(-v/2)$. The flat term divided by $x$ tends to
$f_0(v)+f_0(-v)-2 f_0(v/2)-2 f_0(-v/2)$. For example
\[
   [D(b,x+xv)-D(b,x)-xv\,\partial_x D(b,x)]/x
           =\frac{f_0(w_b v)}{w_b}-f_0(v),\qquad w_b=x/(b+x).
\]
Use $w_\alpha,w_1\to0$, $w_p\to1/2$, with the formula continuous through both endpoints. Finally the infimum of $-v\sigma+\log\cosh\sigma$ is $-[f_0(v)+f_0(-v)]/2$. Adding gives
\[
                          \tfrac12 f_0(v)-2 f_0(v/2)<0,
\]
by the strict derivative comparison in Section 3 of fixedplane.md. At $v=1$ a sufficiently large finite $\sigma$ already gives strict negativity. Select a finite list of tilts by compactness. This proves (1) of subspace.md for all sufficiently small $u,c_0>0$, including points arbitrarily near the boundary $\beta=1$ without a uniform rate in size. By Section 1 it covers all $\beta>1$ for sufficiently small $s$. The algorithm there, transfer.md and growth.md complete the proof.

