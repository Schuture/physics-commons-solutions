# Static sign certificate for the fixed-weight model

This is a self-contained proof of the restricted impossibility statement. It requires no greybody computation. The sign argument for the Schwarzschild gravitational quadrupole appears in [Vidal, Dantas, Sturani & Menezes, arXiv:2410.23384](https://arxiv.org/abs/2410.23384), Sec. 4, Eq. (4.7) / (52) and the following paragraph.

## Hypotheses

Fix a diagonal mode and integer spin. Set $x=(\mu^2-M^2)/(2M)$ and $b=M/2>0$. Take real locally integrable weights $S,U$, independent of $z$, extended by zero on $x<-b$. The entire reduced model is
$$
 Q(z)=\int_{-b}^{\infty}\left(\frac{S(x)}{x-z}+\frac{U(x)}{x+z}\right)dx,\qquad \operatorname{Im}z>0.
$$
There is no extra polynomial or other independent real contribution. Use a cutoff if necessary. Put $P(x)=S(x)+U(x)$ and $F(x)=P(x)-P(-x)$ for $x>0$. The two sufficient cases are

1. $S,U\ge0$ on $x>0$, both zero on $x<0$, with nonzero absorption on a positive-measure set.
2. Allow lower masses, assume $F\ge0$ almost everywhere on $(0,b)$ with strict positivity on a positive-measure subset, and $P\ge0$ on $(b,\infty)$.

The conclusion in either case is that the unsubtracted conservative static coefficient cannot equal zero.

## Finite cutoffs and limits

Take $0<r<b<L$. In the integral over $[-b,-r]\cup[r,L]$, set $z=0$ and change variables $x\mapsto-x$ in the negative interval. The cutoff static coefficient is exactly
$$
 C(r,L)=\int_r^b\frac{P(x)-P(-x)}x\,dx+\int_b^L\frac{P(x)}x\,dx
       =\int_r^L \frac{F(x)}x\,dx .
$$
In case 1, $F=P\ge0$. In case 2, $F\ge0$ by assumption on the overlap and $F=P\ge0$ above $b$. In each case $F>0$ on a set of positive measure, so some finite $0<a<d$ satisfy $J=\int_a^d F(x)\,dx>0$ (use the countable cover by $[1/n,n]$). For all $r<a$ and $L>d$,
$$
                         C(r,L)\ge J/d>0.
$$
The cutoff integrals increase as the interval expands. Thus their joint limit is in $(0,\infty]$, with the same lower bound for arbitrarily heavy states. For the common threshold form $S(x)=c_s x+o(x)$ with $c_s>0$ in case 1, integrating $S(x)/x\ge c_s/2$ on $(0,x_0)$ gives $C\ge c_s x_0/2$ for small enough $x_0$.

Equivalently $\operatorname{Re}Q(i\sigma)$ pairs to $\int_0^\infty F(x)x/(x^2+\sigma^2)\,dx$. The kernel increases to $1/x$ as $\sigma\downarrow0$. Monotone convergence gives the same extended real number. A UV divergence may already occur at finite $\sigma$ and can be treated with the same cutoff. No subtraction is made in taking these limits.

To check the boundary PV interpretation, let $f(y)=S(y)-U(-y)$ have analytic branches at zero and assume an absolutely convergent tail. Then $F(x)=f(x)-f(-x)$. A finite moment under these hypotheses requires $f(0^+)=f(0^-)=A$. Write $f(y)=A+y\,g_\pm(y)$ on a symmetric interval $|y|<\delta$. The real PV of the constant is $A\log((\delta-\omega)/(\delta+\omega))$, which tends to zero. The rest is $\int_{-\delta}^{\delta}g(y)\,dy+\omega\,\operatorname{PV}\int_{-\delta}^\delta g(y)/(y-\omega)\,dy$. The last term tends to zero since subtracting the two branch values at the pole leaves bounded divided differences and at most a logarithm. The outer integral tends to its static value by dominated convergence. If instead $f(0^+)-f(0^-)>0$, its contribution $-[f]\log(\omega/\delta)$ diverges positively.

## How to check the sign in case 2

Write $S=S_m,\ U=U_m$ and impose $U_m=S_{-m}$. Then
$$
 F_m(x)=f_m(x)+f_{-m}(x),\qquad f_m(x)=S_m(x)-U_m(-x).
$$
For a degenerate Schwarzschild pair or $m=0$ this is twice the net spectrum. For either sign of Kerr $m\ne0$ the sign of just one member does not suffice. Even with individually nonnegative transition weights, leading low-frequency data alone do not ensure case 2. The emission example in Sec. 3.3 of [the solution](solution.md) has $F<0$ near $x=0.25$. No claim about the sign for an unsampled Kerr pair, a general frequency-dependent numerator or an independent real term follows from the certificate.
