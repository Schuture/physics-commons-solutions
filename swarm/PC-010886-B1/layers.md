# A plane sum, its spectral atom and two correlation lengths

**Proved.** This argument uses (F4) of [finite.md](finite.md). It works on the disordered side and requires no assumption on critical scaling. In dimension three write
\[
 \begin{split}
 H(n)&=\sum_{u\in\mathbb Z^2}G_\beta(n,u),\qquad
 \chi=\sum_{n\in\mathbb Z}H(n),\\
 \xi^{-1}&=\lim_{n\to\infty}-n^{-1}\log G_\beta(n e_1),\qquad
 \xi_2^2=\frac1{6\chi}\sum_x |x|^2 G_\beta(x).
 \end{split}
\]
Here $0<\beta<\beta_c$ and $|x|$ is Euclidean. Exponential decay and finite susceptibility follow from [Duminil-Copin and Tassion, Theorem 2.1, parts 2–3](https://arxiv.org/pdf/1502.03050). Griffiths' product inequality gives existence of the mass by subadditivity and $G_\beta(n e_1)\le a^n$ where $a=\exp(-1/\xi)\in(0,1)$. The axial lower bound $G_\beta(n e_1)\ge G_\beta(e_1)^n$ gives positivity of $a$. By axial comparison,
\[
 G_\beta(n e_1)\le H(n)\le
 \sum_{u\in\mathbb Z^2} a^{\max(n,\|u\|_\infty)}
 \le C_\beta (n+1)^2a^n\quad(n\ge0).
\]
In particular $H(n)^{1/n}\to a$.

## The plane inequality

For nonnegative integers $n,m$,
\[
 H(n)H(m)\le H(0)H(n+m)\le 2H(n)H(m). \tag{W1}
\]
By reflection positivity there is a probability measure $\mu$ on $[0,1]$ with $H(n)/H(0)=\int q^n\,d\mu(q)$. In fact use the axial positive contraction in [profiles.md, P2](profiles.md) with the square sum of spins on one plane as vector. Normalize this vector to unit norm and let the square grow. The moment of order $n$ is the ratio of two sums over pairs of sites of that square. Divide both sums by the square's cardinality. The fraction of overlapping sites at each fixed transverse offset tends to one, so summability gives the stated moments along any weakly convergent subsequence. The first inequality follows by positive association of $q^n$ and $q^m$ in one variable.

For the second take $n,m>0$ and write $V_{j,L}$ for the sum on $\{j\}\times[-L,L]^2$, with $A_L=(2L+1)^2$. Take $U=xV_{-n,L}+yV_{m,L}$ with $x,y>0$. Deleting the plane $j=0$ disconnects the terms. By (F4) the squared prediction from that plane bounds from above the loss of variance, hence also $2xy\,G_\beta(V_{-n,L},V_{m,L})$. For this assertion first work in finite boxes with their entire central section deleted.

Here is the required upper bound on prediction, so that no spatial uniformity of an optimal predictor is presupposed. Split the plane at transverse radius $\lfloor(1+\epsilon)L\rfloor$ with $0<\epsilon<1$. For fixed $L$ on the inner part take free exhaustion, using positivity of the Gram matrix as in P1. The row against $U$ is at most $xH(n)+yH(m)$. Every probability vector $\lambda$ there has
\[
  G_\beta(\lambda,\lambda)\ \ge\
  \frac{(H(0)-o(1))^2}{A_{\lceil(1+2\epsilon)L\rceil} H(0)}
\]
as $L\to\infty$, by pairing with $V_{0,\lceil(1+2\epsilon)L\rceil}$ and using summability. On the rest, split into singletons. Their total squared prediction is $o(A_L)$ uniformly in the exhausting box, by the full-lattice exponential bound at transverse distance at least $\epsilon L$. Indeed, at radius $L+s$ each of the $O(L+s)$ singleton rows is bounded by $C_\beta(x+y)A_L e^{-c_\beta s}$. Use subadditivity of squared prediction on a cover as proved after (F4). Divide by $A_L$, send $L\to\infty$ and then $\epsilon\downarrow0$. This yields
\[
  2xy\, H(n+m) H(0)\le (xH(n)+yH(m))^2 .
\]
Equalize the two summands to get (W1).

## Consequences

The spectral support has supremum $a$ by the root limit. The upper inequality in (W1) iterated on multiples of $n$ gives
\[
 \frac12 a^n \le H(n)/H(0)\le a^n.
 \tag{W2}
\]
In particular $\mu(\{a\})\ge1/2$ by dominated convergence. This compares susceptibility with mass and the central plane with no factor logarithmic in the length,
\[
 \tfrac12\frac{1+a}{1-a}\le \chi/H(0)\le \frac{1+a}{1-a},\qquad
 \sum_{x\in Q_r}G_\beta(x)\le (2\lfloor r\rfloor+1)H(0).
 \tag{W3}
\]
Also, by symmetry $\xi_2^2=\sum_{n\in\mathbb Z}n^2 H(n)/(2\chi)$. Put $h(q)=(1+q)/(1-q)$ and $z=h(q)/h(a)$. Summing the geometric series and its moments gives
\[
 \frac{1+4\xi_2^2}{h(a)^2}=\frac{\int z^3\,d\mu}{\int z\,d\mu}
 \ \in\ [3/4,1]. \tag{W4}
\]
Indeed $4z^3-3z+1=(2z-1)^2(z+1)\ge0$, whereas $4z^3-3z=1$ at the atom of mass at least $1/2$. The upper bound uses $0\le z\le1$. Consequently as $\xi\to\infty$ the ratio $\xi_2/\xi$ has liminf at least $\sqrt{3}/2$ and limsup at most one. In particular either logarithmic exponent implies the other with the same value.

**Numerical.** [Cylindrical transfer matrices](tests/layers.py) give [these results](tests/layers.txt) for finite transverse sections. The associated spectral optimization is also checked with rational arithmetic on a small grid. The proof above does not use an approximation to a critical coupling.

