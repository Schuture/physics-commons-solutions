# Direct imaging at the zeros of the point intensity

**Proved.** We use the model and notation of [THEORY.md](THEORY.md). The sharper inequalities proved here in dimensions $d=1,2$ are
$$
 e^{-Cm}\max(\sigma,\Delta)\, a^{-2m}\ \le\ \eta_D n_D\
       \le\ e^{Cm}a^{-2m}.                                       \tag{C1}
$$
In particular neither the exact zeros of the sinc function nor the rings of the Airy pattern change the leading exponent. We use independent incident photons and a continuous detector on the full image plane. Loss here is position-independent.

## 1. Upper bound

For a position $X$, the characteristic function conditional on a point $x$ is
$$
 \mathbb E[e^{-it\cdot X}\mid x]=H(t)e^{-it\cdot x},
 \qquad H(t)=|B\cap(B+t)|/|B|.
$$
This follows from Plancherel by translating one copy of the pupil. $H(t)\ge 2^{-d}$ on the unit ball, by the inscribed ball of radius $1/2$ around $t/2$. Subtract from $e^{-it\cdot X}$ the known background expectation including its weight, and divide by $(1-\epsilon)H(t)\exp(-\sigma^2|t|^2/2)$. The resulting bounded function on $B$ has expectation $\int e_{\Delta u}(t)d\mu(u)$.

Use (5) of THEORY for **all** $|\alpha|\le m$. Its proof still applies at these degrees with the same Taylor order $2m$. Pair each vector with this function and take the real part. Per position the size is at most $e^{Cm}a^{-m}$ and the uniform bias per monomial is at most $e^{Cm}a^{m+1}$. Convert to all target polynomials by the coefficient bound there. Averaging over the same incident budget proves the upper bound as in THEORY §2, including the erasure rule.

## 2. Point amplitude estimates

Let $A(x)=\int_B e^{it\cdot x}\,d\lambda(t)=f(|x|)$, $\gamma=(d+1)/2$ and $h=|B|A^2/(2\pi)^d$. We need
$$
 |\partial_v^j A(x)|\le C^{j+1}(j+1)^2(1+|x|)^{-\gamma}
 \quad(|v|\le1,\ j\ge0).                                      \tag{C2}
$$
For $|x|\le 3$ bound the integral with inserted $(it\cdot v)^j$ directly. For large $r=|x|$ in 1D, one integration by parts bounds the endpoint and the derivative contributions by $C(j+1)/r$. In 2D rotate to $x=(r,0)$ and expand $(it\cdot v)^j$. The coefficient sum is at most $2^j$. Integration in the second variable leaves, up to constants of modulus at most 2 per term, integrals of $e^{irs}g(s)$ with $g(s)=s^p(1-s^2)^{(q+1)/2}$ for $p+q=j$ and $q$ even (the odd terms vanish). Write $b=1-|s|$. Through derivative $u=0,1,2$,
$$
 |g^{(u)}(s)|\le C(j+1)^2 b^{1/2-u},
$$
by the product rule and $b\le1-s^2\le 2b$. Integrate absolutely on the strips $b<1/r$, then twice by parts on the rest. The strips give $O((j+1)^2r^{-3/2})$, the boundary terms cost the same, and $r^{-2}\int_{b\ge1/r} b^{-3/2}ds=O(r^{-3/2})$. This proves (C2). The product rule gives
$$
 |\partial_v^m h(x)|\le C^{m+1}(1+|x|)^{-2\gamma} .               \tag{C3}
$$

We also need that the amplitude and its slope cannot both be small. The slice integral for $f$ is proportional to $\int_{-1}^1 e^{irs}(1-s^2)^{(d-1)/2}ds$. Integrating the derivative of $(1-s^2)^{(d+1)/2}$ gives $f''+(d+1) f'/r+f=0$ for $r>0$. For $g(r)=r^\gamma f(r)$ this means
$$
 g''+[1+\gamma(1-\gamma)/r^2]g=0.
$$
At $r=1$ the energy $E=g^2+(g')^2$ is positive since $f(1)\ge\cos(1)>0$. For $r\ge1$, $|E'|\le|\gamma(1-\gamma)|E/r^2$. Integration yields $0<c\le E\le C$ on this ray. It follows in particular that
$$
 f(r)^2+f'(r)^2\ge c(1+r)^{-2\gamma},\quad r\ge1 .                \tag{C4}
$$
For $r\le1$ the same bound follows from $f(r)\ge\cos(1)$.

## 3. Filling and integrating the rings

If displacements have density bounded below by $c S^{-d}$ on a ball of radius $c' S$ at zero, $0<S\le1/4$, then the corresponding position density satisfies
$$
 p(x)\ge c''(1+|x|)^{-2\gamma}
       \{(1+|x|)^{2\gamma}f(|x|)^2+S^2\}.                       \tag{C5}
$$
To prove it restrict to shifts uniform on a smaller ball of radius $b S$, $b$ a sufficiently small constant. For a uniform shift $Y$ there, the $L^2$ norm squared of the linear approximation $A(x)-Y\cdot\nabla A(x)$ equals $A(x)^2+(bS)^2|\nabla A(x)|^2/(d+2)$. By (C4) it controls $A(x)^2+(bS)^2(1+|x|)^{-2\gamma}$ up to constants. The rms remainder is at most $C(bS)^2(1+|x|)^{-\gamma}$ by (C2), so a fixed small $b$ proves (C5). For the negative image of THEORY §3 the signal density satisfies the hypothesis with $S=\max(\sigma,\Delta)$. When $\sigma\le\Delta$ convolve its uniform lower bound with the Gaussian restricted to radius $\Delta/2$ (a fixed positive mass). When $\sigma>\Delta$ every center contributes a Gaussian density at least $c\sigma^{-d}$ in the indicated ball. Nonnegative background and the signal fraction preserve (C5).

Let $p_\pm$ be the two position densities. Moment matching through $m-1$ in the signed object and Taylor's formula along $\Delta u$ give
$$
 |p_+(x)-p_-(x)|\le e^{Cm}a^m(1+|x|)^{-2\gamma}
$$
by (C3), since $(1+|x|)/(1+|x-y|)\le1+|y|$ and the Gaussian has uniformly bounded moments of order $2\gamma$. Already dropping the $f^2$ term of (C5) proves the lower bound of (2) in THEORY. To gain one power of $S$, integrate. On every unit interval of $[1,\infty)$,
$$
 \int\frac{dr}{g(r)^2+S^2}\le C/S.
$$
Indeed $|g'|$ is bounded below whenever $|g|\le c_1$ for a fixed small $c_1>0$, by the energy bound. On each such component use the monotone variable $g$. There are boundedly many components per interval, since each interior component traverses from $-c_1$ to $c_1$ or back with bounded speed. The complement costs a constant. The radial measure factor $r^{d-1}(1+r)^{-2\gamma}$ is summable over these intervals and the central ball is harmless. Therefore
$$
 \int (p_+-p_-)^2/p_-\le e^{Cm}a^{2m}/S .
$$
Under independent erasure this chi-squared divergence is multiplied by $\eta_D$. For independent observations one plus the divergence is raised to power $n$, by multiplying likelihood ratios. Total variation is at most half the square root of the resulting divergence by Cauchy–Schwarz. The testing argument of THEORY §3 proves (C1).
