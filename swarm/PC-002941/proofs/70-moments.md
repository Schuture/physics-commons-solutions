# 70. The finite-length power distribution

**Proved.** Under the hypotheses and on the length scale of (59.4), an explicit extension gives all the moments of transmitted power. Write $P_n=|t_n|^2$ in this section. For any positive integer $m$ use
$$
       \rho_m(u)=\rho(u)
               \prod_{j=1}^{m-1}\frac{(2j-1)^2+u^2}{4j^2},
                  \qquad \int_{\mathbb R}\rho_m=1 .
                                                               \tag{70.1}
$$
Then
$$
 \boxed{\displaystyle
     \mathbb E P_n^m=
          \int_{\mathbb R}\rho_m(u)e^{-(1+u^2)L_*/2}
             \sum_{j\in\mathbb Z}|z_j(u)|^2
                       e^{-2j^2(L_*+D_*)}e^{2ij\Theta}\,du
                         +o(1) .}                             \tag{70.2}
$$
In particular along any subsequence with $(L_*,D_*,\Theta\bmod\pi,\mu)$ converging, the whole power distribution converges weakly to a probability law on $[0,1]$ determined by (70.2). Indeed compactness gives a subsequential law and polynomials are uniformly dense on that interval, e.g. by the Bernstein polynomial approximation using the binomial variance bound. For the matched one-channel problem compare Izrailev, Krokhin and Makarov, [equations (2.53)–(2.56)](https://arxiv.org/pdf/1110.1762). Formula (70.2) includes the port mismatch and the two-sided correlations of our media.

Here is a verification that applies before averaging over the sample. Set $x=\log\|T\|$ for the transfer between unit leads. Write
$$
       J_s(x)=\int_0^{2\pi} f(\cosh 2x+\sinh 2x\cos t)
                       \frac{dt}{2\pi},\qquad f(y)=y^{-s/2},
$$
the singular-coordinate angular integral in (56.6). For $x>0$ use $\mathcal L=\partial_x^2+2\coth(2x)\partial_x$. Direct differentiation at $y=\cosh 2x+\sinh 2x\cos t$ gives
$$
    \mathcal L f(y)=4y^2 f''(y)+8y f'(y)
             +\frac{4}{\sinh 2x}\partial_t\{\sin t\, f'(y)\}.
$$
Hence $\mathcal L J_{1-iu}=-(1+u^2)J_{1-iu}$. For the power $P(x)=\operatorname{sech}^2 x$ the same operator gives
$$
            \mathcal L P^m=4m(m-1)P^m-4m^2 P^{m+1}.
$$
Start from (59.7). Induction now gives
$P^m=\int\rho_m(u)J_{1-iu}(x)\,du$. Differentiation under the integral is justified on compact subintervals of $x>0$ by the exponential tail of $\rho$ and at most polynomial growth of each fixed derivative in $u$. Continuity extends the identity to $x=0$, giving the normalization in (70.1). Applying Sections 59.3–60 to this identity proves (70.2) by the same unitarity bound as for the first moment.

**Numerical.** [check_limits.py](../scripts/check_limits.py) tests the deterministic identity through $m=6$, including the normalization at $x=0$, and several mismatched port integrals. [recombine.py](../scripts/recombine.py) tests the first four power moments of very long finite stack approximations using independent batches. See [NUMERICS.md](../NUMERICS.md) for sampling, truncation and the interpretation of the differences.

## Matched leads in the attenuation-length limit

**Proved.** Let $L_*\to L>0$, $\mu=1$. A useful way to evaluate the limiting distribution is directly in log amplitude. With $w=e^{2x}-1$ and $x\ge0$,
$$
  \lim\mathbb P\{-\log|t_n|> x\}
   =\sqrt{\frac{2}{\pi L}} e^{-L/2}
         \int_0^\infty
          \exp\left(-\frac{\operatorname{arsinh}^2\sqrt{w+s^2}}{2L}\right)\,ds .
                                                               \tag{70.3}
$$

Indeed the matched product has, by (69.4), limiting log stretch $Y$ on a uniform angle of distribution $\mathcal N(L,L)$. Here for stacks the adapted change of basis in (69.4) costs $1+o(1)$ at each end in the integrated moments by Section 7.1 and the endpoint bounds of Section 59.3. Exponential moments in a neighborhood of the origin determine a law, by analyticity in a vertical strip and Fourier inversion after Gaussian smoothing. Their uniform bounds give tightness and uniform integrability on a smaller strip. The log norms are tight by (69.6), also through any bounded multiple of $m$ by Hölder and submultiplicativity. Thus along a subsequence we can use the limiting distribution of the log norm $R\ge0$ in (56.7), since angular averages of bounded continuous tests are continuous in $R$. An atom at $R=0$ would give an atom in $Y$, which has none. Set $Z=\sinh^2 R$. The left side of (70.3) asks for the tail of $Z$ since $|t|=1/\cosh R$.

In (56.7) the denominator equals $2e^{-R}\sqrt{Z-\sinh^2 y}$. Thus for Lebesgue-a.e. $u>0$, using $u=\sinh^2 y$ and the density of $Y$ times $e^{-y}$,
$$
    \mathbb E\!\left[\frac{\mathbf1_{Z>u}}{\sqrt{Z-u}}\right]
      = \frac{\pi}{\sqrt{2\pi L}}\exp\!\left(-\frac L2
                     -\frac{\operatorname{arsinh}^2\sqrt u}{2L}\right).
$$
The integrand on the left is understood to be zero for $Z\le u$. Integrate against $du/(\pi\sqrt{u-w})$ from $w$ to infinity. By the elementary beta integral and nonnegativity the result on the left is $\mathbb P(Z>w)$. Put $u=w+s^2$ on the right to get (70.3), continuous in $w\ge0$ by domination by the $w=0$ integrand. This identifies every subsequential limit and justifies the convergence of probabilities. For instance $\mathbb E[-\log|t_n|]\to L$ also follows from the identity $\int\log\|T v(t)\|\,dt/\pi=\log\cosh R$ for log norm $R$, by the vanishing circular mean of $\log|1+e^{2it}\tanh R|$, and (69.4).

**Numerical.** [check_cdf.py](../scripts/check_cdf.py) tests (70.3) against the power and log means and checks its quadrature at two resolutions. See [output](../data/check_cdf.txt).
