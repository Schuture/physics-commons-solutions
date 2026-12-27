# 34. Faster spatial decay at each fixed frequency

**Proved.** In Sections 34–37 we strengthen (28.5) for a smooth version of **the same type of bulk law**. The result also concerns sources supported in a single cube, even with rough profiles. The law has the exact gap, continuous centered diffraction in the sense of absolute continuity, no sample periods and independent inputs in all spatial dimensions. The outgoing limit is taken at **fixed** contrast and frequency. The bound falls just short of exponential in distance. The positive leading terms (28.3)–(28.4), (28.6), (32B.1)–(32B.2) hold unchanged, with the constants of the new law.

Use
$$
 b(t)=\log(e^e+t)\,[\log\log(e^e+t)]^2,\qquad
 v(t)=b(t)/b(1),\qquad \Omega(t)=t/v(t),\qquad
 \Lambda(t)=\frac{t}{\log(e^e+t)[\log\log(e^e+t)]^4}.
$$
These functions are used at $t\ge0$. Here $b(t)$ has no relation to the half-separation variables. Let $Q_i$ denote the unit cube with lower corner $i\in\mathbb Z^d$, and use the same symbol for its indicator multiplier. Set
$$
            R(z)=(A(D)-z w)^{-1}
$$
in physical space with $D=-i\nabla$. For $E>0$ sufficiently small let $0\le\eta\le E/4$. Our result for spatial response is
$$
 \boxed{\displaystyle
 \begin{split}
  \| Q_j\,\mathbb E[U R(E+i\eta)V]\, Q_i\|_{2\to2}
        &\le C_E\exp[-c_E\Lambda(|i-j|)] ,
                      \qquad U,V\in\{1,I\},\\
  \|B_{E,n}(y)\|&\le C_E\exp[-c_E\Lambda(|y|)] .
 \end{split}}                                                  \tag{34.1}
$$
The first line at $\eta=0$ is the operator-norm limit **after averaging**, including in global $L^2$ norm. Here $I$ is the inclusion indicator. The second line is the actual transverse sheet of (28.5), uniformly in direction $n$. For instance each bound is stronger at infinity than $C_E\exp(-c_E |y|^\alpha)$ for any fixed $0<\alpha<1$ in the corresponding distance variable. It gives no strictly positive lower bound on a *fixed-frequency exponential rate* for this bulk law. Mean **power** in the bulk is not bounded by (34.1). For comparison, the random stacks in Sections 5–7E have exponential bounds including on power.

## 34.1 Derivative weights

We give details of the regularity used below. Put $M_0=1$, $M_j=\prod_{i=1}^j v(i)$ for integers $j\ge1$. Call the bounds
$$
                 \|D^j F\|\le C^{j+1} j!\, M_j               \tag{34.2}
$$
the derivative bounds of this section. We use Fréchet derivatives with the norm as multilinear maps, uniformly over the indicated real parameters. Constants in (34.2) may depend on final fixed geometrical parameters. The following facts will be used.

* $\Omega$ is increasing and subadditive. In fact $t b'(t)/b(t)<1$. With $s=\log(e^e+t)\ge e$ this ratio is $(1-e^{e-s})(1+2/\log s)/s$, less than one for $s\ge3$ and also for $s\in[e,3]$ using $1-e^{e-s}\le3-e$. Subadditivity follows from decrease of $\Omega(t)/t$. Also $v(j)/v(i)\le j/i$ for $j\ge i>0$. Hence
$$
 M_m M_n\le M_{m+n}\le 2^{m+n} M_m M_n,\qquad
 (v(m)/e)^m\le M_m\le v(m)^m\quad(m\ge1).
$$
For the second lower bound use $m!\ge (m/e)^m$, by integral comparison of logs. When $n_1,\ldots,n_k\ge1$ sum to $m$, then $M_k\prod_j M_{n_j}\le M_m$. For fixed sum the product is largest at $(m-k+1,1,\ldots,1)$ by the increasing ratios, and $M_1=1$.
* Products, compositions, differentiation a fixed number of times, and uniformly bounded inversion in a Banach algebra preserve (34.2). Here and below this requires common bounds on the sets in use. To see the composition estimate, majorize each Taylor coefficient of order $j$ by its derivative norm divided by $j!M_j$. In the chain rule for order $m$ the majorant is bounded by the coefficient in the ordinary composition of the majorant series, using the inner series with constant term removed. Indeed for an ordered partition of $m$ directional derivatives into $k$ nonempty groups of sizes $n_i$, use $m!/\prod n_i!$ choices, divide by $k!$ for ordering, and apply the last product inequality. This proof does not require actual convergence of the Taylor series of $F$. The majorizing series have a positive radius. The product rule is even simpler. The geometric series for the inverse gives the inversion assertion, and differentiation uses the upper bound for $M_{m+n}$. The same reasoning applies to maps of Banach spaces, including the sup norm on sequences.
* A uniformly contracting equation $y=F(x,y)$ with (34.2) has a solution with those bounds if the values are uniformly bounded and the estimates hold on the range with a neighborhood. Existence of all derivatives follows by differentiation of the contraction, solving by $(1-D_y F)^{-1}$ at each order. One can verify the first derivative by subtracting equations and using the first Taylor remainder, and then differentiate the first derivative equation. For the quantitative assertion let the inverse norm be $\le B$ and the coefficient majorants of $F$ be $\le C^{j+1}$. The positive-order majorants for $y$ are dominated coefficientwise by the solution
$$
             Y=B C^2 t+B\sum_{j\ge2} C^{j+1}(t+Y)^j.
$$
This follows in increasing order as the term $D_y F$ has already been removed. Iteration starting at zero gives a finite sum of the series at small $t>0$ by the scalar contraction there, proving the claimed exponential coefficient bound.

## 34.2 Bumps and the law

A real density with (34.2), supported on an arbitrarily small interval, may be made explicitly by convolving centered uniform probabilities on intervals of half widths
$$
             w_i=\frac{c}{i\,v(i)},\quad i=1,2,\ldots
$$
with $c>0$ scaled as desired. The series of half widths converges by the integral test for $1/(x\log x(\log\log x)^2)$. The density is even and positive on the interior of the support. Indeed finite convolutions have this positivity in the interior, and one can take the remaining support arbitrarily small. For the $j$th derivative differentiate the first $j$ kernels once as measures, giving a bound $\prod_{i\le j} w_i^{-1}$ on total variation, and use the next two for a continuous density bounded by $1/(2w_{j+1})$. Convolving with the remaining probability proves (34.2), absorbing the last factor into the exponential. We use compact smooth cutoffs of this class as well. For a transition from one to zero use the integral of such a density. Multidimensional radial cutoffs constant on a neighborhood of the origin follow by composition with the squared radius. This prescribes $X$ and the transition of $A_b$ of Section 29.1. One can interpolate the squared radius to a constant by such a cutoff on the indicated annulus, preserving the required lower bound. For Section 14's spectral projection the original $\chi_K$ suffices.

Use the following changes in Section 28.

1. Use products of these small bump densities for the jitter $\zeta$ of Section 14.1 and the interval $[-1,1]$ version for each $\xi_j$ in (28.8).
2. Replace each $U$ in (28.8) by the sum of a variable of the original law $g$ there, an independent uniform on $[-1/8,1/8]$ and an independent bump variable of half width $1/100$, rescaled together to variance $1/163$. The scaling factor is at most $(1+163/(3\cdot64))^{-1/2}$, so the support is strictly inside $[-1,1]$. This gives a symmetric density with (34.2) by the last convolution. The finite ratios used in (30.6) still have bounded second moments. Before rescaling, a derivative-to-density ratio on the positive-density set is the conditional expectation of the corresponding ratio for the first summand given the sum, by differentiating its density in the convolution. Apply Cauchy–Schwarz there. The derivatives vanish off the support and a constant rescaling is harmless.
3. Use the same induction (31.5)–(31.6) with the modified laws, enlarging the radii for $l\ge l_0$ to be at least
$$
                       \lceil\exp(\exp(\exp(l)))\rceil.          \tag{34.3}
$$
Take the maximum with (31.6). They retain the geometric growth and all required lower bounds. In particular this specifies a single law with no dependence on the size of the experiment.

The intensity adjustment still uses (14.11), with the stronger regularity verified next. Section 28.3 applies because all its finite-order bounds apply to the new densities. In Sections 28–33 the iid variables $\xi_j$ only require bounded support, independence, and densities for distinguishing lengths. The priority marks are unchanged. The normal approximation only uses the variance, independence of the common variables at different levels, and bounded third moments. Thus all those conclusions apply with the same formulas.

**Numerical.** [The decay tests](../data/check_decay.txt) check the weight inequalities, bump support and moment scaling in finite cases. The upper series bound there uses the first two summands and the integral starting at three, with ample slack.
