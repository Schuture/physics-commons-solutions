# The disordered Ornstein–Zernike equivalent uniformly in direction

**Proved.** In the nearest-neighbour model in three dimensions, with $H(0),\xi,\rho_\beta,h_*$ as in [axial.md](axial.md), we have
\[
           \boxed{\displaystyle
       G_\beta(x)\sim
        \frac{h_* H(0)}{2\pi \xi\,|x|}
                         e^{-\rho_\beta(x)} }
  \qquad\left(\beta\uparrow\beta_c,\ \ |x|/\xi\to\infty\right).          \tag{O8}
\]
Here $|x|$ is Euclidean and there is **no** restriction on direction, or on how quickly $|x|/\xi$ diverges. In particular for large fixed $t^{-1}$, $t=\beta_c-\beta>0$, and Euclidean unit vector $e$, the limit
\[
   A_\beta(e)=\lim_{j\to\infty}|\lfloor j e\rfloor|\,
             e^{\rho_\beta(\lfloor j e\rfloor)}
             G_\beta(\lfloor j e\rfloor)
\]
exists. It is asymptotic to $h_* H(0)/(2\pi\xi)$ uniformly in $e$ as $t\downarrow0$. This gives regular variation with index $\eta\nu$ uniformly in direction. Also $\xi\rho_\beta(e)$ approaches 1 with all its fixed-order angular derivatives, in the sense of convergence to the constant function 1 in $C^\infty(S^2)$.

[Campanino, Ioffe and Velenik, Theorems A and B](https://arxiv.org/pdf/math/0111274) give the precise fixed-temperature benchmark. Compare the limiting field assertion [Goel, Theorem 1.1(c)](https://hexagonmath.org/pdf/2612.07015v1). For (O8) the errors must be controlled on the lattice uniformly as the temperature varies. The proof starts with the [renewal equation at real tilts](tilt.md). Throughout, $\lambda$ denotes a real two-dimensional tilt, $|\lambda|\le9/10$, and momenta and tilts are in units of $1/\xi$ unless $\theta$ is used for units of $1/R$.

## O4. A pole for every tilt

For each integer $n\ge0$ put
\[
  \mathcal H_n(\lambda+\mathrm i p)
      =\frac{1}{H(0)}\sum_{u\in\mathbb Z^2}
                       G(n,u)e^{(\lambda+\mathrm i p)\cdot u/\xi} .
\]
We will use functions $\psi_\beta,h_\beta^{\rm t}$ holomorphic and uniformly bounded in a complex neighbourhood of the closed real disk $|\lambda|\le 7/8$. On the real disk $\psi_\beta$ is the function defined before (O1). We will prove for some $\epsilon,c>0$, uniformly for $|\lambda|\le 7/8$, $|p|\le\epsilon$,
\[
  e^{n\psi_\beta(\lambda)/\xi}\mathcal H_n(\lambda+\mathrm i p)
   = h_\beta^{\rm t}(\lambda+\mathrm i p)
       \exp\!\left(-\frac n\xi
         [\psi_\beta(\lambda+\mathrm i p)-\psi_\beta(\lambda)]\right)
           +O(e^{-cn/\xi}).                                         \tag{O9}
\]
For the other real momenta in the fundamental square, the left side is $O(e^{-cn/\xi})$. These assertions include all large separations. The constants may be enlarged to cover smaller $n$.

First use the construction with **fixed** $d=L$ in O3, with sufficiently small $\delta$ and then sufficiently large $L$. With $X=X^{\lambda,a}$, apply V8 and V9 of [pole.md](pole.md) through (V20). These steps require only the positive upper and lower mass bounds, the renewal equation and its signed kernel estimates. A Cesàro limit using $a=0$ suffices for the operator norm since all $a$ use the same kernel. All bounds are uniform in $\lambda,a$. Consequently $a_o X_o(z,\theta)$ has a meromorphic continuation to a disk $|z-1|<\zeta$ with $\zeta>0$ uniform, for $|\theta|$ sufficiently small complex, with at most the single simple pole at $z=z_\lambda(\theta)$, $z_\lambda(0)=1$. In particular $z_\lambda$ is independent of $a$. Write the polar part $b_{\lambda,a}(\theta)/(1-z/z_\lambda(\theta))$. The residue functions and the regular part are uniformly bounded in a smaller disk, which we take as the disk of radius $\zeta$. At $\theta=0$ the coefficients of the scalar series are bounded above and bounded away from zero for $j\ge N$ by (O2). Multiplication by $1-z$ and the real limit from below give $c\le b_{\lambda,a}(0)\le C$. Thus the pole is present uniformly for small momentum.

### The rest of the generating circle

No positive spectral representation at real nonzero tilt is being used. Instead take the **averaged** construction in O3 with a new $L$ as large as necessary. Its normalized operators satisfy (V18). For $|z|\le1$, $|z-1|\ge\zeta/2$ and $|\theta|\le\epsilon_0$ real we claim
\[
                         |B(z,\theta) f|\le
                          \tfrac14 B(1,0)|f|.                          \tag{O10}
\]
Choose $\epsilon_0$ small depending on $\zeta$, within the initial momentum neighbourhood. In (O7) replace $v_d/R$ by $d w_\lambda$ at a cost $\le C|\theta|/R$ in the normalized scalar multiplier. Since $|w_\lambda|\le C$, the geometric ratio $z e^{\mathrm i\theta\cdot w_\lambda}$ has distance at least $\zeta/4$ from one for small $\epsilon_0$. Thus the absolute value of the average is at most $8/((L+1)\zeta)+ C\epsilon_0/R$. Choose $L$ large and then $\beta$ sufficiently close to criticality. This proves (O10). For $\epsilon_0\le|\theta|$ in the fundamental square $[-\pi R,\pi R]^2$ use the uniform translation factor $S_L$ in (O7) as in V10, increasing the second $L$ again if needed. Then (O10) holds everywhere in $|z|\le1$ for those frequencies.

By (V18) this bounds the full operator by a strict contraction in the weighted norm. By (V9) one may enlarge the disk $|z|\le1$ by a sufficiently small constant in radius on the specified regions, using $|z-1|\ge 2\zeta/3$ in the first. Indeed compare to the radial projection onto the unit disk, using the uniform derivative bound for the operators on a slightly larger disk. Thus we have a bounded analytic continuation there by $(I-P)^{-1}E$. The two constructions agree on their overlap for the scalar generating function by equality with its power series. More explicitly each cap where the continuations overlap is connected back to points with $|z|<1$ in the overlap, after taking the enlargement sufficiently small. This can be seen on circles centred at 1, moving toward the left along the circle until $|z|<1$. On the overlap the one possible pole is absent, since we take $|z_\lambda(\theta)-1|<\zeta/4$ for small frequencies.

For real $|\theta|\le\epsilon_0$ subtract the polar part. The result is bounded and analytic on a disk $|z|<1+c_0$ of uniform radius larger than one. The bound outside the first cap uses separation from the pole. Cauchy's formula gives, with $n=jR+a$,
\[
  e^{n\psi_\beta(\lambda)/\xi}
          \mathcal H_n(\lambda+\mathrm i\theta\xi/R)
        = b_{\lambda,a}(\theta) z_\lambda(\theta)^{-j}
                                  +O(e^{-c j}).                       \tag{O11}
\]
For larger $\theta$ in the fundamental square we have only the exponentially small term. The argument also works with any smaller **fixed** positive threshold replacing $\epsilon_0$, using a sufficiently large new $L$ for the averaged construction. This last flexibility will be useful after shrinking the complex neighbourhood. We have obtained the estimate without a periodic dependence of the exponent on $j$. The prefactor still needs attention because of the offset $a$.

### Holomorphic identification and removal of the offset

For $\theta$ complex in a sufficiently small ball about zero, (O11) still holds, with a reduced exponential constant. Here are details justifying that assertion independently of a gluing claim in complex momentum. On the first disk the analytic formula for the regular part after subtracting the pole has a uniform bound also for small complex $\theta$. On the rest of the generating circle the second contraction argument persists for such complex $\theta$ by (V9). For fixed complex $\theta$ the original series converges on a disk of radius at least $\exp(-C|\operatorname{Im}\theta|)$ by (V1) in O3. Take the momentum ball sufficiently small compared to $\zeta$ so that overlap arcs can be continued back to that disk, as above. The two formulas agree there by the absolutely converging series and the inverse formulas. To see that no intervening singularity in the first formula is an obstacle, use meromorphic continuation from its intersection with that disk, where the formula holds whenever the scalar denominator is nonzero. The inverse of $I-A$ used there also exists for small complex $\theta$ by (V18). This proves the claimed coefficient estimate by Cauchy's formula.

For real $\lambda'$ sufficiently near $\lambda$, substitute $\theta=-\mathrm i(\lambda'-\lambda)R/\xi$. The pole location is positive real by conjugation and the residue coefficient is positive. Shrink the ball so that the exponential main term dominates the error. Taking the rate using (O2) now gives exactly
\[
 \psi_\beta(\lambda')=\psi_\beta(\lambda)+\frac{\xi}{R}
                           \log z_\lambda(\theta),\qquad
 \lim_{j\to\infty} e^{n\psi_\beta(\lambda')/\xi}
       \mathcal H_n(\lambda')
    =b_{\lambda,a}(\theta)
            e^{a(\psi_\beta(\lambda')-\psi_\beta(\lambda))/\xi} .      \tag{O12}
\]
The branch of log is near one. These formulas give uniformly bounded analytic extensions on balls with fixed radius. On real overlaps they agree by their definitions. They consequently agree on the complex overlaps by the identity theorem (the real-centred balls have real open overlap whenever they intersect). Denote the second function temporarily by $h_{\beta,a}^{\rm t}$.

Near $\lambda=0$, at imaginary arguments $\mathrm i p$ for real $p$ small, the first function equals $1+d_\beta(p)$ of (V16) and the second equals $h_\beta(p)$ there. Indeed compare the two exponential expansions (V16) and (O11) with $\lambda=0$, for each fixed $a$. The normalized ratios on increasing $j$ identify the pole because the leading terms are nonzero and decay more slowly than the errors for sufficiently small momentum. Taking out the common exponential then gives the second assertion with the offset factor in (O12). In particular **every** $h_{\beta,a}^{\rm t}$ agrees there. Holomorphic uniqueness first in this ball, then throughout the disk, removes $a$ and gives the single function $h_\beta^{\rm t}$. This proves (O9), after shrinking $\epsilon$ if necessary, and the bound for the other frequencies follows from the final flexibility after (O11) and $R/\xi\asymp1$.

By (O1), (V24), uniform holomorphic bounds and analytic uniqueness we have locally with all derivatives on a complex neighbourhood of $|\lambda|\le 7/8$,
\[
          \psi_\beta(\lambda)\to\sqrt{1-\lambda\cdot\lambda},
            \qquad h_\beta^{\rm t}(\lambda)
                          \to h_*/\sqrt{1-\lambda\cdot\lambda}.         \tag{O13}
\]
For example start with a compactness subsequence on a slightly smaller union of balls, by derivative bounds. The limit agrees on the small ball with the asserted functions by (V24). Continue through the connected neighbourhood. The positive-real square root has the indicated branch on a thin neighbourhood of the disk, and the margin between $7/8$ and $9/10$ permits uniform balls at every point of the smaller disk.

## O5. Integrating the error at high real frequencies

Unlike (V25), we cannot integrate the tilted error using a nonnegative Fourier transform. We show that for $s=n/\xi$ large the integral over the fundamental square outside $|p|\le\epsilon$ of
\[
            \left|e^{s\psi_\beta(\lambda)}
                         \mathcal H_n(\lambda+\mathrm i p)\right|
\]
is $O(e^{-c' s})$ uniformly. By (O11) its integrand is at most $C e^{-c s}$. We supply the additional large-momentum bound, for every fixed $m\ge1$,
\[
 \left|e^{s\psi_\beta(\lambda)}
                  \mathcal H_n(\lambda+\mathrm i p)\right|
               \le C_m e^{C s} (1+|p|)^{-m},                         \tag{O14}
\]
where $C$ in the exponential is independent of $m$.

Partition the transverse plane with smooth cutoffs of diameter $C\xi$, a uniformly bounded overlap and derivatives of order $k$ bounded by $C_k\xi^{-k}$. Use translates on a mesh $\xi\mathbb Z^2$ of one scaled smooth partition bump (normalize a nonnegative compact bump positive on the unit cube by the sum of its translates). On a patch with centre $v\xi$, $v\in\mathbb Z^2$, the unweighted sum of the cut off pair against the phase, divided by $H(0)$, is bounded by both
\[
                  C e^{-(1-1/50)|v|}
                \quad\text{and}\quad C_k(1+|p|)^{-k}.
\]
Here $s$ is sufficiently large that $n\ge R$, and we may use $|\cdot|$ Euclidean. The first is (O3). The second uses lattice differences as in [variation.md, V2](variation.md). At points with $n\ge R$ every fixed mixed lattice difference of order $k$ of $G$ is bounded by $C_k A R^{-k}$ uniformly in the transverse coordinates. To verify the uniformity also for large $|x|/R$, take the local patch argument there in units $D=|x|$. A finite angular cover supplies unimodular bases with all needed projections $\ge cD$. The end norms in the transfer estimate are bounded in square by $C A$ by the critical upper bounds at distance $cD$, using Griffiths. Thus the pure-direction estimates and then Fourier inversion on a smooth patch of size $c'D$ give $C_k A D^{-k}$ for the mixed differences. The constants are uniform for sufficiently large $R$ with $k$ fixed. Summation by parts in the larger frequency coordinate on the transverse patch, using $|e^{\mathrm i p_i/\xi}-1|\ge c|p_i|/\xi$ on the fundamental interval, gives the second bound. Both bounds still hold on inserting $e^{\lambda\cdot(u/\xi-v)}$ on the patch, since it and all its scaled differences are uniformly bounded there.

Take the geometric mean of the two estimates with weights $19/20,1/20$ and $k=20m$. Sum over $v$ after multiplying by $e^{\lambda\cdot v}$, possible because $(19/20)(1-1/50)>7/8$. Multiplication by $e^{s\psi}$ proves (O14) with $C=1$. Finally integrate the first exponential bound up to $|p|=e^{c s/4}$ and (O14) beyond with $m>2+8/c$. This gives the claimed exponential integral. Large $m$ is chosen only once.

## O6. All slopes needed to cover the sphere

By lattice symmetries write $x=(n,u)$ with $n=\|x\|_\infty$, $w=u/n$, $|w|\le\sqrt2$. For $\beta$ close enough there is a real tilt $\lambda$ in the disk $|\lambda|<7/8$ satisfying
\[
                        -\nabla\psi_\beta(\lambda)=w .
\]
Indeed $-\psi_\beta$ has uniformly positive Hessian by (O13), and its limiting gradient on the boundary points radially outward with magnitude $(7/8)/\sqrt{1-(7/8)^2}>\sqrt2$. Minimize $-\psi_\beta(\lambda)-\lambda\cdot w$ there and use this strict margin to exclude boundary minima. The solution is unique and tends to $\lambda_*=w/\sqrt{1+|w|^2}$ uniformly in $w$. All the statements hold on a slightly enlarged slope disk. The implicit functions converge with all fixed derivatives by differentiating the identity and using the uniform Hessian bound below.

Invert the Fourier series with this tilt, taking out the factor $\exp(-s[\psi_\beta(\lambda)+\lambda\cdot w])$, $s=n/\xi$. The remaining phase in the low-frequency integral of (O9) is
\[
                 \psi_\beta(\lambda+\mathrm i p)
                          -\psi_\beta(\lambda)+\mathrm i p\cdot w .
\]
It has zero value and gradient at zero and uniformly positive real quadratic term with Hessian $-\psi_\beta''(\lambda)$. On a sufficiently small uniform ball its real part is at least $c|p|^2$, and we may use this smaller ball in O4 and O5. The other terms in the integral are exponentially small by O5 and (O9). Applying the Gaussian calculation of V12 gives
\[
  G_\beta(x)=\frac{H(0)}{2\pi n\xi}
       \frac{h_\beta^{\rm t}(\lambda)}
                 {\sqrt{\det(-\psi_\beta''(\lambda))}}
         e^{-s[\psi_\beta(\lambda)+\lambda\cdot w]}\,(1+O(1/s)).       \tag{O15}
\]
For fixed sufficiently near-critical $\beta$ the rate identifies the expression in brackets with $\xi\rho_\beta(1,w)$ as in (V27), using integer approximation for a real slope. The limiting quotient is $h_*/\sqrt{1+|w|^2}$ by (O13). Thus (O8) holds uniformly, and (O15) proves also the amplitude assertion by continuity at each fixed $\beta$. Smooth convergence of the mass on the sphere follows by homogeneity, the convergence of $\psi_\beta$ and the implicit functions on a slightly enlarged slope disk, and a finite cover. No convergence speed of the critical input is needed for this result.

**Numerical and computer-assisted (certified for the finite rational estimates).** [tilt.py](tests/tilt.py) and [output](tests/tilt.txt) check the rounding in (O7), a dyadic analogue of the frequency split, and tilted inversion including a body diagonal for a solvable massive lattice Green function with
$\cosh E=\cosh\mu+2-\cos p_1-\cos p_2$ in unscaled frequencies. The exponent, Hessian and prefactor are computed independently of the torus quadrature. The example is a check of the operations in (O15). It supplies no approximation to an Ising exponent.
