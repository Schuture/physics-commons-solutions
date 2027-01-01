# Static registration and unreferenced drift

**Proved.** Fast unobserved jitter, a known unitary shift, and a bounded error in the coordinate reference give three different laws. Here the reference error is a *single* translation $h$, $|h|\le H$, common to the whole scene. The signal is $\Delta u+h+Z$. Any fixed background law is independent of $h$. No observation reveals $h$ except through the displaced signal. In particular a training reference whose position itself has the same unknown coordinate error cannot be treated as an exact fiducial for the true origin. We specify the unreferenced case by allowing only the scene data and calibration of the optics as functions of **displaced** position.

Let $d=1,2$ and $s=(d+5)/2$. At fixed $0<\tau\le0.1$ the tolerance on the displacement has scale
$$
                         H\asymp \tau\Delta m^{-s}.                \tag{R1}
$$
Specifically for $H\le c\tau\Delta m^{-s}$ the upper cost in the preceding theorems with known optical parameters suffices up to $e^{Cm}$, and the matching lower bounds follow from $h=0$. For $H\ge C\tau\Delta m^{-s}$ the target risk is impossible at **any** photon budget for all large $m$. These are different absolute constants. This is a support-edge effect in the uniform risk for the entire vector. It need not describe typical smooth objects.

## 1. Polynomial norms

For a polynomial $P$ of total degree at most $m$ on the ball, write $M=\sup_B|P|$. The following elementary estimates suffice:
$$
 M\le C m^{(d+1)/2}\|P\|_{L^2(\lambda)},\qquad
 \sup_B|\nabla P|\le C m^2 M.                                  \tag{R2}
$$
For details, a trigonometric polynomial $q$ of degree $m$ on the circle has derivative bounded by $C m\sup|q|$. Indeed multiply by $z^m$ to get an ordinary polynomial of degree at most $2m$. The maximum principle on the disk and on the reversed polynomial gives a bound $\max(1,|z|^{2m})\sup|q|$. Apply Cauchy's formula on radius $1/m$ around a point on the unit circle and differentiate the extra factor. Apply the resulting bound again to get $C m^2$ for the second derivative. Restricting an ordinary polynomial to $\cos\theta$ gives the bound $C m M/\sqrt{1-x^2}$ for its derivative in the interior of $[-1,1]$ and $C m^2 M$ everywhere by vanishing of the angular derivative at $0,\pi$ and the second derivative estimate.

Inside $|u|\le3/4$ use the interior bound on lines of fixed length centered there to get $C m M$ in every direction. At radii at least $1/2$ use the radial bound $C m^2 M$ and angular bound $C m M$ at fixed radius. These imply the gradient estimate in (R2). If a maximizer is at radius at most $1/2$, $|P|\ge M/2$ on a ball of radius $c/m$. Otherwise take a patch extending inward a distance $c/m^2$ in radius and $c/m$ in angle (just one interval in dimension one). The measure is at least $c'm^{-(d+1)}$, proving (R2). The second proof works for real or complex $P$ by the triangle inequality.

Iterating the second inequality for any unit directional derivative bounds its order-$j$ iterate on $B$ by $(C m^2)^j M$. Taylor expansion therefore gives for $u\in B$ and $|y|\le m^{-2}$
$$
 |P(u+y)-P(u)|\le C |y| m^{(d+5)/2}\|P\|_2 .
$$
The supremum over real mean-zero polynomials of norm one is precisely the norm of the vector of coefficient-integrand differences. Thus an offset in the first range in (R1) can be ignored at a cost of at most $\tau/2$ in root risk. Use the known-optics procedure at the remaining tolerance. It continues to estimate the polynomial integrals of the displaced image with that accuracy: the upper proofs require only the same point Taylor and moment bounds for $|u|\le 1+m^{-2}$, increasing exponential constants at most. They do not require the displaced image to be a density on the original support for these bounds.

## 2. Indistinguishable positive images

In dimension one use $P_j^*(x)=\sqrt{2j+1}P_j(x)$ with ordinary Legendre $P_j$, and in dimension two use $P_j^*(u)=U_j(u_1)$ with $U_j(\cos\theta)=\sin((j+1)\theta)/\sin\theta$. The marginal density of $u_1$ is $(2/\pi)\sqrt{1-u_1^2}$ on the disk, giving orthonormality by the sine integrals. These are allowable orthonormal subsystems of the target. The sup norms are at most $\sqrt{2j+1}$ and $j+1$, respectively (the cosine expansion of $P_j$ has nonnegative coefficients summing to one by the generating function, and $U_j$ is a sum of $j+1$ phases). The first-coordinate derivatives at the positive endpoint are
$$
 \sqrt{2j+1}\,j(j+1)/2,\qquad j(j+1)(j+2)/3
$$
respectively, by the Legendre equation and the sine expansion. For $m/2\le j\le m$, on $1-c/m^2\le u_1\le1$ these derivatives stay at least half as large by (R2) iterated twice, taking $c$ small. Integrating and summing squares shows that points separated there by an axial distance $\delta$ have target distance at least $c_2 \delta m^s$.

Take $\delta=3\tau m^{-s}/c_2$ and choose two such points strictly interior on the axis, away from the endpoints of the indicated strip. For large $m$ this fits. Use small uniform balls centered at them, translated copies, of radius small enough that they remain in the strip and in the support. The derivative estimate continues to give distance at least $3\tau$ by averaging. Opposite offsets of magnitude $\Delta\delta/2$ make the displaced laws **identical**. All subsequent optics have identical input and hence identical outcomes at every budget. The larger of the two squared risks is at least a quarter of the target distance squared, by the parallelogram identity. This proves the second assertion and provides an explicit indistinguishability certificate.

## 3. If an independent fiducial is available

For illustration take a fixed unknown optical shift $|h|\le1/4$, a true point fiducial at the commanded zero, the camera of THEORY with known $\sigma$, known background as in (1), and known efficiency $\eta$. Measure the empirical sine at frequency one along each axis on fiducial detections. Subtract the known background term. The signal mean per detection is $(1-\epsilon) H(e_j)e^{-\sigma^2/2}\sin h_j$, with $e_j$ here the unit coordinate vector and $H$ the transfer of CAMERA §1. The prefactor is bounded below. Invert by projecting to the allowed sine interval and taking arcsine, uniformly Lipschitz there. A binomial lower-tail bound on the number of detections and the exponential bound for bounded averages give error at most $c\tau\Delta m^{-s}$ except with probability $e^{-K m}$ with $C_K\eta^{-1}\tau^{-2}\Delta^{-2}m^{2s+1}$ incident reference photons. For instance the count has probability $\le e^{-(1-\log 2)N\eta/2}$ of falling below half its mean by applying the exponential inequality to $2^{-\mathrm{count}}$. For a centered bounded variable of modulus at most 2, its mgf is at most $\exp(Ct^2)$ for $|t|\le1$ by Taylor expansion, giving the stated concentration on each axis. Use this correction before sorting, account for the corresponding known translation of the background, and clip the final vector to a ball containing all feasible targets, of radius $e^{Cm}$ by the coefficient bound. Choose $K$ large enough to make the failure risk negligible. This pilot cost does not change the leading log at comparable efficiencies. In applying the optical variance bounds, a translation of any background by $O(1)$ can matter for a very narrow background; the statement about preserving the original cost applies when the shift is common and undone for those components too, or when the cost is computed with their **corrected** moment radii. In particular it holds for pure signal plus jitter.
