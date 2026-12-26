# An energy grid for weak scalar media in three dimensions

**Summary [proved].** For every \(0<\delta\le 1/2\) I obtain \(W_3(\delta)\ge 0.000625\,\delta^2/\log\log(2/\delta)\) and \(W_3(\delta)\ge0.00929\,\delta^2/\log(2/\delta)\), with additive media and explicit cubic cells. The first bound uses smooth potentials. For the second I use smooth potentials at small contrast and integer-certified layers at larger contrast. These results give every power \(p>2\). In the simplest construction a one-dimensional spectrum is confined below 1 to the first quarter of each equal energy interval, up to a small tolerance. Threefold sums then miss an interval comparable to one grid step. I use the finite-gap equations from the seed, close the trajectories by adjusting the band edges, and estimate the potential under the invariant phase distribution. Clipping the highest excursions while preserving low frequencies improves a logarithmic loss to a double logarithm. The key new estimate controls the change of the potential over a full period as the initial phase varies. I also prove a width upper bound of order \(\delta^2\) and a period lower bound of order \(\delta^{-2}\) for the fully additive class, the same quadratic width obstruction after separating only one axis, and a general obstruction \(W_3=o(\delta^p)\) for \(p<5/3\). Two axes made from finitely many smooth chirps cannot open a gap at the quadratic period scale under the assumptions below.

## Main results [proved]

I use the given definition without correction and natural logarithms throughout. Take \(L=\log(2/\delta)\). For every \(0<\delta\le1/2\),
\[
 \boxed{\quad W_3(\delta)\ge.000625\,\frac{\delta^2}{\log L}.\quad}
\]
Use the following cubic cells, with side between \(P/8\) and \(P/4\) **actual midpoint wavelengths** in each case.

| range | \(n\) | \(P\) | width at least | proof |
|---|---:|---:|---:|---|
| \(\log4\le L<8\) | \(\lceil145L/\delta^2\rceil\) | \(300n\) | \(.0027\,\delta^2/L\) | [MOMENTUM.md](MOMENTUM.md) |
| \(8\le L<228\) | \(\lceil20.25(L+8)/\delta^2\rceil\) | \(300n\) | \(.02722\,\delta^2/(L+8)\) | [UNIFORM.md §7.2](UNIFORM.md) |
| \(L\ge228\) | \(\lceil963\log L/\delta^2\rceil\) | \(3200 n\) | \(.603/n\) | [ARCS.md](ARCS.md) |

The endpoint checks combining the three rows are in ARCS.md §6. For the middle row the only inputs from the longer extensions are [RICE.md](RICE.md) §§1–2 and (M9) in MOMENTUM.md, with their dependencies. For the last row read §§2–3 and 6 below, [ACTION.md](ACTION.md), and [ENERGY.md](ENERGY.md) §2. [PARTNER.md](PARTNER.md) proves a phase shift identity and bounds the effect of a change in initial phase simultaneously on two spatial scales. Its one-point tail input follows either from [MOMENTUM.md](MOMENTUM.md) or from [POLE.md](POLE.md). The explicit cutoff functions are given in [CLIP.md](CLIP.md). PARTNER.md on its own gives a uniform coefficient of .0003 with a different choice of periods. UNIFORM.md refines the matrix and probability estimates to obtain .0005 with \(P=300n\) throughout, using the middle row up to \(L=303\) and then \(n=\lceil1030\log L/\delta^2\rceil\). ARCS.md directly integrates the phase derivatives over the gaps with a common arcsine parameter, eliminating the interpolation matrix. Together with an improved conditional estimate this gives the first displayed bound.

**Smaller contrasts [proved].** For \(L\ge10^{6000}\), [ENVELOPE.md](ENVELOPE.md) gives
\[
             W_3(\delta)\ge .00375\,\frac{\delta^2}{\log L},
      \qquad n=\lceil160\log L/\delta^2\rceil,\qquad P=3200 n .
\]
The cell has the same bounds in terms of \(P\). A positive partial fraction expansion controls sums of squared products over shorter blocks, including a weight for the bottom of the spectrum. Retaining the length dependence in the phase derivative estimates allows a lower clipping threshold. An alternative argument in [GROUPS.md](GROUPS.md) gives coefficient .0025 for \(L\ge10^{100000}\) by interpolation at the critical points of the quasimomentum.

**Pure powers and alternative cells [proved].** For every \(0<\delta\le1/2\) and \(\eta>0\),
\[
 W_3(\delta)\ge.00929\frac{\delta^2}{L}\ge
                       .00929\,e\eta\,2^{-\eta}\delta^{2+\eta}.
\]
The second inequality uses \(Le^{-\eta L}\le 1/(e\eta)\). Up to \(\delta=.106\) use [TRANSFORM.md](TRANSFORM.md) with \(n=\lceil53.68 L/\delta^2\rceil\), \(P=300n\) and side in \([P/8,P/4]\). Above .106 use the rows in [example/CERTIFICATE.md](example/CERTIFICATE.md), subsection “Combining different contrasts”, with their individual period and side bounds.

For \(0<\eta\le1/e\) one may also take
\[
            c=.000625\,2^{-\eta}/\log(1/\eta)
            \qquad(p=2+\eta)
\]
with the cells from the first table. Indeed \(\log L\le e^{\eta L}\log(1/\eta)\), using \(\log(\eta L)\le\eta L\) and \(\log(1/\eta)\ge1\).

If \(\log(1/\eta)\ge83000\), one may replace .000625 by .00375 in this last formula, using ENVELOPE.md above its threshold and the first table elsewhere. Indeed \(6\log(10^{6000})<83000\).

**Examples of pure powers [proved].** The following hold throughout \(0<\delta\le1/2\).

| \(p\) | \(c\) in \(W_3\ge c\delta^p\) | constructions and cells |
|---:|---:|---|
| \(2.000001\) | .0000594 | first table |
| \(2.01\) | .00067 | first two rows of the first table, with the changes below |
| \(3\) | .0143 | RICE.md through .133 and the certified rows starting with 1152 |

For the first, use the tangent at \(10^5\) to get
\(\log L\le \log(10^5)-1+10^{-5}L\le10.513\exp(10^{-6}L)\).
For the second, use MOMENTUM.md for \(L<8\), with the first table's \(n\) when \(\delta>.133\) and \(n=\lceil81 L/\delta^2\rceil\) otherwise, \(P=300n\) for both. The lower coefficient of \(\delta^2\) is at least \(\min(.0027/\log(2/.133),.0064/8)\). For all \(L\ge8\), use the second row also above 228 by UNIFORM.md §7.2. Now \((L+8)e^{-.01L}\le100e^{-.92}\) and \(.02722\cdot .01e^{.92}2^{-.01}>.00067\). For \(p=3\), \(.0076/(\delta L)>.0143\) through .133 by monotonicity. In each of the six certified ranges starting at .132256, divide the stated width by the cube of the upper contrast endpoint. The smallest resulting ratio is \(.00164646/.485792^3>.0143\). Numerical checks of the conversions are in scripts/powers.py and scripts/powers.out.

**Obstruction for finite sums of chirped gratings [proved].** Normalize the gap midpoint to 1. Suppose two of the three additive axes have periods at most \(K\delta^{-2}\) wavelengths, for any fixed \(K\). On each of these axes use a fixed finite number of chirps as in [CHIRP.md](CHIRP.md) (Y1), with uniformly bounded scaled derivatives of their phases and envelopes. On any piece one can also take a single fast phase satisfying \(|\varphi'|\ge c_0>0\) with the discontinuous waveforms in CHIRP.md §5, including binary gratings with varying duty cycle. The third profile can be any uniformly bounded periodic function. This class has **no such gap** for all sufficiently small contrasts. The proof uses the winding of two line transfer matrices when the sum of their energies is held fixed. This obstruction has a qualitative threshold. It does not impose the chirp restriction on the lower-bound constructions.

**Obstruction for typical raw phases [proved].** On the adjusted grids in the table the line potential before clipping has oscillation greater than \(.0004\sqrt{(\log n)/n}\) on \([-n^{.04},n^{.04}]\) except on a set of linear phases of normalized measure at most \(e^{-n^{.01}}\), for \(\log n\ge10^5\). More generally, [TYPICAL.md](TYPICAL.md) proves this for the grids (V1). In the exact unmodified design of its §1.1, even after arbitrary recentering, the relative width is at most \(10^9\delta^2/\log(2/\delta)\) off this exceptional set. This limits the strategy of trying polynomially many uniform phases. There is no restriction here on the best phase or on the clipped construction.

**How to check the exponent.** The shorter proof in §§1–6 below already yields every \(p>2\), without the sharper estimates or any computer certificate. Section 7 identifies the seed inputs and tests. Sections 8–9 give a guide to the stronger constants, shorter periods and obstructions in the accompanying proofs. The period and width estimates over the entire additive class in SEPARABLE.md are independent of the construction. For the larger class with a single separated axis, see CHANNELS.md.

**Checking the sharper estimate.** In the small-contrast proof [ARCS.md](ARCS.md), the letter \(d\) denotes \(\log(2/\delta)\) and the letter \(L\) there denotes \(\log n\). The critical implications to check are as follows.

1. The product estimates (R4)–(R7) apply simultaneously at all spatial points and all integration parameters. The distribution is invariant under translation in the linear phases, and the two root systems have the same law. The proof does not assume they are independent.
2. The estimate of the gradient in (R10) is used *before* imposing the bound on \(A\) in (R8). The stronger increment estimate is used only after closing that bound.
3. The cutoff tests in (R11) must succeed on a common phase. Control of the individual Fourier coefficients keeps the spectral error small at higher energies. Exact vanishing on the lowest frequencies is used in the separate low-energy argument.
4. Only the line spectral inclusion through energy 2 is needed. The last step applies the tensor sum at a single frequency parameter and bounds the midpoint of the actual gap.

The estimates in ENVELOPE.md, the integer certificates and the upper bounds are independent of the proof of the first table in the sense that none of them is needed for it.

## Independent longer-period bound and conventions [proved]

Put
\[
 L=\log(2/\delta),\quad n=\lceil 10^5 L/\delta^2\rceil,\quad h=1/n,\quad
 P=10^8 n^6,\quad \Lambda=1-h/8.
\]
There exists a smooth real \(P\mathbb Z^3\)-periodic \(V\), \(|V|\le 1\), with a gap containing
\((\Lambda-0.08h,\Lambda+0.08h)\). For that gap,
\[
 \boxed{\quad W_3(\delta)\ \ge\ \frac{0.16}{n}
   \ \ge\ 1.5\cdot 10^{-6}\frac{\delta^2}{L}.\quad}                    \tag{1}
\]
The side in wavelengths at the **actual** midpoint belongs to
\([P/8,P/4]\). This is an admissible cell, with no assertion of primitivity.
For any \(\eta>0\), (1) implies the pure-power bound with
\(p=2+\eta\) and \(c=1.5\cdot10^{-6}e\eta/2^\eta\), since
\(s e^{-\eta s}\le 1/(e\eta)\) for \(s>0\).

For our smooth weights
\(\rho=1+\delta V>0\) the spectrum is that of
\(T=\rho^{-1/2}(-\Delta)\rho^{-1/2}\) on \(H^2(\mathbb R^3)\), by the isometry
\(u\mapsto\rho^{1/2}u\) from \(L^2(\rho\,dx)\). Multiplication by either power of \(\rho\) preserves \(H^2\). Self-adjointness follows also by passing the bounded invertible factor through the adjoint definition on both sides. The construction will locate spectrum on both sides of the displayed interval.

All analytical assertions below, through the proof of (1), have status **proved**. Computational observations and unsuccessful routes are marked separately. Spectral theorem references and seed dependencies are given at the end.

## 1. What the one-dimensional model must do [proved]

Let \(r=3/4\), and for \(1\le j\le n\) set
\[
 a_j=(j-r)h,\qquad b_j=jh,\qquad
 S=[0,\infty)\setminus\bigcup_j(a_j,b_j).
\]
Thus below 1 the allowed intervals are \([kh,(k+1/4)h]\), \(0\le k<n\).
We will construct a smooth \(P\)-periodic real function \(q\) such that
\[
 \|q\|_\infty\le 2\delta\Lambda/9,\qquad
 \sigma(-\partial^2+q)\cap(-\infty,2]\subset
 \{E:\operatorname{dist}(E,S)\le h/200\}.                              \tag{2}
\]
A sum of three points of \(S\) is either at least 1 or at most
\((n-1+3/4)h=1-h/4\). This follows by adding their integer parts in units of \(h\). Consequently, (2) will yield a gap for a sum of three operators even with the three accumulated errors.

## 2. Exact trajectories and spectral exclusion [proved]

Angles are taken modulo \(2\pi\). Write
\[
 \mu_j=\tfrac12(a_j+b_j)+\tfrac12rh\cos\phi_j,\quad
 w_j(t)=\sqrt{t}\prod_{k\ne j}\sqrt{(t-a_k)(t-b_k)}
       \qquad (a_j\le t\le b_j).
\]
All the square roots here are positive. Define
\[
 \Psi_j(\phi)=\frac{2w_j(\mu_j)}{\prod_{k\ne j}|\mu_j-\mu_k|},
 \qquad W(\phi)=\sum_j(a_j+b_j-2\mu_j)=-rh\sum_j\cos\phi_j.             \tag{3}
\]
These are smooth on a compact torus, \(\Psi_j>0\) and \(|W|\le r\).
An exact trajectory is a solution of \(\phi'=\Psi(\phi)\), defined for all real \(x\).
We prove for **every** such trajectory that
\[
 H=-\partial^2+W(\phi(x))\quad\text{satisfies}\quad \sigma(H)\subset S,
 \quad Hy=0\text{ for }y=\sqrt{\prod_j\mu_j}>0.                         \tag{4}
\]
The needed control on this positive solution is
\[
 \frac{\sup_x y^2}{\inf_x y^2}\le\prod_{j=1}^n\frac j{j-r}\le 4n,          \tag{5}
\]
by bounding the factors after the first by \(j/(j-1)\).

Here is a differential operator proof of (4). Define
\[
 R(z)=z\prod_j(z-a_j)(z-b_j),\qquad F(z,x)=\prod_j(z-\mu_j(x)).
\]
At each moving root \(F_x(\mu_j,x)^2/4=-R(\mu_j)\) by (3), where the partial derivative is taken before evaluation. Hence \(R+F_x^2/4=FB\) with \(B\) monic of degree \(n+1\). Differentiation gives \(F_x(F_{xx}/2-B)=FB_x\). Apart from isolated times the roots are all moving, so \(F\) divides \(F_{xx}/2-B\). Comparing the leading two coefficients in the resulting identity and using continuity gives
\[
 R=\tfrac12FF_{xx}-\tfrac14F_x^2+(z-W)F^2.                              \tag{6}
\]
Indeed the coefficient of \(z^{2n}\) on the right is \(-2\sum_j\mu_j-W\).
At zero (6) gives \(y''=Wy\).

Write \(F=\sum_{k=0}^n f_k(x)z^k\) and form
\[
 A=\sum_{k=0}^n(f_k\partial-f'_k/2)H^k.
\]
For any local solution \(Hu=zu\), \(Au=Fu'-F_xu/2\) solves the same equation. Substitution gives the condition
\(F_{xxx}+4(z-W)F_x-2W'F=0\), which follows by differentiating (6) as a polynomial. Applying the first-order expression again gives
\(A^2u=((W-z)F^2-FF_{xx}/2+F_x^2/4)u=-R(z)u\).
Thus \(A^2=-R(H)\) as differential expressions. To see this last implication, write the difference as a finite sum \(\sum_k(c_k\partial+d_k)H^k\) by eliminating its leading derivatives successively. On local solutions at any point it vanishes for arbitrary \(u,u'\) there, for every \(z\), so both coefficient polynomials vanish.

In fact \(A^*=-A\) for the formal adjoint. Both \(A\) and \(-A^*\) square to \(-R(H)\) and have the same constant leading coefficient \((-1)^n\) of order \(2n+1\). If their difference \(D\) is nonzero, \(AD+D(-A^*)=0\) has a nonvanishing leading coefficient, twice that of \(D\) times \((-1)^n\), a contradiction. This proves
\[
 \langle u,R(H)u\rangle=\|Au\|^2\ge0\qquad(u\in C_c^\infty).
\]
The coefficients and all their derivatives are bounded for fixed \(n\). This inequality extends to \(H^{4n+2}\) by smooth cutoff and mollification. Vectors in bounded spectral windows of \(H\) belong to this space, since they are in the domains of all powers and \(-u''=Hu-Wu\) gives the Sobolev regularity inductively (use Fourier transform). A spectral point with \(R<0\) would give a nonzero vector in a bounded spectral window where \(R\) is strictly negative. This proves (4), as \(\{R\ge0\}=S\).

## 3. Straightening the flow and controlling the inverse [proved]

Use column vectors \(v(t)=(1,t,\ldots,t^{n-1})^t\) and signs \(s_j=(-1)^{n-j}\). Set
\[
 D_j(\phi_j)=s_jv(\mu_j)/w_j(\mu_j),\quad
 D=(D_1,\ldots,D_n),\quad T_0=(\overline D_1,\ldots,\overline D_n),
 \quad \overline D_j=\frac1{2\pi}\int_0^{2\pi}D_j(u)\,du .
\]
The determinant of \(D\) is of constant nonzero sign by the Vandermonde formula. Averaging any columns independently against probability measures preserves that sign by multilinearity, proving invertibility in particular for \(T_0\). The map
\[
 \alpha=\mathcal A(\phi)=T_0^{-1}\sum_j\int_0^{\phi_j}D_j(u)\,du
\]
is a diffeomorphism of the torus. In the lift to \(\mathbb R^n\), the difference at two arguments is \(T_0^{-1}\) times a matrix of independently averaged columns times the difference of the arguments. Hence it is injective. Its nonsingular derivative gives open image, and \(\mathcal A(\phi)-\phi\) is periodic and bounded, giving closed image. Equivariance under \(2\pi\mathbb Z^n\) proves the claim.

By Lagrange interpolation, \(D\Psi=2e_n\). The identity is the coefficient of \(z^{n-1}\) in interpolating each monomial in \(v\) at the \(\mu_j\). Thus in \(\alpha\) coordinates the exact velocity is the constant
\(\omega=2T_0^{-1}e_n\). Let \(U=W\circ\mathcal A^{-1}\). We claim
\[
 \|\Psi\|_\infty\le8n,\qquad
 |U(\alpha)-U(\beta)|\le72n^{7/2}\|\alpha-\beta\|_\infty.                \tag{7}
\]
For \(t\in[a_j,b_j]\), both
\[
 \prod_{k\ne j}\frac{\sqrt{(t-a_k)(t-b_k)}}{|t-\mu_k|}
 \quad\text{and its reciprocal}
\]
are bounded by \(4n\). Each factor in either case is at most
\(\sqrt{d/(d-r)}\), \(d=|j-k|\), by the farthest to nearest endpoint ratio. Apply (5) separately to the left and right products. This proves the speed bound.

The derivative of the inverse is \(D^{-1}T_0\). Before averaging, entry \((i,j)\) of \(D^{-1}D(\widetilde\phi)\), with \(t=\widetilde\mu_j\), equals
\[
 \frac{s_j w_i(\mu_i)}{s_i w_j(t)}\prod_{k\ne i}\frac{t-\mu_k}{\mu_i-\mu_k}.
\]
Its absolute value is bounded by
\((4n)^2\sqrt{\mu_i/t}\) times 1 if \(i=j\), and times \(|t-\mu_j|/|t-\mu_i|\le3\) otherwise. As \(t\ge h/4\), the bound is \(96n^{5/2}\). Summing one row and using \(\|\nabla W\|_1\le r\) proves (7).

## 4. Concentration on the phase torus [proved]

Take \(\alpha\) uniformly distributed. In the \(\phi\) variables the density is proportional to
\[
 |\det D|=\frac{\prod_{i<j}(\mu_j-\mu_i)}{\prod_j w_j(\mu_j)}.           \tag{8}
\]
It is smooth and strictly positive. We prove, with \(m=\mathbb EU\),
\[
 \mathbb P(|U-m|\ge t)\le2\exp(-8nt^2/81)\qquad(t>0).                    \tag{9}
\]

**Dependence estimate.** Changing just angle \(j\) in the conditioning values for the one-site conditional law at \(i\ne j\) changes its density by a factor proportional to
\(|\mu_i-\widetilde\mu_j|/|\mu_i-\mu_j|\). The ratio of the maximum to the minimum of this factor is at most
\(K_d=d^2/(d^2-r^2)\) for \(d=|i-j|\). Indeed its extremes occur at the two endpoints of the \(i\)-th gap, and the ratio is largest with the two \(j\)-th positions at opposite endpoints.

For probability densities with likelihood ratio in \([a,b]\) and \(b/a\le K\), their total variation distance is at most \((\sqrt K-1)/(\sqrt K+1)\). The expected positive part of the likelihood ratio minus one is at most \((1-a)(b-1)/(b-a)\) by the chord bound on the positive part and mean one. Maximizing this expression with \(b=Ka\) gives the assertion (constant ratios give distance zero).
Hence a symmetric matrix of bounds for the influences is
\[
 C_{ij}=\tanh(\tfrac14\log K_{|i-j|})\quad(i\ne j),\qquad C_{ii}=0.
\]
Each row and column sum is at most
\[
 \tfrac12\left(\log(16/7)+\frac{r^2}{1-r^2/4}\frac23\right)<2/3=:\kappa .
\]
Use \(\tanh s\le s\) for \(s\ge0\), \(-\log(1-x)\le x/(1-x)\), and
\(\sum_{d\ge2}d^{-2}\le\sum_{d\ge2}(d^2-1/4)^{-1}=2/3\).

**Conditional means.** Expose the angles in order. With the past fixed, compare two choices at the current site, and the corresponding distributions of the remaining \(k\) angles. Couple these two latter laws arbitrarily at first. When \(k>0\), repeatedly choose one of the \(k\) sites uniformly and update its two conditional distributions by a maximal coupling. This means using their common density (pointwise minimum) on the diagonal and sampling the remainders separately, so the disagreement probability is their total variation distance. Both marginals are unchanged. Given the two configurations, the new disagreement probability at site \(i\) is at most the sum of \(C_{ij}\) over the sites \(j\) where they differ, including the current exposed site, by changing the values one at a time. Thus if \(s\) is the expected number of disagreements among the \(k\) remaining sites, after one update it is at most
\[
 (1-1/k)s+\kappa(1+s)/k .
\]
The limsup is at most \(\kappa/(1-\kappa)\). Since one angle changes \(W\) by at most \(2rh\), the two conditional means differ by at most \(2rh/(1-\kappa)=4.5/n\), also true for \(k=0\). No convergence of the coupled process is required.

The increments of the martingale of conditional means are conditionally centered, each in an interval of length at most \(4.5/n\). For a centered variable in an interval of length \(b\), the log moment generating function at \(s\) is at most \(s^2 b^2/8\). Its second derivative is the variance under exponential tilting and is at most \(b^2/4\) by comparison with the midpoint. Iterating the conditional estimate gives log moment generating function at most \(n s^2(4.5/n)^2/8\). Applying the exponential tail bound with \(s=4t/(n(4.5/n)^2)\) for each sign proves (9).

## 5. Closing the trajectory and estimating its spectrum [proved]

Round each component of \(P\omega/(2\pi)\) to a nearest integer and multiply the vector back by \(2\pi/P\) to obtain \(\omega'\). Let
\[
 q(x)=U(\alpha_0+x\omega'),\qquad \|\omega'-\omega\|_\infty\le\pi/P.
\]
The function is smooth and \(P\)-periodic. In general this is **not** an exact finite-gap trajectory. Two separate estimates will control it.

**Uniform concentration around the mean.** We have \(n\ge5\cdot10^5\) and \(\log n\le10L\). Indeed \(n\le100001 L/\delta^2\), and
\(\log(100001/4)+\log L\le 8L\) for \(L\ge\log 4\), by evaluation at the left endpoint and comparison of derivatives.
Take \(\alpha_0\) uniform. Each time marginal is uniform in the linear coordinates, including for the rounded flow. Apply (9) on a grid of step \(1/n^2\) on the period circle, with
\(t=11\sqrt{\log n/n}\). The probability of at least one failure is at most
\[
 2\cdot10^8 n^{8-968/81}<1 .
\]
Choose a successful initial point. Along an exact trajectory \(|dW/dx|\le 6n\) by (7). The change in that directional derivative due to rounding is at most \(72n^{7/2}\pi/P\). Therefore \(|q'|\le7n\), and
\[
 \|q-m\|_\infty\le B:=11\sqrt{\log n/n}+7h.                              \tag{10}
\]

**Local agreement.** Put \(D_*=4096n\). At every center \(c\), compare with
\(W_c(x)=U(\alpha_0+c\omega'+(x-c)\omega)\), an exact potential. On \(|x-c|\le D_*\), (7) gives
\[
 |q(x)-W_c(x)|\le 72 n^{7/2}\pi D_*/P\le h/1000 .                          \tag{11}
\]
Put \(H_q=-\partial^2+q\). For \(E\in\sigma(H_q)\), \(E\le2\), take a unit vector \(u\in H^2\) with \(\|(H_q-E)u\|\le1/D_*\). By \(|q|\le r\) and integration by parts, \(\|u'\|\le2\). Let \(\chi(t)=\cos^2(\pi t/2)\) for \(|t|\le1\), zero otherwise, and \(\chi_c(x)=\chi((x-c)/D_*)\). This cutoff belongs to \(H^2\), with \(L^2\) norms of the function and its first two derivatives \(\sqrt3/2,\pi/2,\pi^2/2\) respectively. Expanding \((H_q-E)(\chi_c u)\) and using the triangle inequality in \(L^2(dx\,dc)\), its norm divided by \(\|\chi_c u\|_{L^2(dx\,dc)}\) is at most
\[
 D_*^{-1}\big(1+4\pi/\sqrt3+\pi^2/(\sqrt3 D_*)\big)<9/D_*.
\]
Here \(\int |\partial_x^k\chi_c(x)|^2dc=D_*^{1-2k}\|\chi^{(k)}\|^2\). Thus for some \(c\) the nonzero localized vector has residual ratio at most \(9/D_*\) in \(L^2(dx)\). Replacing \(q\) by \(W_c\) on the support and using (4), (11) gives
\[
 \operatorname{dist}(E,S)\le 9/D_*+h/1000<h/200.                           \tag{12}
\]

**Controlling the offset.** The unknown mean in (10) needs care. We have \(\inf\sigma(H_q)\ge-h/200\) by (12). For the reverse bound use \(c=0\) and the positive solution \(y\) for \(W_0\) in (4). Testing by \(\chi_0 y\) gives
\[
 \inf\sigma(H_q)\le h/1000+\frac{\int |\chi_0'|^2 y^2}{\int \chi_0^2 y^2}
 \le h/1000+\frac{4n\pi^2}{3D_*^2}<h/200 .
\]
The first ratio comes from integration by parts using \(y''=W_0y\), the second bound from (5). Since the free operator has bottom zero, (10) puts the bottom of \(H_q\) within \(B\) of \(m\) by the Rayleigh quotient. We conclude
\[
 \|q\|_\infty\le 2B+h/200\le 2\delta\Lambda/9 .
\]
For clarity, \(22\sqrt{\log n/n}\le0.22\delta\) and \((14+1/200)h\le0.00006\delta\), whereas \(2\Lambda/9>0.222\). This finishes (2).

## 6. Three dimensions and the gap endpoints [proved]

Take
\[
 \rho(x)=1+\delta V(x)=1-\frac{q(x_1)+q(x_2)+q(x_3)}{\Lambda}.
\]
Then \(|\rho-1|\le 2\delta/3\le 1/3\). The operator
\(K=-\Delta-\Lambda\rho\) is a tensor sum of three copies of \(H_q\), shifted by \(-\Lambda\). For completeness, apply the multiplication representation of the spectral theorem to each copy and use the product representation. Multiplication by the sum of the three real energy variables, with maximal domain, is self-adjoint. On the physical side it agrees with \(K+\Lambda\) on the span of products of smooth compactly supported functions. That span is a core, since a smooth compactly supported function on a box strictly containing its support can be expanded in a smooth periodic Fourier series there, then the approximants multiplied by a product of compactly supported smooth cutoffs equal to one on the support. This gives convergence in \(H^2\). Thus the operators agree. Each energy variable lies in \(\sigma(H_q)\) almost everywhere.

For three such energies, if one exceeds 2 then the sum is at least \(2-2h/200\) by (12). Otherwise the sum is within \(3h/200\) of a sum from \(S\), so its distance from \(\Lambda\) is at least \(h/8-3h/200=0.11h\). Hence \(\|K^{-1}\|\le1/(0.11h)\). The inverse of \(T-\Lambda\) is \(\rho^{1/2}K^{-1}\rho^{1/2}\), of norm at most \((4/3)/(0.11h)\). The spectrum therefore avoids the interval of radius \(0.08h\) in the statement. This uses the separated operator only at the **single** energy \(\Lambda\).

To locate the endpoints, for any \(e>0\) take unit free approximate eigenvectors \(u\) at energy \(e\) (cut off a plane wave on expanding scales). Testing \(T-e\) with \(\rho^{1/2}u\) gives
\[
 \operatorname{dist}(e,\sigma(T))\le e\|\rho-1\|_\infty/\inf\rho\le e/2 .
\]
Take \(e=\Lambda/2\) and \(5\Lambda/2\). There are spectral points in
\([\Lambda/4,3\Lambda/4]\) and \([5\Lambda/4,15\Lambda/4]\).
The open resolvent component containing \(\Lambda\) is bounded with both ends in the spectrum and lower end strictly positive. Its actual midpoint lies in
\([5\Lambda/8,19\Lambda/8]\), which gives
\(P/8\le P\sqrt{\lambda_{\rm mid}}/(2\pi)\le P/4\).
The relative width increases upon enlarging a positive interval, by monotonicity in the ratio of endpoints. It is at least \(0.16h/\Lambda\), proving (1).

## 7. Dependencies and audit

**Sources [proved, as used above].** The only external spectral theory inputs needed here are the following, checked in K. Pankrashkin, [Spectral theory of differential operators, 2022 lecture notes](https://uol.de/f/5/inst/mathe/personen/konstantin.pankrashkin/spec22/spectral-2022-lectures.pdf). These are Proposition 2.7 (spectrum of a multiplication operator), Theorem 3.8 (multiplication representation of a self-adjoint operator on a separable Hilbert space), Proposition 3.16 and Corollary 3.17 (resolvent norm and residual bound), and Theorem 4.14 (self-adjoint Schrödinger operators on \(H^2\), with smooth compactly supported core). The latter applies in dimensions 1 and 3 with real bounded potentials. The approximate-vector and spectral-window facts used above follow immediately by restricting that representation to a bounded neighborhood of a spectral point. I take basic calculus, linear algebra, integration, Fourier analysis and elementary probability for granted.

**Seed use.** I took (3), the moving-root calculation leading to (6), and the idea of localizing a spectral test vector from attempt-B, §5 Lemma F. I rederived them here. The separation at one energy is from the same section and attempt-A §3. I do not use the seed's gap theorems or recurrence conclusion. I also opened I. Binder, D. Damanik, M. Goldstein and M. Lukic, [Almost periodicity in time of solutions of the KdV equation](https://arxiv.org/pdf/1509.07373), Proposition 4.2 for context on the trace formula, and P. Kuchment, [An overview of periodic elliptic operators](https://arxiv.org/pdf/1510.00971v4), Theorem 5.5(6) for the Floquet alternative. Neither is needed for the proof.

**Numerical checks [numerical].** Run the Python scripts from this directory with NumPy and SciPy. The matching \(.\mathrm{out}\) files capture the output. These are small-case checks and sampled arithmetic, with no inference of proof from finite sampling.

- `python3 scripts/torus_checks.py` checks the moving-root, polynomial, ground solution and squared-operator identities, determinant, interpolation, velocity bounds, conditional total variation and phase closure. For example, the tested log cross-ratio bound is saturated at opposite endpoints, the largest sampled total variation divided by its bound is below 0.65, and the largest phase closing error at periods 24 and 94 for two to four gaps is below \(2\cdot10^{-11}\).
- `python3 scripts/elementary_checks.py` enumerates a five-angle mesh for the martingale and moment bounds, checks the cutoff and residual inequality, enumerates triples including the spectral tolerance, and samples all final constant inequalities down to \(\delta=e^{-4000}\) in log variables.

**Attempts to break the argument [proved checks].** A one-site marginal from (8) is not taken as uniform. Only the linear coordinates are uniform. The supremum over all phases can be as large as \(r\), and a short return on a typical dense orbit would need justification. The independent time-marginal union estimate here requires no equidistribution or return event. A constant potential with a large offset could satisfy (10) by itself. The ground-state cutoff is used to exclude that possibility. Finally the rounded equation does not have the polynomial integral (6) by assumption. That identity is used only for exact local comparison potentials, with the errors in (11)–(12).

**Additional experiments [numerical].** The pilot script scripts/matrix_sum.py estimates certain interactions of neighboring cuts on the ideal grid. The Fourier quadrature in scripts/phase_modes.py integrates (8) using multilinearity in the columns. It detects appreciable mixed modes of the form \(\alpha_i-\alpha_{i+1}+\alpha_{i+2}\). Thus a scheme that balances only the first Fourier modes still has to control nonlinear terms. The related optimization experiments and their certified final data are described in example/CERTIFICATE.md.

**Remaining gaps and failed routes [heuristic].** The absolute trace bound costs the full sum of gap lengths, here \(3/4\), and does not give a weak medium. Concentration at one point alone does not control an infinite trajectory. The polynomial period and grid solve this at a logarithmic cost. Clipping in CLIP.md and PARTNER.md reduces this loss to a double logarithm. The proof has no bound of order \(c\delta^2\) without this loss, and the obstruction for general media in DETUNING.md leaves a gap in the exponents.

## 8. Stronger constants and shorter periods [proved]

**Alternative double-logarithm proof [proved].** For \(L\ge29500\), [CLIP.md](CLIP.md) gives coefficient \(1.19\cdot10^{-5}\) with \(n=\lceil15500\log L/\delta^2\rceil\) and \(P=640n\). With just §§1–4 and 6 above, ACTION.md and the enclosing-interval bounds of [PERIOD.md](PERIOD.md) §4, the alternative in CLIP.md §9 gives coefficient \(9.2\cdot10^{-7}\) with 200000 replacing 15500. This proof avoids the half-turn identity and the sharper one-point tail estimate entirely.

**Improved smooth constants [proved].** In [RICE.md](RICE.md), centering a variable ramp of gap lengths in the cells gives an energy bound by integration on vertical strips. An auxiliary distribution of independent edge variables gives a bound on concentration in short intervals under exponential tilt. Counting excursions of the resulting potential gives the following rows, with \(n=\lceil AL/\delta^2\rceil,\ P=300 n\) and the same side bounds.

| contrast at most | \(A\) | lower bound |
|---:|---:|---:|
| .133 | 63.5 | \(.0076\delta^2/L\) |
| .11 | 59.8 | \(.0083\delta^2/L\) |
| .105 | 58.7 | \(.0085\delta^2/L\) |

For \(0<\delta\le .106\) one can improve the coefficient to .00929 and take \(A=53.68,\ P=300n\). [TRANSFORM.md](TRANSFORM.md) uses an analytic continuation of the tilted mean and an estimate for a second, quadratic statistic of the roots to sharpen the excursion count.

A shorter proof independent of the integer certificates is in [ACTION.md](ACTION.md) and [MOMENTUM.md](MOMENTUM.md). For each row take \(n=\lceil AL/\delta^2\rceil\) and side in \([P/8,P/4]\) actual midpoint wavelengths.

| contrast at most | \(A\) | \(P\) | lower bound |
|---:|---:|---:|---:|
| .5 | 107 | \(40 n\) | \(.0015\delta^2/L\) |
| .5 | 128 | \(60 n\) | \(.0023\delta^2/L\) |
| .5 | 145 | \(300 n\) | \(.0027\delta^2/L\) |
| .133 | 81 | \(300 n\) | \(.0064\delta^2/L\) |
| .01 | 54 | \(300 n\) | \(.0107\delta^2/L\) |

ACTION.md gives exact closure by preserving the areas under the imaginary part of the quasimomentum. The same proof has reduced the sufficient period in CLIP.md from \(2\cdot10^7 n\) to \(640 n\).

For another smooth construction independent of the computer certificates, throughout the contrast range [POLE.md](POLE.md) gives
\[
 n=\lceil175 L/\delta^2\rceil,\qquad P=6500 n,\qquad
 W_3(\delta)\ge \frac{.598}{1.5 n}\ge .00227\frac{\delta^2}{L}.
\]
In particular one can take \(p=2+\eta\) and \(c=.00227\,e\eta/2^\eta\) for every \(\eta>0\), since \(Le^{-\eta L}\le1/(e\eta)\). For \(0<\delta\le .134\), take \(n=\lceil105 L/\delta^2\rceil\), \(P=6500n\), giving \(.005\delta^2/L\). A shorter cubic cell throughout \(0<\delta\le1/2\) is obtained with \(n=\lceil127 L/\delta^2\rceil\), \(P=500n\), giving \(.00115\delta^2/L\). These rows all have the same bounds on side in midpoint wavelengths. See [ENERGY.md](ENERGY.md) for a shorter proof at smaller constants.

**Period close to the counting limit on a uniform grid [proved].** For any integer \(K\ge10^6\), put \(R=\exp(K^{400})\) and take \(0<\delta\le e^{-R^2}\), \(n=\lceil10^4R L/\delta^2\rceil\). A smooth example has cubic side \(s\) in midpoint wavelengths and relative width \(b\) with
\[
                   |s/n-1|,\ |bn-1|\le100/K.
\]
[DENSE.md](DENSE.md) gives the proof and a matching period obstruction for the one-dimensional grid requirements. It extends (J5) to unrestricted ordered motion of the slit positions, then bounds the endpoint errors by canceling rounding errors in blocks. This supplementary result concerns the length for a prescribed energy grid and has a very small width coefficient.

For the same \(K,R\), [PACKED.md](PACKED.md) obtains both displayed inequalities with a double-logarithmic loss. Take \(A=\exp(100R)\), \(C=\exp(A^{100})\). When \(L\ge\exp(C^{20})\) one can use \(n=\lceil40000R\log L/\delta^2\rceil\). The proof bounds the minimum spacing of the adjusted grid using a local Dirichlet integral and applies clipping on this irregular grid.

**Other single-log coefficients [proved].** Let \(T=L+20\) for \(8\le L<4000\), and \(T=L\) for \(L\ge4000\). Then [RAMP.md](RAMP.md) gives
\[
 n=\lceil 20.25 T/\delta^2\rceil,\quad P=12\cdot10^6 n,\quad
 W_3(\delta)\ge .029\,\delta^2/T,\qquad
 \liminf_{\delta\downarrow0} L W_3(\delta)/\delta^2>.029239.
\]
These are the estimates for this particular construction. The liminf for the full supremum is infinite by the boxed double-logarithm bound above. This construction uses a linearly increasing sequence of allowed band lengths, a localized energy estimate and a tilted polynomial with a pole at zero. The cell has the same side bounds as above. On the constant grid [ASYMPTOTIC.md](ASYMPTOTIC.md) and [ENERGY.md](ENERGY.md) independently give limiting coefficients above .02621 via two estimates on the exponential moments.

**Reading order.** The independent proof in §§1–6 of this file gives all these exponents with a larger period and a smaller constant. For an exact periodic orbit with period linear in \(n\), use [PERIOD.md](PERIOD.md) §§1–3 after §3 above. Section 4 of PERIOD.md gives the bound with constant \(7.9\cdot10^{-6}\) using the elementary concentration estimate above. The improved concentration in [TILT.md](TILT.md) gives constant 0.00052. For constant .001, [SHORT.md](SHORT.md) refines the period and concentration estimates and changes the grid. The choices in [ENERGY.md](ENERGY.md) use the same period derivative and a new comparison problem for the exponential moments. Its §1 lists the specific parts needed of the other proofs. For the asymptotic improvement [RAMP.md](RAMP.md) then uses §§2 and 4 of ENERGY.md. The adjoint calculation in [POLE.md](POLE.md) combines these two notes with integration in place of sampling. All variants use the one-energy tensor argument of §6 above.

**Finite examples [proved by integer certificates].** See [example/CERTIFICATE.md](example/CERTIFICATE.md) for piecewise constant media with independent transfer-matrix proofs. For \(\delta\ge0.103834\), layers1920.json gives at least 0.00007770 with side between 6982 and 7750 midpoint wavelengths. For \(\delta\ge0.132256\), layers1152.json gives at least 0.00012410 with side between 3879 and 4432 midpoint wavelengths. For \(\delta\ge0.179423\), layers704.json gives at least 0.00032287 with side between 2686 and 3221. For \(\delta\ge0.217945\) the 400-gap example suffices for a gap of relative width at least \(0.00022509\) with a cubic cell between 1381 and 1725 midpoint wavelengths on each side. At \(\delta\ge0.248957\), layers400b.json gives at least 0.00075101. Starting at contrast .336891, layers230.json gives width at least .00129203 with side between 1019 and 1447. Two further examples give widths at least 0.00164646 for \(\delta\ge0.415954\) and 0.00270341 for \(\delta\ge0.485792\).

## 9. Obstructions [proved]

**Obstruction [proved].** For any \(V=v_1(x_1)+v_2(x_2)+v_3(x_3)\) with bounded measurable periodic summands in any orthonormal frame, every relative width is at most
\(\pi\sqrt{21}\,\delta^2/(8(1-\delta)^2)\), irrespective of the periods. See [SEPARABLE.md](SEPARABLE.md) for a self-contained proof of this class obstruction. For \(0<\delta\le10^{-60}\), [CAPACITY.md](CAPACITY.md) improves the upper bound to \(.122\delta^2\). [TRIPLE.md](TRIPLE.md) uses all three spectra to reduce .122 to .115 for \(0<\delta\le 2^{-10^{11}}\). [WEIGHTED.md](WEIGHTED.md) gives .102 for \(0<\delta\le 2^{-10^{17}}\) by distributing the enlargement among the three sets. In particular no power strictly below two can hold in that class. When \(\delta\le1/40\), I also prove there that each one-dimensional period must be at least \(10^{-3}\delta^{-2}\) actual midpoint wavelengths for any gap at all.

**One periodic plane and one periodic line [proved].** For \(V(x,y)=v(x)+U(y)\) on \(\mathbb R\oplus\mathbb R^2\) with real bounded measurable periodic summands and arbitrary orthogonal orientation, every relative width is at most \(10^7\delta^2\). This larger class allows arbitrary periodic variation within the plane. See [CHANNELS.md](CHANNELS.md). The proof also gives, for \(d=2,3\), a fixed periodic Schrödinger operator \(-\Delta+q\) with \(\|q\|_\infty\le\delta\le1/32\), and its spectral distance function \(D\), the estimate \(\int_{1/2}^{5/4} D(e)\,de\le40000\cdot25^{d-1}\delta^2\).

For general three-dimensional scalar media I obtain \(W_3(\delta)\le8000\delta^{3/2}\), using a compression of the plane-wave equations and an exact identity at its zero crossings. The proof is in [CROSSINGS.md](CROSSINGS.md). For a stronger asymptotic obstruction I obtain
\[
 W_3(\delta)\le10^{51}\delta^{8/5}(1+\log(1/\delta))^3
\]
by averaging pairs of compressed problems and estimating how many low-energy states are lost on reassembling them. See [AVERAGING.md](AVERAGING.md) and [TWOSCALE.md](TWOSCALE.md). A refinement using commutation of full-lattice convolution operators and a sequence of unitary transformations improves the asymptotic exponent to \(13/8\). Specifically, [NORMAL.md](NORMAL.md) gives
\[
                  W_3(\delta)\le10^{64}(1+\log(1/\delta))^6\delta^{13/8}.
\]

The strongest unrestricted bound uses a continuous cutoff in the difference of the free energies. See [DETUNING.md](DETUNING.md) for
\[
                  W_3(\delta)\le10^{70}(1+\log(1/\delta))^5\delta^{5/3}.
\]
It uses the general framework above and just the preliminary estimates of NORMAL.md.

**Dependence on the Fourier modes [proved].** [RECURSION.md](RECURSION.md) gives a different proof of the exponent \(5/3\) and a sharper obstruction if there is little Fourier power near the backscattering length. At a gap of midpoint \(\Lambda\), put
\[
 B=1+\left(\sum_{q\in\Gamma^*}\frac{|\widehat V(q)|^2}
       {\max(\delta,\big||q|/\sqrt\Lambda-2\big|)^{2/3}}\right)^{1/2}.
\]
Then every relative width satisfies \(b\le10^{150}(1+\log(1/\delta))^{12}\delta^2 B\). In particular, no exponent strictly below two can hold using media whose power within \(h\sqrt\Lambda\) of length \(2\sqrt\Lambda\) is bounded by \(C h^{2/3}\) for \(\delta\le h\le1\), with a common \(C\). This result allows any amount of low-frequency power consistent with the original contrast constraint.

**Joint obstruction [proved].** More generally let \(q\) denote transfers divided by \(\sqrt\Lambda\). Suppose the power on \(0<|q|\le h\) is at most \(C_0h^\alpha\) and the power on \(\big||q|-2\big|\le h\) at most \(C_2h^\beta\), for \(\delta\le h\le1\), with \(0\le\alpha\le1,\ \beta\ge0\). Then [PROFILE.md](PROFILE.md) gives
\[
 b\le10^{164}(3+C_0)^{1/(3-\alpha)}\sqrt{1+C_2}\,
 (1+\log(1/\delta))^{25/2}\delta^{2-\max(0,(1-\alpha)/(3-\alpha)-\beta/2)}.
\]
This rules out every exponent below two for \(\beta\ge2(1-\alpha)/(3-\alpha)\) with fixed constants, including \(\alpha=1,\beta=0\) regardless of power near length 2. The proof uses a trace estimate for the cost of clipping auxiliary compressions to small momentum cubes.

**Angular obstruction [proved].** Partition the transfers near length 2 first into radial groups at scales \(h=\delta,2\delta,4\delta,\ldots\), then into caps of radius \(\sqrt h\) in direction. With the conventions of [DIRECTIONAL.md](DIRECTIONAL.md), if \(m_{hi}\) are the masses in the individual caps then
\[
              b\le10^{250} L_1^{14}\delta^2\left(1+\sum_{h,i}\sqrt{m_{hi}}\right),
              \qquad L_1=1+\log(1/\delta).
\]
In particular, if a bounded number of caps suffices at each radial scale, no power below 2 is possible even with arbitrary total power near lengths 0 and 2. Directions within \(O(\sqrt h)\) of a uniformly bounded number of curves of bounded length give the exponent \(7/4\) up to logarithms. The proof tracks angular localization through the subdivision argument and estimates the remaining couplings by one free-energy denominator and a trace norm bound.

**Minimum period for general media [proved].** [LATTICE.md](LATTICE.md) uses that same singular value count and an oscillatory trace estimate to show that every lattice period vector, except zero, must have length at least
\[
 \max\{.03\delta^{-1/2},10^{-40}\delta^{-5/6}(1+\log(1/\delta))^{-5/2}\}
\]
midpoint wavelengths if \(0<\delta\le10^{-4}\) and there is any gap.

This leaves open the removal of the double logarithm and the unrestricted optimal exponent.
