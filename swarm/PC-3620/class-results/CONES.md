# Diffuse backscattering separated in angle from slow resonances

**Theorem 13 (proved).** In either 3D problem, take \(0<\delta\le1/2\) and the mid-gap variables of [NOTES.md](NOTES.md). Fix \(0<\alpha\le .01\), and set
\[
     h=10^{-12}\alpha^2,\quad A=10^5/h,\quad B=A^{100000},\quad
                                   Y=\log(2/\delta).
\]
Call a Fourier vector occupied if its coefficient is nonzero. Suppose that for every occupied pair \(q,Q\) with \(0<|q|<2h\) and \(\big||Q|-2\big|<2h\),
\[
                      |\hat q\cdot\widehat Q|\ge\alpha ,               \tag{F1}
\]
where hats on vectors mean unit direction. Then
\[
                          w\le B^{1000} Y^{100}\delta^2.              \tag{F2}
\]
For example the two indicated parts of the Fourier support may both lie in the double cone of half-angle \(30^\circ\) about an axis. They may contain arbitrarily many frequencies throughout these regions. There is no condition on the amplitudes other than the original pointwise bound on the profile. There is no restriction on the intervening frequencies or on the sizes or shape of the lattice cells.

**Idea.** In a direction in (F1) a low frequency makes a *nonresonant* transition because its component along that direction controls its length. A complex phase then absorbs the whole slow operator with a residual quadratic in the contrast, up to logs. Its imaginary part can be enormous, so replacing the waves by free waves in norm would fail. We prove an integral estimate for the matrix elements of the fast part between two such families of waves going in opposite directions. The phase that appears on equal spheres is **even** in the displacement away from tangency of the spheres. This gives smooth dependence on the transfer vector in the estimate. A separate spectral counting argument allows the phase construction to be used just on the angular patches where it is valid. All claims in F.1–F.7 are **proved**. All constants are enlarged to keep track of uniformity, including when \(\alpha\) is small.

## F.1. Reduction to a localized weighted interaction

Suppose (F2) fails and put \(t=w/256\). Thus \(w\le4\delta,\ Y>100,\ \delta<4B^{-1000}\) and \(t>B^{999}\delta^2 Y^{100}\). Use \(r=10\delta,\ b=h^2/1000,\ l=A^{-12}\), and exactly the shell, variables \(k,s,y\), rotations of the partition, and integrated measure \(\mathcal A\) from C.1–C.6 of [CURVED.md](CURVED.md). The retained momenta are \(p\in k+\Gamma^*\) with \(||p|^2-1|\le b\). The physical momenta will be \(p+s+y\). The total mass of \(\mathcal A\) is \((4\pi/3)(2\pi)^3/|\Omega|\) where \(|\Omega|\) is the physical cell volume. The size of this cell can be increased by taking a sublattice of periods, as we will do below. This only inserts zero Fourier coefficients. All estimates in C.1–C.6 needed below use \(t\) through \(\delta^2<t<\delta/16\) and the absence of spectrum for the full matrix. In fact the residual test in M.1 of [MULTISCALE.md](MULTISCALE.md) gives the stronger exclusion \((-4t,4t)\) for the full matrix \(H=F-\delta\mathcal V(s)\), with \(F_p=|p+s|^2-1+2(p+s)\cdot y\).

Split the profile \(V=U+V_m+\sum_\nu V_\nu\) by smooth Fourier multipliers as follows.

* \(U\) uses a radial cutoff equal to 1 at \(|q|\le h\), vanishing at \(|q|\ge2h\).
* Use another cutoff equal to 1 on \(\big||Q|-2\big|\le h\), vanishing for \(\big||Q|-2\big|\ge2h\). Split this part by a smooth angular partition into \(V_\nu\) supported within \(\alpha/10^5\) in chordal distance from occupied directions \(e_\nu\), with at most \(A^2\) pieces. We allow these individual terms to be complex. Their sum is real.
* \(V_m\) uses the remaining multiplier. All multipliers before applying them to \(V\) can be taken between 0 and 1. Choose even radial cutoffs so \(U,V_m\) are real.

These functions have supremum norms \(\le B\). We specify the cutoff estimates in F.2. Use \(D\) from C.1 with the full profile and let \(H_s\) denote the linearized matrix with only \(U\), still at the same \(s,y\). This subscript indicates the slow part. Within a cell all transfers are below \(h\), so its block diagonal is exactly \(D\). With \(R_D=(|D|+t)^{-1/2}\) and the notation (M8) we have
\[
 \mathcal A n\big(R_D(H_s-D)R_D\big)\le A^{60}Y^{80}\delta^2,\qquad
 \mathcal A n\big(R_D\delta\mathcal V_m(s)R_D\big)\le A^{12}Y^6\delta^2 .
                                                                    \tag{F3}
\]
For the first inequality use C.2–C.7's estimate of the slow part. The proof applies verbatim to the entries multiplied by the low cutoff and extended to \(|q|<2h\), since only the bounds on the squared Fourier sum, the collar probability, the closest-pair angle \(<.3\), and the Lipschitz bound 4 on \(\theta\mapsto\widehat{d\theta-q}\) and its inverse were used for these entries. All hold at \(2h\) here. The matrices providing the weights are unchanged. For the second inequality use (C3)'s estimate away from 2, namely (S13) and (S15) in [SECTORS.md](SECTORS.md). There is no trace norm contribution. This also handles nonsmooth \(V\).

First (C2)'s crossing estimate and the inertia comparison give
\[
 t/100\le\mathcal A N_{H_s}(-t,t)+8A^{60}Y^{80}\delta^2 .
\]
Indeed subtract the nonpositive count at \(-t\) from the strict count at \(t\), retaining the difference for \(H_s\) instead of setting it equal to zero in S.6. Next put \(R_s=(|H_s|+t)^{-1/2}\). Apply (M9) with references \(D,D\), actual matrices \(H_s,H_s\), and all nested projections equal to the identity. The hypotheses hold since \(\|H_s\|\le2b+\delta B+4r<1\). By (F3),
\[
             \mathcal A n(R_s\delta\mathcal V_m(s)R_s)
                                \le A^{65}Y^{82}\delta^2 .           \tag{F4}
\]
It remains to prove for each of the angular pieces a decomposition
\[
   \delta R_s\mathcal V_\nu(s) R_s=X_\nu+E_\nu,\qquad
        \|E_\nu\|\le A^{-4},\qquad
        \mathcal A\|X_\nu\|_{\rm HS}^2\le B^{500}Y^{20}\delta^2.       \tag{F5}
\]
This comparison will only use the slow matrix and the angular hypothesis. In particular we have dispensed with angular cell boundaries in the weights in (F5).

## F.2. Multipliers and phase estimates

Here are details on the uniform constants used below. We use cutoffs with a plateau and transition, with at least 50 continuous derivatives whenever that many are used. For example interpolate from 0 to 1 on \([0,1]\) with the normalized integral of \(z^{100}(1-z)^{100}\), continued constantly. Derivatives through order 50 are bounded by \(10^{500}\) by expansion (the normalizing denominator is at least \(.2(.24)^{100}\)). For the angular split above take a maximal \(\alpha/10^6\)-separated set of the occupied directions in the annulus and bumps in squared distance equal to 1 within this radius and 0 beyond twice the radius. The count follows by disjoint caps. Normalize by their sum where the sum is \(\ge1\), using a smooth positive replacement below 1. For example blend the sum with the constant 1 on \([1/2,1]\) using the same transition. This ensures the identities on the occupied frequencies. If there are no such directions, there is no term (F5). The radial cutoffs can likewise use squared distances in their respective ranges.

A compactly supported multiplier \(m\) on the unit scale, supported in \(|\xi|\le 8\), acts on bounded periodic profiles with norm \(\le10^8\max_{|\beta|\le4}\|\partial^\beta m\|_\infty\). This follows by integrating its inverse Fourier kernel absolutely, using four integrations by parts in a largest coordinate outside the unit ball. Periodization, or just applying the convolution to periodic functions, gives the same bound for any lattice and rescaling of the multiplier. We use \((2\pi)^{-3/2}\) as the unitary Fourier transform factor. This proves the bounds asserted in F.1, including the remainder by subtraction. The constants also apply to complex data.

Split \(U=U_{\rm very}+U_{\rm reg}\) by a cutoff equal to 1 below \(\delta^6\) and 0 above \(2\delta^6\) for the very slow part, using it directly on \(V\). Thus
\[
  \|U_{\rm very}\|_\infty\le B,\qquad
             \|\nabla U_{\rm very}\|_\infty\le B\delta^6 .
\]
Fix a term in (F5), write \(e=e_\nu\), and use a continuous momentum variable \(p\) in the following phase estimates, distinct from the discrete label of F.1. On
\[
         .9<|p|<1.1,\qquad
     \min(|\hat p-e|,|\hat p+e|)<\alpha/3 ,
\]
put
\[
   \psi(x,p)=\delta\sum_{q\ne0}
       \frac{\widehat{U_{\rm reg}}(q)e^{i q\cdot x}}{2p\cdot q+|q|^2}
      =c(x,p)+i\Phi(x,p).                                          \tag{F6}
\]
This is a finite sum, evaluated only on its nonzero coefficients. Its real part \(c\) is even in \(p\) and its imaginary part \(\Phi\) odd. With \(\beta=B^{5}\delta Y\),
\[
 \max_{|\lambda|\le24}
 \left(\|\partial_p^\lambda c\|_\infty+
           \sum_{1\le|\sigma|\le2}
                     \|\partial_x^\sigma\partial_p^\lambda\psi\|_\infty\right)
                              \le\beta .                            \tag{F7}
\]
There is no estimate here on the undifferentiated imaginary part. To see (F7), write \(D_x=-i\nabla_x\). The phase solves
\[
            (D_x^2+2p\cdot D_x)\psi=\delta U_{\rm reg}.
\]
Pairing \(q\) and \(-q\), the real-part multiplier before \(\delta\) is \(|q|^2/(|q|^4-4(p\cdot q)^2)\). This and the multipliers after one or two spatial derivatives are of order zero or better at low frequency. More explicitly, use a smooth even cutoff in \((e\cdot\hat q)^2\) equal to 1 for \(|e\cdot\hat q|\ge\alpha\) and 0 for \(|e\cdot\hat q|\le .8\alpha\), allowed by (F1). On its support \(|p\cdot q|\ge .4\alpha |q|\). Separate into at most \(30Y\) dyadic annuli by subtracting two consecutive rescalings of a plateau cutoff. After rescaling \(q=\rho q_0,\ .5\le|q_0|\le2\), divide numerator and denominator by the same power of \(\rho\). In the differentiated symbols the denominators then come from \(2p\cdot q_0\pm\rho |q_0|^2\), bounded away from zero by \(\alpha/4\). All derivatives through order 4 in \(q_0\) and 24 in \(p\) are bounded by \(B\) per annulus. The kernel estimate proves (F7).

For use also in F.6, we record the slack in the large constants. In smooth cutoffs the inverse length scales used for momentum and its square are bounded by \(A^{10}\) even after the angular normalization, where sums have at most \(A^2\) terms. Derivatives of a reciprocal through order \(n\le 50\) can be bounded by the product rule on \(f(1/f)=1\), or by the Taylor expansion of the reciprocal in \(f-f_0\) through order \(n\). In these operations one may use \(10^{500} A^{20j}\) for derivatives of order \(j\ge1\) of the unnormalized bumps, and \( (10^{1000} A^{50})^{j+1}\) after normalization. These follow by counting at most \(50!2^{100}\) terms for a composition in one direction, with a further \(10^{100}\) sufficient for mixed coordinates here. The same bounds hold on the rescaled annuli. For the rational functions above and in F.6, the smooth unit directions are obtained by normalization of vectors of length at least \(1/2\), and the additional denominators have modulus \(\ge \alpha^2/100\) in rescaled variables. The same product bounds, with \(10^{2000}A^{100}\) in place of \(10^{1000}A^{50}\), suffice through total order 30, including the cutoffs. These numbers are smaller than \(B\). We will also use \(B\) to absorb fixed numerical constants in integration by parts and sums in dimensions at most 6.

## F.3. A local Fourier transform on a large cell

We give two elementary bounds used for the phase operators. A kernel from momentum to position of the form
\[
       (2\pi)^{-3/2}\exp(i x\cdot p+i\phi(x,p))a_1(x,p)
\]
can be restricted to any set of \(x\)'s. Suppose the amplitude is supported in \(|p|\le4\) in the interior of the region of phase definition, and the norms of its \(p\)-derivatives through order 6 are \(\le C_1\). Suppose for \(1\le|\lambda|\le7\)
\[
    |\partial_p^\lambda(\phi(x,p)-\phi(x',p))|\le (1/10)|x-x'|.
\]
Then the transform has \(L^2\) norm at most \(B C_1\). Indeed the kernel times its adjoint has decay
\[
                       B C_1^2(1+|x-x'|)^{-6}.                    \tag{F8}
\]
Outside distance 1 differentiate in a largest coordinate of \(x-x'\) in the momentum integral, dividing each time by \(i\) times the corresponding phase derivative. Its modulus is at least \(.4|x-x'|\), and the ratios of its next six derivatives to that modulus are bounded by 1. Six integrations by parts give (F8). At distance \(\le1\) use just the volume. For these estimates even \(10^{30}\) in place of \(B\) in (F8) suffices, by the product rule for six derivatives. Both absolute integral bounds on the kernel now give the operator bound by Cauchy–Schwarz. With an extra factor of amplitude bounded through six derivatives by \(C_2(1+|x-x'|)\), the same argument gives the kernel bound with \(B C_1^2 C_2(1+|x-x'|)^{-5}\). These proofs apply to matrices of at most three components. They do not need derivative bounds in \(x\) of the amplitude.

Take a smooth even radial cutoff in \(||p|^2-1|\), equal to 1 within \(b/4\) and zero beyond \(b/2\). Multiply by angular cutoffs supported within \(\alpha/100\) of \(e\) or \(-e\), respectively, and equal to 1 within \(\alpha/1000\). Write the scalar functions as \(\theta_\pm\), bounded by 1 with derivatives through order 24 bounded by \(B\). Let \(P(p)=I\) in the scalar case and \(P(p)=I-\hat p\hat p^{\mathsf T}\) in the vector case. Use \(L^2\) on the physical cell with **unnormalized** volume and quasi-momentum \(k+s+y\), so the cell Fourier basis has normalization \(|\Omega|^{-1/2}\).

Choose an integer multiple of the given lattice of periods whose shortest nonzero length is \(>100R,\ R=1/t\). Use this enlarged cell from the outset in F.1. Take a smooth real partition \(\sum_j\chi_j^2=1\) with \(\chi_j\) supported on balls of radius \(R\), with bounded overlap, at most \(10^5|\Omega|/R^3\) balls, and derivatives through order 2 bounded by \(B R^{-n}\) in order \(n\). For example take a maximal \(R/4\)-separated set of centres on this Euclidean torus, bumps equal to 1 on the radius \(R/4\) balls and supported in the radius \(R\) balls, normalized by the square root of the sum of squares. Volume comparison with the disjoint \(R/8\) balls gives both the count and overlap \(\le 10^4\). Each ball has a Euclidean lift, and intersecting balls have a unique relative translation for overlap. Outputs supported there are extended to the cell space by the quasi-periodic convention.

For either sign define \(\mathcal T_j\) from continuous momentum to that ball by
\[
  (\mathcal T_j f)(x)=(2\pi)^{-3/2}\chi_j(x)
        \int e^{i p\cdot x+\psi(x,p)}\theta_\pm(p)P(p) f(p)\,dp,
       \qquad x\text{ in the chosen lift}.                         \tag{F9}
\]
Use \(L^2\) of the support of \(\theta_\pm\) for each input, with one or three components. Write \(\mathcal T\) for their row operator from the orthogonal sum. We claim
\[
  \|\mathcal T\|\le B^{10},\qquad
  \|\mathcal T\mathcal T^*-\theta_\pm^2(D_x)P(D_x)\|
                               \le B^{20}(\beta+t).                 \tag{F10}
\]
The first follows from (F7), (F8) and bounded overlap. \(p\)-derivatives of \(e^c\) through order 6 cost at most 2 since \(\beta\) is small. For the second, first remove \(\psi\) in the kernel for the product of each transform with its adjoint. Interpolate from 0 to \(\psi\) and differentiate the interpolated integrand. The new multiplier is
\[
       c(x,p)+c(x',p)+i(\Phi(x,p)-\Phi(x',p)).
\]
It is bounded through six \(p\)-derivatives by \(4\beta(1+|x-x'|)\) by (F7). The version of (F8) with this extra factor and bounded overlap give a norm cost at most \(B^{15}\beta\). For the remaining free kernel compare with the periodized inverse Fourier kernel of \(\theta_\pm^2 P\), using the same quasi-periodic factors. This periodization formula follows by integrating against each quasi-periodic exponential. The free kernel decays as in (F8). For any two points on the cover, the sum of \(\chi_j(x)\chi_j(x')\), using the **same lift** of a ball for both points and summing over all lifts, differs from 1 by at most \(10^5 B |x-x'|/R\). This follows from the partition identity at \(x\) and the derivative bound on the bumps extended by zero. Thus the difference of the kernels has the two absolute integral bounds \(\le B^{15}/R\), since the absolute values of the periodization factors equal 1 and the cell integral unfolds. This proves (F10). There is no requirement that the phase itself be small on the balls.

## F.4. Graph and spectral weight estimates

Let \(J_0\) embed the retained coefficients into this cell, isometrically. In Maxwell use the frames of M.1 at \(p+s\) followed by the shortest rotations to the physical \(p+s+y\). Here \(p\) denotes a discrete shell label. Its range projection is \(P(D_x)\) times the scalar projection onto the retained modes. Write \(T=J_0^*\mathcal T\) and, on the input spaces of (F9), use the diagonal real operator
\[
                  F_*|_j(p)=|p|^2-1-\delta U_{\rm very}(x_j),
\]
where \(x_j\) is the centre of the lifted ball. We prove
\[
     \|H_s T-T F_*\|\le B^{50} t,\qquad
       \|(|F_*|+t)^{1/2} T^* R_s\|\le B^{60}\sqrt Y.               \tag{F11}
\]

Before compression apply \(-\Delta-1-\delta U\) to (F9) and subtract \(\mathcal T F_*\). The product rule and (F6) leave the multipliers
\[
       \chi_j\left((D_x\psi)\cdot(D_x\psi)
                     -\delta[U_{\rm very}(x)-U_{\rm very}(x_j)]\right)
           +2 D_x\chi_j\cdot(p+D_x\psi)+(D_x^2\chi_j) ,
\]
with the other factors of the integral in (F9) unchanged. By (F7), the norm of the resulting row operator is at most
\[
         B^{25}(\beta^2+\delta^7/t+t)\le B^{30}t                      \tag{F12}
\]
using (F8) on each ball and bounded overlap. In particular, if \(F_{00}\) denotes multiplication by \(|p|^2-1\) on the input spaces, then
\(\|(-\Delta-1)\mathcal T-\mathcal T F_{00}\|\le B^{32}\delta\).

Outside the kept shell the free absolute detuning is at least \(.9b\) whereas \(\|F_{00}\|\le b/2\). Project this last inequality onto the outside and use the triangle inequality, giving an outside norm of \(\mathcal T\) bounded by \(3 B^{32}\delta/b\). In Maxwell the retained longitudinal part is bounded by twice the divergence norm. In that derivative the leading factor vanishes by \(p^{\mathsf T} P(p)=0\), so (F7)–(F8) and the cutoff derivatives give an operator bound \(B^{20}(\beta+t)\). Consequently
\[
                      \|(I-J_0J_0^*)\mathcal T\|\le B^{35}\delta Y.
\]
This part can only enter the projection of (F12) through the potential, costing \(\le B^{36}\delta^2Y\). Finally replacing the physical compression by \(H_s\) costs at most \((r^2+6\delta r B)B^{10}\) by the frame bounds in S.2. This proves the first estimate of (F11).

For the second take the adjoint estimate on vectors \(f\) with \(|H_s|\le u\), \(u\ge t\). Then \(\|(|F_*|+t) T^*f\|\le 3B^{50}u\|f\|\). Cauchy–Schwarz with \(\|T^* f\|\le B^{10}\|f\|\) gives a bound \(2 B^{30}\sqrt u\,\|f\|\) after applying only the square root. Split \(|H_s|\) into dyadic pieces with outer radii \(t,2t,\ldots\) through 1, including \([0,t]\) first. Apply this inequality to \(R_s f\) on each piece and sum using Cauchy–Schwarz and the bound \(4Y\) on the number of pieces. This gives (F11).

## F.5. The interaction of two balls, away from the smallest radial scales

For the two signs write \(R_\pm^*=(|F_{*,\pm}|+t)^{-1/2}\), where the superscript star on these two weights is just a label. We show
\[
 \big\|R_+^*\,\mathcal T_+^* V_\nu \mathcal T_-\,R_-^*\big\|_{\rm HS}^2
                           \le B^{120}Y^{10}|\Omega|.                \tag{F13}
\]
The squared norms add over ordered pairs of input balls. For intersecting balls use overlapping Euclidean lifts. Changing the lift only multiplies the momentum variables by phases of modulus one since \(\psi\) and \(V_\nu\) are periodic. Put \(m(x)=\chi_j(x)\chi_{j'}(x)V_\nu(x)\) on the overlap, extended by zero. We may sum \(\|m\|_{L^2(\mathbb R^3)}^2\) over all pairs to get exactly \(\|V_\nu\|_{L^2(\Omega)}^2\le B^2|\Omega|\). We only need a scalar kernel, since the factors \(P(p)P(p')\) have squared Hilbert–Schmidt norm at most 3. Up to a constant of modulus \(\le1\) the kernel before the radial weights is
\[
  \theta_+(p)\theta_-(p')\!
       \int m(x)e^{-i(p-p')\cdot x+\overline{\psi(x,p)}+\psi(x,p')}\,dx .
                                                                    \tag{F14}
\]
Use the dyadic decomposition with indices \(L,J=t,2t,\ldots\) up to the first value \(\ge1\) on the two absolute detunings \(|F_*|\) for this pair. On each piece the product of squared weights is at most \(4/(LJ)\).

Suppose first \(L\ge\delta\). Fix \(p'\). Regard (F14) as \(S^*m\) in \(p\), i.e. the adjoint of a transform with phase \((p-p')\cdot x+\Phi(x,p)-\Phi(x,p')\) and the indicated real amplitudes. We use the transform on \(\mathbb R^3\) here. With \(D_x=-i\nabla_x\) its norm is bounded by \(B^{10}\) and it obeys
\[
 \begin{split}
   \|[(D_x+p')^2-1]S-S(|p|^2-1)\|&\le B^{20}\delta Y,\\
   \|(D_x\cdot e) S-S[(p-p')\cdot e]\|&\le B^{20}\delta Y .
 \end{split}                                                         \tag{F15}
\]
These follow from (F7)–(F8) by differentiation under the integral. At least one spatial derivative hits a phase correction in each leftover term. They apply on the whole domain in \(p\), using the same cutoffs.

Let \(\Lambda_L\) be the input projection for the \(L\)-piece. For \(G_{p'}(D_x)=|(D_x+p')^2-1|\), the first inequality gives
\[
                 \|(G_{p'}(D_x)+L) S\Lambda_L\|\le B^{25} Y L ,
\]
using \(\big||p|^2-1\big|\le L+B\delta\) on the piece. Here the absolute value costs nothing in the term without \(L\) by the spectral theorem. By taking adjoints, the squared norm of \(\Lambda_L S^*m\) is at most
\[
           B^{50}Y^2\int \frac{L^2|\widehat m(q)|^2}
                             {(L+||q+p'|^2-1|)^2}\,dq .             \tag{F16}
\]
Use this for the Fourier part of \(m\) at \(|q|\ge1/4\). At each fixed radius \(d=|p'|\) the integral over its directions of the weight in (F16) is at most \(50L\). Indeed the signed expression is \(|q|^2+d^2-1+2d|q|z\) at spherical height \(z\) and \(d\ge.9\). The \(J\) range has radial volume \(\int d^2\,dd\le 4J\).

For the remaining Fourier part with \(|q|<1/4\), the second estimate of (F15) gives \(\|\mathbf1_{|D_x|<1/4}S\|\le 2 B^{20}\delta Y\). In fact the multiplier \((p-p')\cdot e\ge1\) on the input, and \(D_x\cdot e\) has norm at most \(1/4\) on the output projection, so the same separation argument as in F.4 applies. This costs at most \(100 B^{40}\delta^2 Y^2 J\|m\|_2^2\) after integrating the other variable. We conclude that the squared integral of (F14) on this radial pair is bounded by \(B^{55}Y^2 L J\|m\|_2^2\). The case \(J\ge\delta\) follows by exchanging the variables, changing \(e\) to \(-e\), and conjugating.

## F.6. Opposite directions on two thin spheres

The remaining case has \(L,J<\delta\). Fix both radii \(d=|p|,\ d'=|p'|\). They obey
\[
                   |d-1|+|d'-1|\le 4B\delta .
\]
We will bound the squared integral of (F14) against the two surface measures by \(B^{100}\|m\|_2^2\), uniformly in these radii.

Set \(q=p-p'\), \(u=\hat q\) and use the azimuth of the component perpendicular to \(q\). The product of surface measures becomes
\[
                        \frac{d d'}{|q|}\, d^3q\, d\omega .           \tag{F17}
\]
Here the numerator is the product of the two radii. To verify this, first use \(d^3p\,d^3p'=d^3p\,d^3q\), then cylindrical coordinates in \(p\) as in (S7). The volume factor at fixed \(q\) is \(d(|p|^2)d(|p-q|^2)d\omega/(4|q|)\). This suffices for the subsequent radial integrations. The endpoint sets have surface-product measure zero.

Put
\[
 z=\sqrt{\frac{(d+d')^2-|q|^2}{4d d'}},\qquad c_0=\sqrt{1-z^2}.
\]
On the support we have \(|u-e|<\alpha/30,\ 0\le z<\alpha/30\), by the two angular cutoffs. In fact \(z=|\hat p+\hat p'|/2\). With \(v=v(u,\omega)\) the unit perpendicular direction from the azimuth, set
\[
  a=|q|=\sqrt{(d+d')^2-4d d' z^2},\quad b_1=\frac{2d d' z c_0}{a},
 \qquad p=\frac{a^2+d^2-d'^2}{2a}u+b_1 v,\quad p'=p-a u .
\]
These formulas are smooth in \(d,d',u,z\) also for signed \(z\) in the enlarged patch \(|u-e|,|z|<\alpha/15\). Use a smooth frame for \(v\) by orthogonally projecting a fixed unit vector perpendicular to \(e\) into \(u^\perp\), normalizing, and taking the cross product with \(u\). The expressions for \(p,p'\) at \(d=d'=1\) are \(p_0=c_0u+zv,\ p'_0=-c_0u+zv\). The corresponding phase difference is
\[
          \phi(x,q)=\Phi(x,p_0)-\Phi(x,p'_0)
                       =\Phi(x,c_0u+zv)+\Phi(x,c_0u-zv).             \tag{F18}
\]
Here \(\omega,d,d'\) are fixed. This is an even function of \(z\), and its dependence on \(q\) is smooth up to the boundary \(|q|=d+d'\). We need the following explicit derivative control on an open neighborhood across that boundary
\[
                  \max_{|\lambda|\le7}
                   |\partial_q^\lambda\nabla_x\phi|\le B^{10}\delta Y
                                                                    \tag{F19}
\]
on \(|u-e|\le\alpha/20,\ |z^2|\le(\alpha/20)^2\), including negative values of the expression for \(z^2\).

To see this directly, for each nonzero slow vector \(q_0\) in (F6) the imaginary part uses, up to a fixed scalar factor, the sum of the two reciprocals \(1/(2p\cdot q_0\pm|q_0|^2)\). In (F18) replace the pair with the same sign in the denominator by
\[
      \frac{2a_0}{a_0^2-4z^2(v\cdot q_0)^2},\qquad
               a_0=2c_0 u\cdot q_0\pm |q_0|^2 .
\]
Thus there is no differentiation of a square root at zero. Using the angular multiplier of F.2, \(|u\cdot q_0|\ge.75\alpha |q_0|\), so the denominator is bounded below by \(\alpha^2 |q_0|^2\) throughout the enlarged region in (F19). The dyadic estimate of F.2 applies with one spatial derivative, also through seven \(q\)-derivatives since \(z^2\) itself is smooth in \(q\). This proves (F19). Multiply the output of the transform with phase \(x\cdot q+\phi(x,q)\) by a smooth cutoff in \(q\) equal to 1 on the needed \((u,z^2)\) range and supported where (F19) holds. By (F8), or its adjoint, the resulting map from \(L^2_x\) to \(L^2_q\) has norm at most \(B^{10}\), uniformly in \(\omega,d,d'\).

It remains to control the change from the actual radii to (F18). Write
\[
          E(x,u,z)=\Phi(x,p)-\Phi(x,p')-\phi(x,q)
\]
with \(q=a u\) as above. On the overlap of the balls fix a point \(x_0\). The factor \(\exp(-i E(x_0,u,z))\) has modulus 1 and depends only on the output, so it costs nothing. For the rest **use \(u,z\) as coordinates, before differentiating**. By (F7), smoothness of the displayed formulas for \(p,p'\), and the mean-value bound first in \(d,d'\) and then in \(x\),
\[
  \|\partial_{u,z}^{\le 5}(E(x,u,z)-E(x_0,u,z))\|_\infty
                       \le B^{15}\delta^2 Y R<1 .                   \tag{F20}
\]
The coordinates on \(u\) here are its two perpendicular components relative to \(e\), and all formulas stay inside the cones of (F6) on the enlarged patch \(|u-e|,|z|<\alpha/15\). The smallness is the reason we used balls at the gap scale and only these radial pieces.

Consequently the remaining factor in (F14), with the \(x\cdot q+\phi\) phase removed and the indicated output-only factor discarded, admits a separated expansion
\[
                  \sum_j f_j(u,z)\,a_j(x),\qquad
                      \sum_j\|f_j\|_\infty\|a_j\|_\infty\le B^{20}.     \tag{F21}
\]
Indeed it is the product of the two cutoffs and
\(\exp(c(x,p)+c(x,p')-i(E(x,u,z)-E(x_0,u,z)))\). It has derivatives through order 5 in the three local coordinates bounded by \(B^{10}\) using (F7), (F20). Multiply by another smooth cutoff to the enlarged coordinate patch and expand in a Fourier series on \([-1,1]^3\), extending by zero. Four integrations by parts in a largest coordinate give a summable bound \(B^{15}(1+|j|)^{-4}\) for the coefficients. In (F21) the substitution of the actual \(u,z\) in terms of \(q\) costs nothing in supremum norm. Differentiating the error in \(q\) instead could introduce a singularity.

Apply the transform estimate following (F19) separately to \(a_j m\), multiply the output by \(f_j\), and sum by the triangle inequality. Since \(|q|\ge1\), (F17) and the \(2\pi\) azimuth length now prove the claimed \(B^{100}\|m\|_2^2\) estimate. Integrating both radii costs at most \(16 LJ\) since their volumes are bounded as in F.5. With F.5 this proves (F13) by including the weights and summing over at most \((4Y)^2\) pairs of radial pieces and then the spatial overlaps.

## F.7. Assembly

Fix \(\nu\), let \(\Theta_\pm=\theta_\pm^2(D_x)P(D_x)\), and denote the physical momenta of a contributing pair by \(\xi,\xi'\). By the shell and the two displacements,
\[
       ||\xi|^2-1|,\ ||\xi'|^2-1|\le2b,\quad
       |\xi-\xi'|>2-2h,\qquad
       |(\xi+\xi')/2|^2\le 3h .
\]
The last bound is the parallelogram identity. Since \(\widehat{\xi-\xi'}\) is within \(\alpha/10^5\) of \(e\), both angular cutoffs are on their plateaus, using \(5\sqrt h+\alpha/10^5<\alpha/1000\). We have
\[
 \begin{split}
   \|\mathcal V_\nu(s)-J_0^* V_\nu J_0\|&\le6r B,\\
   \|\mathbf1_{\{||D_x|^2-1|\ge b/4\}}J_0 R_s\| &\le 8/b .
 \end{split}                                                       \tag{F22}
\]
The first estimate uses the frame changes of F.4. For the second, the kinetic energy in the embedded space agrees with \(F\) up to \(|y|^2\). Thus
\(\|(D_x^2-1)J_0 R_s\|\le1+(\delta B+r^2)/\sqrt t\le2\).
It follows that
\[
   \|\delta R_s J_0^*(V_\nu-\Theta_+ V_\nu\Theta_-)J_0 R_s\|
                                   \le 16\delta B/(b\sqrt t).
\]
Indeed we can first insert just the angular and polarization cutoffs at no cost by the entrywise support and transversality. Inserting each radial cutoff then costs the bound from the second inequality in (F22) on one side and \(1/\sqrt t\) on the other.

Now replace each \(\Theta_\pm\) by \(\mathcal T_\pm\mathcal T_\pm^*\) as in (F10). This costs at most \(B^{60}\delta(\beta+t)/t\) in the last weighted norm. Including the frame change, the total error bound is
\[
              6\delta rB/t+16\delta B/(b\sqrt t)+B^{60}\delta(\beta+t)/t
                                                    \le A^{-4}.
\]
This uses the failure assumption in F.1. The resulting matrix is
\[
 X_\nu=\delta R_s T_+
       \left(\mathcal T_+^* V_\nu \mathcal T_-\right) T_-^* R_s .
\]
Insert a weight from (F13) and its inverse on each side inside this product. By (F11) on the outside factors and (F13) on the middle,
\[
                \|X_\nu\|_{\rm HS}^2\le B^{360}Y^{12}\delta^2|\Omega|.
\]
Integrating cancels the cell volume, which proves (F5).

Set \(X=R_s\delta\mathcal V_m(s)R_s+\sum_\nu X_\nu\). The full perturbation \(R_s(H_s-H)R_s\) differs from \(X\) by an operator of norm at most \(A^{-2}\). This implies
\[
                       N_{H_s}(-t,t)\le 8 n(X).
\]
To check it without any symmetry requirement on the individual terms, intersect the sign subspaces for \(R_s(H_s\mp4t)R_s\) with the right singular subspace of \(X\) at singular values \(\le1/2\). The codimension is at most \(4 n(X)\). On that subspace the absolute perturbation of the quadratic form is at most \(1/2+A^{-2}\). For the minus shift every eigenvalue \(d<t\) of \(H_s\) gives \((d-4t)/(|d|+t)\le-1\), and for the plus shift every \(d>-t\) gives \((d+4t)/(|d|+t)\ge1\). Subtract the two inertia counts as in S.6 using the full exclusion in F.1. This proves the inequality, including possible endpoint equalities for the full matrix.

Since \(n(X)\le 2 n(R_s\delta\mathcal V_m(s)R_s)+2 A^2\sum_\nu\|X_\nu\|_{\rm HS}^2\) by (M8) and Cauchy–Schwarz, we obtain from F.1
\[
        t/100\le 8A^{60}Y^{80}\delta^2+
                 16 A^{65}Y^{82}\delta^2+16 A^4 B^{500}Y^{20}\delta^2.
\]
This contradicts \(t>B^{999}\delta^2Y^{100}\) and proves (F2).

## F.8. Tests and limitation

**Numerical.** The tests use larger frequency scales and much smaller safety factors than the proof for floating point resolution. See scripts and outputs with the following stems.

* cone_phase tests the phase equation, differentiated multipliers, even continuation at tangency and the anchored phase error, including frequencies so slow that the imaginary part exceeds 5900. In the sample the anchored errors were below .009.
* cone_operator uses finite Fourier maps, a three-component transverse projection and FFT differentiation to test the graph and norm bounds, the one-radius estimates and the equal-radius transform including reflection. The largest residual divided by \(\delta^2\) was below .084, and the weighted norms were below 1.001. I increased the grid from 16 to 28 to remove aliasing in the Laplacian check. It also tests the Jacobian on a spherical cap.
* cone_assembly tests (F22), the two count comparisons, the cutoff errors and the factored Hilbert–Schmidt inequality using finite matrices. The largest ratio in the last test was below .685. The earlier tests for the sector and curved-cell arguments apply to F.1.

**Limitation (proved about this method).** The denominator in (F6) can vanish at a tangential slow resonance without (F1). In particular if \(p\) is a unit vector and \(\hat q\cdot p=-|q|/2\) with \(q\ne0\), the equation in F.2 has no periodic Fourier solution at this \(p\) when that coefficient of \(U_{\rm reg}\) is nonzero. This is an obstruction to this diagonal phase ansatz. It leaves open whether resonances in many directions can change the exponent.
