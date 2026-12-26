# Weak two-dimensional scalar media

**Proved, computer assisted on the lower side.** I obtain \(W_2(\delta)\asymp\delta^{4/3}\) as \(\delta\downarrow0\), with explicit lower bound \(1.35\cdot10^{-4}\delta^{4/3}\) for \(0<\delta\le 10^{-17}\) and \(.033\delta^{4/3}\) for \(0<\delta\le e^{-10^8}\). The medium uses rounded chords of a regular polygon and bounded products of trigonometric polynomials. The main difficulty is controlling extra interactions caused by the scalar multiplication operator. Two finite parts of that argument use reproducible integer certificates. An independent analytic upper proof compares the equation with transport in many directions, using an exceptional subspace of small dimension per unit area. I also prove a square-law obstruction for all separable media and a stretched exponential obstruction for a bounded number of Fourier modes.

## Main theorem (proved)

Let \(0<\delta\le 1/2\). Take any real measurable \(V\) on \(\mathbb R^2\), periodic for a full-rank lattice, with \(|V|\le1\). For
\[
           -\Delta u=\lambda(1+\delta V)u
\]
we consider bounded open intervals \((\lambda_-,\lambda_+)\) disjoint from the spectrum, with \(0<\lambda_-<\lambda_+\) both in the spectrum. Write \(\lambda_{\rm mid}=(\lambda_-+\lambda_+)/2\) and \(w=(\lambda_+-\lambda_-)/\lambda_{\rm mid}\). Then \(W_2(\delta)\) is the supremum of \(w\) over \(V\), the lattice, and such gaps, with value 0 for an empty supremum. A wavelength means \(2\pi/\sqrt{\lambda_{\rm mid}}\). Logarithms are natural unless a base is indicated.

There is no degeneracy in the scalar definition that needs correction. With the relative width in the question, the lower construction proves
\[
 W_2(\delta)\ \ge\ \delta^{4/3}
          \max\!\left(1.35\cdot10^{-4},
               \frac{.0044}{(\log(1/\delta))^{2/3}}\right),
                         \qquad 0<\delta\le 10^{-17}.
\]
Set \(\ell=\log(1/\delta)\). For \(\ell\ge20\log 10\) we can raise .0044 to .009, for \(\ell\ge56\) to .0098 and for \(\ell\ge76\) to .0127. For \(\ell\ge18000\) we get \(W_2(\delta)\ge .0176\delta^{4/3}\), and for \(\ell\ge10^8\) we get \(W_2(\delta)\ge .033\delta^{4/3}\). Use
\[
 K=\begin{cases}
    8.5\sqrt\ell, &17\log 10\le\ell<56,\\
    8\sqrt\ell, &56\le\ell<76,\\
    7.8\sqrt\ell, &76\le\ell<900,\\
    155, &900\le\ell<1500,\\
    28, &1500\le\ell<18000,\\
    6.1, &18000\le\ell<10^8,\\
    3.75,&\ell\ge10^8
    \end{cases}
\]
and let \(N\) be the smallest integer congruent to 1 modulo 4 at least \((K/\delta)^{2/3}\). A square period in **wavelengths** has side
\[
 10^6(N/\pi)^2\sqrt{\lambda_{\rm mid}},\qquad
  1/\sqrt{1+\delta}\ \le\sqrt{\lambda_{\rm mid}}\le 1/\sqrt{1-\delta}.
\]
The unscaled gap contains 1. This is a period and can be much larger than a primitive period.

[The proof guide](guide.md) gives the ideas behind the two arguments. The optional [typeset copy](Gaps.pdf) collects these notes and the proofs below.

**Lower proof.** The seven linked files below are parts of these notes. The two integer verifications are independent of \(N\) and \(\delta\). No computation on an exponentially large cell is required for the proof of existence.

1. The spectral conventions used in the main proof are in §1.1 below.
2. [The polygon construction](polygon.md) gives the second term above, already implying every power \(p>4/3\). Its uniform weighted spectral estimate holds for every list of vertex phases. A sum of two vertex momenta acts by a shift. If one vertex is the label of the input, this preserves the offset and implements exactly a prescribed angular matrix. The proof keeps the additional interactions between low energies and bounds the rest by a weighted norm.
3. [The angular matrix](angle.md) and [the chord certificate](chord_certificate.md) prove the spectral gap and the comparison for additional chords. Their exact checks are in `scripts/primary.py` and `scripts/chords.cpp`. The comparison (A5) has little slack. The cutoffs in its verification are especially large near the halfway direction.
4. [The bounded product](bounded_product.md) and [the three-shift count](triples.md) give the first term, removing the logarithm. The product keeps the prescribed polynomial at degree one. The estimates handle every higher degree and the physical supremum simultaneously. For \(\ell\ge56\) the last section specifies the medium and period. It uses §6 of the polygon proof for \(56\le\ell<76\), the original polygon for \(76\le\ell<900\) and the product for \(\ell\ge900\).

5. For \(20\log 10\le\ell<56\) the [sharper annular counts](annulus.md) replace some estimates in §6 of the polygon proof. For \(17\log 10\le\ell<20\log 10\) the [last range extension](range17.md) uses \(J=3+|d|\), a nearly isometric angular lift, and the medium \(V=-h^2(P-.007)/\delta\). Both refinements use the same two integer verifications. They can be skipped for the asymptotic result.

**Upper proof (proved).** Unrestrictedly, for an absolute implied constant,
\[
                           W_2(\delta)=O(\delta^{4/3}).
\]
Thus \(4/3\) is the smallest possible power even if a lower bound were only required on a sequence tending to zero. I do not specify the upper constant numerically.

1. [The sector argument](universal.md), §§1–3, gives the trace and transport preliminaries. The remaining sections give a shorter independent bound of order \(\delta^{4/3}\log^2(2/\delta)\), already sufficient for optimality of the exponent.
2. [The sharp estimate](sharp.md) gives the argument without logarithmic losses, using [corrected tests](gauge.md) and [estimates of the interactions](interaction.md). The tests at higher energies use a coarser angular grid. A phase correction handles the low spatial frequencies. For long shifts, at nearly opposite directions, a common transport operator on the potential gives a spectral projection count.

**Additional consequences (proved).** A [two-material construction](disks.md) attains \(w\ge8\cdot10^{-6}\delta^{4/3}\) for \(0<\delta\le 10^{-17}\), with \(V=\pm1\), equal areas, and one material consisting of identical disjoint circular disks. Their radii and separation stay bounded below in wavelengths as \(\delta\to0\).

[Several prescribed gaps](multiple.md) can coexist in one medium, even with the identical disks and two material values above. Given any fixed finite list of positive distinct energies, all sufficiently small contrasts admit a medium with a distinct gap about each energy, every width bounded below by a positive multiple of \(\delta^{4/3}\). The constants and contrast threshold in this supplement depend on the list.

[The state count](density.md) in the window \([1-g,1+g]\) is asymptotic to \(g/(2\pi)\) per unit area, uniformly as \(g\to0\) and \(g/\delta^{4/3}\to\infty\). It also gives the upper bound on widths without periodicity.

[The complexity estimates](complexity.md) show that for a gap of relative width at least \(c\delta^{4/3}\), for fixed \(c>0\) and sufficiently small \(\delta\), one needs at least \(c_1\delta^{-2/3}\) Fourier modes and cell area at least \(c_1\delta^{-2}\) square wavelengths, where \(c_1>0\) depends on \(c\). [A sparse construction](sparse.md) gives the lower bound with the logarithmic denominator using \(O(\delta^{-2/3}\ell^{10/3})\) modes.

[An optional shorter period](warp.md), using a [variable angular grid](warp_angular.md), gives the full width order with square side \(O(\delta^{-4/3+\epsilon})\) in wavelengths for some \(\epsilon>0\). The improvement in period is qualitative. The proof of the main theorem with explicit parameters is independent of this variant.

The subsequent sections of this file give independent results on separable media and class obstructions. No seed result is assumed for the coupled construction.

## 1. Statements and spectral conventions

**Proved.** Write \(w\) for the relative width of an individual gap and \(W_{\rm sep}\) for the restricted supremum over \(V(x,y)=v_1(x)+v_2(y)\) in some orthonormal coordinates. No smoothness, period bound or complexity restriction is imposed on these two functions.

**Theorem 1 (proved).** With \(L=\log(2/\delta)\), \(0<\delta\le1/2\),
\[
  4\cdot10^{-7}\frac{\delta^2}{L}\ \le\ W_{\rm sep}(\delta)
      \ \le\ 12000\delta^2,\qquad W_2(\delta)\ge W_{\rm sep}(\delta).
\]
In the construction put \(m=\lceil 10^5 L/\delta^2\rceil\), \(P=10^{10}m^8\). The cell is a square of side \(P\) in coordinates where the gap contains 1. Its side in the requested wavelengths is
\[
    \frac{P\sqrt{\lambda_{\rm mid}}}{2\pi}\in
    \left[\frac{P}{2\pi\sqrt{1+\delta}},\frac{P}{2\pi\sqrt{1-\delta}}\right]
    \ \subset (0,P/4).
\]
This is a period, with no assertion of primitivity. In particular every fixed power \(p>2\) is attained as a lower bound with an explicit constant. Indeed \(L\le (2/\delta)^{p-2}/(e(p-2))\).

**Shorter periods and improved lower constant (proved).** [A second separable construction](comb.md) gives
\[
    W_{\rm sep}(\delta)\ge
       \frac{.192\delta^2}{(1+\delta)(201+36L)}
                    \ge 7\cdot10^{-4}\,\delta^2/L.
\]
Here take \(m=\lceil(200+36L)/\delta^2\rceil,\ P=2\cdot10^8m\) and the same wavelength conversion. It deforms the spectral endpoints to make the flow periodic. Conversely, if a separable medium has any gap, then each coordinate period in wavelengths is at least \(5\cdot10^{-8}\delta^{-2}\) for \(0<\delta\le10^{-4}\).

**All contrasts (proved).** In particular the lower estimate with the optimal power can be made explicit even for \(0<\delta\le1/2\), with a much smaller constant,
\[
                  W_2(\delta)\ge 6.1\cdot10^{-12}\delta^{4/3}.
\]
For \(\delta\le10^{-17}\) use the main theorem. For \(10^{-17}<\delta<e^{-25.682}\) use the same example at contrast \(\delta_*=10^{-17}\), multiplying its \(V\) by \(\delta_*/\delta\), so the period and gap are unchanged. For \(\delta\ge e^{-25.682}\) use the second separable construction with the period just given. Writing \(t=17\log10,\ a=25.682\), the ratios to \(\delta^{4/3}\) in the last two ranges are at least
\[
     .0044\cdot t^{-2/3}\exp(4(a-t)/3),\qquad
        \frac{.192\exp(-2a/3)}{1.001(201+36(a+\log 2))}
\]
both larger than the stated constant. In the last range \(\delta^{2/3}/((1+\delta)(201+36L))\) increases with \(\delta\) by differentiation.

**Theorem 2 (proved).** For any real periodic medium in the question, in terms of its Fourier coefficients normalized by the cell volume,
\[
 w\le 16\delta^2 \left(\sum_q\sqrt{|\widehat V(q)|}\right)^4.
 \tag{1}
\]
The informative case is when the sum is finite. For at most \(n\) coefficients the bound is \(16 n^3\delta^2\), regardless of the lattice and of the locations of the modes. For a fixed bound on their number we also give a stretched exponential bound in §7. These results hold for *all* cells in wavelength units.

**Theorems 3 and 4 (proved in [shell.md](shell.md)).** Measure reciprocal vectors in units of \(\sqrt{(1+\delta\widehat V(0))\lambda_{\rm mid}}\). For every gap for which the nonconstant modes are confined to a radial interval of radius \(h^2\) about 2, and with sum of the absolute normalized interaction coefficients at most \(h^2\) in every arc of length \(h\), one has \(w\le3\cdot10^8 h^3\log_2(2/h)\) for \(0<h\le1\). This includes the usual grating count at \(h=C\delta^{2/3}\), subject to the precise conditions there. With no restriction on angular mass, and also allowing arbitrarily slow modes, we get \(O(\delta^{3/2})\) if every mode satisfies \(|q|\le C\sqrt\delta\) or \(\big||q|-2\big|\le C^2\delta\).

### 1.1 Spectral facts used throughout (proved)

In \(L^2(\rho\,dx)\), \(\rho=1+\delta V\), take \(T=\rho^{-1}(-\Delta)\) on \(H^2(\mathbb R^2)\). It is self-adjoint. Indeed the weighted norm is equivalent to the ordinary norm, and testing the adjoint on compactly supported smooth functions shows that its domain consists only of functions with distributional Laplacian in \(L^2\), hence in \(H^2\) by Fourier transformation. Symmetry gives the converse. For \(H=-\Delta-\delta V\) in ordinary \(L^2\), comparing the infima of the residual-to-norm ratios on this common domain gives
\[
 (1-\delta)\operatorname{dist}(1,\sigma(T))\le
   \operatorname{dist}(1,\sigma(H))\le
 (1+\delta)\operatorname{dist}(1,\sigma(T)).
 \tag{2}
\]
In fact \((T-1)u=\rho^{-1}(H-1)u\). For self-adjoint operators the infimum of the ratio is the spectral distance, by the multiplication representation (restrict to a small spectral neighborhood for the upper estimate).

For each \(b>0\) a plane wave of squared momentum \((1-\delta^2)b\) has pointwise residual for \(T-b\) at most \(\delta b\) times its modulus. Multiply by \(\chi(x/R)\) for any nonzero smooth compactly supported cutoff and let \(R\to\infty\). The terms where derivatives hit the cutoff cost \(O(R^{-1})\) in the ratio. Thus the spectrum meets \([b(1-\delta),b(1+\delta)]\). This supplies positive spectrum below and finite spectrum above any spectral hole about 1 and gives \(w\le 2\delta\) at any midpoint. For a gap containing 1 this also gives the side bounds above and in Theorem 1. Indeed \(w\le 2\delta\) and \(\lambda_-<1<\lambda_+\) give \(1/(1+\delta)\le\lambda_{\rm mid}\le1/(1-\delta)\). For upper bounds we dilate space by \(\sqrt{\lambda_{\rm mid}}\), so the midpoint is 1, the new coefficient is \(V(x/\sqrt{\lambda_{\rm mid}})\), and \(w=2\operatorname{dist}(1,\sigma(T))\). For lower bounds, if \((1-r,1+r)\) is free of spectrum then its containing gap has relative width at least \(2r\) by monotonicity in the endpoint ratio.

We use the following separation fact for real bounded \(Q_1,Q_2\),
\[
 \sigma(-\Delta+Q_1(x)+Q_2(y))= S_1+S_2,\qquad
 S_j=\sigma(-d^2/dx^2+Q_j).
 \tag{3}
\]
Here is a domain justification. Take the tensor product of the two spectral multiplication representations. On finite sums of products of \(H^2\) functions the multiplier by the sum of the spectral variables agrees with the displayed differential operator. This set is a core for the differential operator. Indeed the bounded terms do not change graph norm equivalence, and in Fourier space one first truncates to bounded boxes and then approximates in \(L^2\) there by sums of rectangle indicators, where the \(H^2\) weight is bounded. Hence the two self-adjoint operators coincide. The essential range of the sum is the closure of the sum of the two essential ranges since the measure is a product. The closure is redundant since both spectra are closed and bounded below. This argument applies to measurable coefficients.

For the functional analysis here and below I use K. Pankrashkin, [*Spectral theory of differential operators*, Oldenburg 2022](https://uol.de/f/5/inst/mathe/personen/konstantin.pankrashkin/spec22/spectral-2022-lectures.pdf), Theorem 1.37 and Proposition 1.39 (Fourier transformation), Proposition 2.7 and Theorem 3.8 (multiplication and spectral representation), Corollary 3.17 (residual estimate), and Theorem 4.13(i) (bounded real perturbations of the free Laplacian). I opened the numbered statements. All uses of the spectral representation are in separable Hilbert spaces.

## 2. Opening a comb of gaps (proved)

The idea is to remove slightly more than half of each interval of length \(h\) in **both** factors. The remaining points up to the required energy are then close enough to \(h\mathbb Z\) that adding the spectra misses a neighborhood of a half-integer multiple of \(h\). There are two quantitative issues. The trace formula on a whole finite-gap torus permits order-one amplitudes. Also the translation flow need not be periodic. We will choose a *periodic* straight line in Abel coordinates whose potential has small amplitude at every point and which follows true finite-gap potentials locally.

### 2.1 Finite-gap input (proved)

Fix an integer \(m\ge2\) and set
\[
 h=(m-1/2)^{-1},\qquad c_j=(j-1/2)h,\quad a=3h/10,\quad
 J_j=(c_j-a,c_j+a),\qquad S=[0,\infty)\setminus\bigcup_{j=1}^m J_j.
 \tag{4}
\]
In particular \(c_m=1\). Write \(\mathbb T=\mathbb R/(2\pi\mathbb Z)\), \(\phi\in\mathbb T^m\) and
\[
 \begin{gathered}
 \mu_j=c_j+a\cos\phi_j,\qquad
 D_j(t)=\prod_{k\ne j}\operatorname{sgn}(j-k)\sqrt{(t-c_k)^2-a^2}
 \quad(t\in\overline J_j),\\
 X_j(\phi)=2\sqrt{\mu_j}\,\frac{D_j(\mu_j)}{\prod_{k\ne j}(\mu_j-\mu_k)}.
 \end{gathered}
\]
The \(X_j\) are smooth and strictly positive. Define
\[
 Q(\phi)=2\sum_j(c_j-\mu_j)=-2a\sum_j\cos\phi_j.
\]
For every solution \(\phi'=X(\phi)\),
\[
   \sigma(-d^2/dx^2+Q(\phi(x)))\subset S.                         \tag{5}
\]
This is the finite case of Binder, Damanik, Goldstein and Lukic, [*Almost periodicity in time of solutions of the KdV equation*](https://arxiv.org/pdf/1509.07373), v1, §2 and Proposition 4.2. I opened that result and its conditions (1.13) and (4.2). The gaps are finite in number at positive mutual distances and positive distance from the bottom, and the spectrum prescribed in (4) is a union of nondegenerate closed intervals and a half-line. These facts verify both conditions. Their \(E=0\), \(E_j^\pm=c_j\pm a\), \(Q_1=Q\), \(\Psi=X\), and they give equality in (5).

Here is also an independent argument for the inclusion, spelling out the part of seed B, Lemma F, used here. This proof avoids a boundary-value issue at the moving zeros \(\mu_j(x)\). Let
\[
 F(z,x)=\prod_j(z-\mu_j(x)),\qquad
 \mathcal R(z)=z\prod_j((z-c_j)^2-a^2),\qquad U(x)=Q(\phi(x)).
\]
The equations give \(F_x(\mu_j,x)^2=-4\mathcal R(\mu_j)\), so \(\mathcal R+F_x^2/4=FG\) for a monic polynomial \(G\) of degree \(m+1\). Differentiation gives
\(F_x(F_{xx}/2-G)=FG_x\). Away from the isolated turning times, \(F_x\) does not vanish at any zero of \(F\), so \(F\) divides \(F_{xx}/2-G\). Comparison of leading coefficients, then continuity at turning times, gives
\[
 \mathcal R=FF_{xx}/2-F_x^2/4+(z-U)F^2.                         \tag{6}
\]
Indeed the coefficient of \(z^{2m}\) gives \(-2\sum c_j=-2\sum\mu_j-U\).

For \(\Im z>0\) set \(b^2=-\mathcal R(z)\), using one analytic branch. Direct differentiation using (6) gives a basis of solutions of \(-f''+Uf=zf\),
\[
 f_\pm(x)=F(z,x)^{1/2}\exp\left(\pm b\int_0^x\frac{dt}{F(z,t)}\right),
 \qquad f_+f_-=F,\qquad f_+'f_--f_+f_-'=2b.
\]
For each fixed nonreal \(z\), \(|F|\) is bounded above and below by positive constants on the line. On each half-line there is a nonzero square-integrable solution. For instance impose Dirichlet data at \(n\to+\infty\) and normalize the initial vector at 0 to norm one. Integrating \((\Im(\bar f f'))'=-(\Im z)|f|^2\) up to \(n\) bounds the squared norm by \(1/(2\Im z)\). Take a converging subsequence of initial data and pass to every compact interval. The same reasoning applies to the left. A square-integrable solution tends to zero along with its derivative at that end. Indeed \(f''\in L^2\) there, and cutting off near the finite endpoint and using the Fourier characterization of \(H^2\) gives this assertion (an \(H^1\) function on the line tends to zero by uniform continuity and integrability of its square). Two such solutions are linearly dependent by the Wronskian. A combination \(\alpha f_++\beta f_-\) with both coefficients nonzero tending to zero would force \(|f_\pm|\) bounded at that end since their product is bounded. Their derivatives would be bounded as well by the formulas, contradicting the nonzero Wronskian of this combination with \(f_+\). Thus one basis solution decays at each end, different ones by self-adjointness.

The resolvent kernel is the product of the left and right solutions evaluated at the smaller and larger arguments, divided by the Wronskian with sign chosen for derivative jump \(-1\). Indeed on compactly supported data this gives an \(L^2\) solution with second derivative in \(L^2\). Its diagonal is \(\pm F/(2b)\), and the two first derivatives in the first argument at the diagonal are \(\pm F_x/(4b)\) plus or minus \(1/2\), by the displayed formulas. The sign choice for fixed \(z\) is common to all diagonal points. On compact intervals of \(\mathbb R\setminus S\), \(-\mathcal R>0\). As \(z\) approaches from above, these diagonal Cauchy data stay bounded and their imaginary parts tend uniformly to zero on bounded spatial sets, for either sign. Propagating the differential equation from the diagonal gives the same conclusion for the full kernel on compact spatial sets (the integral equation on each fixed bounded interval has uniformly convergent successive approximations). This step requires no division by \(F\) at the real limit.

For any real compactly supported test function the imaginary part of its diagonal resolvent matrix element therefore tends uniformly to zero on such an energy interval. Integrate in the real part of \(z\). In the spectral representation the integrand is the spectral integral of \(\epsilon/((t-\Re z)^2+\epsilon^2)\) with \(\epsilon=\Im z\). Its energy integral tends to \(\pi\) at each interior \(t\) and is bounded by \(\pi\). Hence the spectral measure there is zero. Density and complex linearity of the spectral projection give (5).

### 2.2 Linearizing the flow with estimates (proved)

Write \(p_i(t)=\prod_{k\ne i}(t-c_k)\) and use the map \(\mathcal A:\mathbb R^m\to\mathbb R^m\) with \(\mathcal A(0)=0\) and derivative
\[
 A_{ij}(\phi)=\sqrt{c_i/\mu_j}\ p_i(\mu_j)/D_j(\mu_j).             \tag{7}
\]
This is well defined by integrating each column from 0 to \(\phi_j\) and summing the results, since column \(j\) depends only on \(\phi_j\). The degree \(m-1\) interpolation formula at the \(\mu_j\), applied to the leading coefficient of \(p_i\), gives
\[
       AX=\nu,\qquad \nu_i=2\sqrt{c_i}.
\]
Indeed the leading coefficient is \(\sum_j p_i(\mu_j)/\prod_{k\ne j}(\mu_j-\mu_k)=1\).

For \(t_1<\cdots<t_m\) put \(\mathcal D(t)=\prod_{j<k}(t_k-t_j)\). By polynomial evaluation,
\[
 \det A=\left(\prod_j\sqrt{c_j/\mu_j}\right)
          \frac{\mathcal D(c)\mathcal D(\mu)}{\prod_j |D_j(\mu_j)|}>0.    \tag{8}
\]
For example the determinant of \(p_i(\mu_j)\) is a constant times \(\mathcal D(\mu)\), with the constant obtained at \(\mu=c\) where the matrix is diagonal. The signs in \(D_j\) cancel those signs. Any matrix obtained by independently averaging each column over its variable has positive determinant by multilinearity and (8). This applies to the matrix \(\bar A\) of full-period averages, and to the matrix of segment averages writing \(\mathcal A(\phi)-\mathcal A(\psi)\) as that matrix times \(\phi-\psi\). For a zero length segment use the column at the common point. Thus \(\mathcal A\) is injective. Also
\[
 \mathcal A(\phi+2\pi n)=\mathcal A(\phi)+2\pi\bar A n,\quad n\in\mathbb Z^m.
\]
Since \(\mathcal A(\phi)-\bar A\phi\) is bounded and \(\bar A\) invertible, \(\|\mathcal A(\phi)\|\) tends to infinity with \(\|\phi\|\), so the image of \(\mathcal A\) is closed. It is open by local invertibility. Consequently \(\mathcal A\) is a diffeomorphism, also on the quotient from \(\mathbb T^m\) to \(\mathbb R^m/(2\pi\bar A\mathbb Z^m)\). In particular the pullback of uniform measure on the latter torus has density proportional to (8) in \(\phi\).

In maximum norm, with induced row-sum matrix norm,
\[
         \|A\|_\infty\le5m^2,\qquad \|A^{-1}\|_\infty\le16m^4.   \tag{9}
\]
For the first estimate, \(1\le p_j(\mu_j)/D_j(\mu_j)\le e^{.45}<2\). The log of this product is bounded by
\(\tfrac12\sum_{k\ne j}(9/40)|j-k|^{-2}\le.45\) using
\((a/|\mu_j-c_k|)^2\le 9/(49|j-k|^2)\),
\(-\log(1-u)\le u/(1-u)\) and \(\sum_{r\ge1}r^{-2}\le2\).
The ratio \(|p_i(\mu_j)/p_j(\mu_j)|\le1\) and
\(\sqrt{c_i/\mu_j}\le\sqrt{5m}\).
Interpolation at the \(c_i\) and at the \(\mu_j\) gives
\[
 (A^{-1})_{ji}=
 \sqrt{\mu_j/c_i}\,
 \frac{D_j(\mu_j)}{\prod_{k\ne j}(\mu_j-\mu_k)}
 \frac{\prod_{k\ne j}(c_i-\mu_k)}{\prod_{k\ne i}(c_i-c_k)}.        \tag{10}
\]
To verify, interpolate \(p_\ell\) at the \(\mu_j\) and evaluate at \(c_i\). The first product ratio in (10) is bounded in absolute value by
\[
 \prod_{k\ne j}\left(1+\frac{.3}{|j-k|-.6}\right)
   \le \exp(1.5(1+\log m))\le5m^{1.5}.
\]
The last ratio is at most \(\exp(.6(1+\log m))\le 2m^{.6}\), by factors \(1+.3/|i-k|\) for \(k\ne i,j\) and the factor \(.3/|i-j|\) as an upper bound for the unmatched ratio if \(i\ne j\). Together with \(\sqrt{\mu_j/c_i}\le\sqrt{2m}\), summing proves (9). In particular the inverse map on the covering space is globally \(16m^4\)-Lipschitz.


## 3. A short enough orbit with small amplitude (proved)

### 3.1 Concentration on the correct torus (proved)

Choose an initial point uniformly in the flat \(\mathcal A\) coordinates, and denote the resulting measure on \(\phi\) by \(\mathbb P\). We claim
\[
     \mathbb P(|Q|>u)\le 6m\exp(-m u^2/18)\qquad(u>0).             \tag{11}
\]
It matters here that the \(\phi_j\) are dependent. Remove the factor \(\prod_j \mu_j^{-1/2}\) from the density in (8), renormalize and call the new law \(\mathbb P_0\). The ratio of the maximum to the minimum of the removed factor is
\[
       \prod_{j=1}^m\sqrt{\frac{j-.2}{j-.8}}
       \le 2\exp\left(.3\sum_{j=2}^m(j-1)^{-1}\right)\le 3m.
\]
Thus \(\mathbb P\le3m\mathbb P_0\). Under \(\mathbb P_0\) the operation of reversing the indices and adding \(\pi\) to each angle preserves the density and negates \(Q\), so \(\mathbb E_0 Q=0\).

We give the bounded-differences proof for this law. The only multi-site term in the density is \(\prod_{j<k}(\mu_k-\mu_j)\). In the conditional law at site \(i\), changing the value at \(j\ne i\) multiplies the density, up to normalization, by a ratio of distances from \(\mu_i\) to the old and new \(\mu_j\). With \(r=|i-j|\), the ratio of the largest to smallest such multiplier is bounded by
\[
   \frac{(rh)^2}{(rh-2a)(rh+2a)}=(1-.36/r^2)^{-1}.
\]
Indeed the variation of the logarithm is the integral of \(1/(x-y)^2\) over the rectangle between the two \(x\) values and the two \(y\) values, largest for the full two intervals.

If the likelihood ratio lies between \(l\) and \(u\) with \(l\le1\le u\) and \(u/l\le B\), total variation distance (supremum over events) is at most \((\sqrt B-1)/(\sqrt B+1)\le(\log B)/4\). To see this, the expectation of the positive part of the ratio minus 1 is bounded by its chord bound \((u-1)(1-l)/(u-l)\), maximized by \(u=Bl\), \(l=1/\sqrt B\), with the constant case immediate. Consequently the conditional variation is at most
\[
 C_{ij}=\frac{.36}{4(1-.36)r^2},\qquad C_{ii}=0,\qquad
 \max_j\sum_i C_{ij}\le9/16=:\alpha.                             \tag{12}
\]

Reveal the variables in order. For given past values, changing the current revealed value changes the conditional expectation of \(Q\) by at most \(4a/(1-\alpha)<3h\). Here are details of propagation to the remaining variables. Start a coupling of the two conditional laws on the remaining \(s>0\) sites, for instance independent. Pick a uniform one of those sites and resample it in each system from the one-site conditional given all the others. Couple the resamplings to agree except with probability the total variation distance, using the common minimum of the two densities and the residuals. This preserves each marginal law. By telescoping over changed inputs the new disagreement probability at site \(i\) is bounded by \(\sum_j C_{ij}\mathbf 1_{\{\text{different at } j\}}\), including the one fixed differing site. If \(D\) is the expected count of disagreements on the remaining sites, the update gives at most
\[
       (1-(1-\alpha)/s)D+\alpha/s.
\]
Iteration gives limsup at most \(\alpha/(1-\alpha)\). The difference of expectations is bounded at every iteration by \(4a(1+D)\), which proves the claim. When \(s=0\) it follows directly.

The successive conditional expectations of \(Q\) thus give centered increments of conditional range at most \(3h\). A centered variable of range \(b\) has log moment generating function at \(t\) at most \(b^2t^2/8\). Its second derivative is a variance under exponential tilting, bounded by \(b^2/4\) by comparison to the midpoint of the range. Conditioning successively, exponentiating and optimizing in \(t\) gives
\[
        \mathbb P_0(|Q|>u)\le 2\exp(-2u^2/(9mh^2)).
\]
Since \(h\le2/m\), the bound for the tilt proves (11).

### 3.2 Rounding the velocity (proved)

Set \(P=10^{10}m^8\). Choose \(n\in\mathbb Z^m\) by rounding each component of \(P\bar A^{-1}\nu/(2\pi)\) to a nearest integer. Put
\[
 \widetilde\nu=2\pi\bar A n/P,\qquad
 \widetilde\phi(x)=\mathcal A^{-1}(\theta+\widetilde\nu x),\qquad
 Q_P(x)=Q(\widetilde\phi(x)).
\]
Here \(\theta\) is a lift of a point on the flat torus. The resulting function is smooth, real and \(P\)-periodic. We have
\[
 \|\widetilde\nu-\nu\|_\infty\le 5\pi m^2/P,\quad
 \|\widetilde\nu\|_\infty\le 3,\quad
 \|Q_P'\|_\infty\le 48m^4
\]
by (9) and \(2am\le.8\), the latter also bounding the Lipschitz constant of \(Q\) for maximum norm.

For uniform \(\theta\), at every fixed \(x\), \(\widetilde\phi(x)\) modulo \(2\pi\) has law \(\mathbb P\), by translation invariance. On a uniform mesh in one period with spacing \(1/(100m^5)\) there are \(10^{12}m^{13}\) points. With \(u=40\sqrt{\log m/m}\), (11) bounds the probability of exceeding \(u\) anywhere on this mesh by
\[
           6\cdot 10^{12}m^{14-1600/18}<1\quad(m\ge2).
\]
No independence in \(x\) is required. Choose one good \(\theta\). Between mesh points one loses at most \(.48/m\), giving
\[
                     \|Q_P\|_\infty\le41\sqrt{\log m/m}.            \tag{13}
\]
Always \(|Q_P|\le2am\le.8\) as well.

For each \(y\in\mathbb R\), the function
\[
 U_y(x)=Q(\mathcal A^{-1}(\theta+\widetilde\nu y+\nu(x-y)))
\]
is an exact potential of (5). On every interval \(|x-y|\le R=10^4m\),
\[
 |Q_P(x)-U_y(x)|\le 16m^4 R\cdot 5\pi m^2/P < h/1000.             \tag{14}
\]
The comparison is restarted at \(y\) and holds across any number of choices of fundamental domain since the lifts were used. \(Q_P\) need not itself solve the finite-gap equations.

## 4. Spectral stability and the gap (proved)

Put \(S_P=\sigma(-d^2/dx^2+Q_P)\). We show
\[
       E\in S_P,\quad E\le3\quad\Longrightarrow\quad
       \operatorname{dist}(E,S)\le h/100.                        \tag{15}
\]
Take an \(H^2\) approximate eigenvector \(f\) of norm 1 and residual at most \(1/R\). Integration by parts gives \(\|f'\|_2^2\le3+.8+1/R\le4\). Use \(\chi(t)=\cos^2(\pi t/2)\) on \([-1,1]\), zero outside, and \(\chi_y(x)=\chi((x-y)/R)\). The first derivative is continuous at the joins, and \(\|\chi'\|_2/\|\chi\|_2\le2,\ \|\chi''\|_2/\|\chi\|_2\le6\) by integration. In \(L^2(dy\,dx)\) one has \(\|\chi_y f\|=\sqrt R\|\chi\|_2\). Expanding the residual of \(\chi_y f\) and using the triangle inequality in this same space bounds its norm divided by \(\sqrt R\|\chi\|_2\) by
\[
 R^{-1}+2\cdot2\cdot2/R+6/R^2<10/R.
\]
Hence there exists \(y\) with \(\chi_y f\ne0\) and residual ratio at most \(10/R\). By (14) replacing \(Q_P\) with \(U_y\) costs at most \(h/1000\) in the ratio. Use (5) and \(10/R+h/1000<h/100\) to get (15).

The choice of grid in (4) now matters. Suppose \(E,E'\in S_P\) with \(|E+E'-1|<h/16\). Both are at least \(-.8\) by the pointwise bound, hence less than 3. By (15) they are at least \(-h/100\) and at most \(1+h/16+h/100\). Each lies within \(h/100\) of a point of \(S\) in \([0,1+.1h]\). All such points of \(S\) are within \(.2h\) of \(h\mathbb Z\), including at the bottom. This follows by removing the middle \(60\%\) of the grid intervals, the last removed interval being centered at 1. Thus \(E+E'\) is within \(.42h\) of \(h\mathbb Z\), impossible because \(1=(m-1/2)h\) and \(.42+1/16<.5\). In particular
\[
                       \operatorname{dist}(1,S_P+S_P)\ge h/16.
\]

Take \(m\) as in Theorem 1 and define
\[
                \delta V(x,y)=-Q_P(x)-Q_P(y).
\]
Since \(m\le2\cdot10^5 L/\delta^2\) and \(L\ge\log4\), \(\log m\le 12L\) (use \(\log L\le L\)). From (13), \(|\delta V|\le 82\sqrt{12/10^5}\,\delta\le\delta\). Now (2) and (3) give a hole about 1 of radius \(h/(16(1+\delta))\), and the full gap has relative width
\[
            w\ge \frac{h}{8(1+\delta)}\ge h/12\ge
                   4\cdot10^{-7}\,\delta^2/L.
\]
This proves the lower bound, with cell size as in §1.


## 5. Why separation cannot beat the square law (proved)

### 5.1 Mean distance to a Hill spectrum (proved)

Let \(q\) be a real bounded periodic potential on the line of period \(l>0\), of mean zero and norm \(\eta=\|q\|_\infty\le1/16\). Put \(\Sigma=\sigma(-d^2/dx^2+q)\). The estimate we need, uniform in \(l\), is
\[
          \int_{1/5}^{4/5}\operatorname{dist}(t,\Sigma)\,dt\le700\eta^2.
          \tag{16}
\]
The case \(\eta=0\) is immediate by Fourier transformation.

Use the monodromy of \(-f''+qf=zf\) on \((f,f')\). It is entire in \(z\) by the convergent iterated-integral series on a finite interval and has determinant 1 by the Wronskian. Let
\[
          \gamma(z)=l^{-1}\log\max\{|\lambda|:\lambda
                            \text{ a monodromy eigenvalue}\}.
\]
It is continuous, nonnegative and harmonic wherever positive, as the logarithm of the modulus of a locally analytic simple multiplier divided by \(l\). A unit modulus multiplier gives a bounded Bloch solution \(f\) and bounded derivative. Integration by parts over one period forces \(z\) real. Cutoffs on growing intervals, using the positive periodic mean of \(|f|^2\), show \(z\in\Sigma\). Consequently \(\gamma\) is harmonic in the upper and lower half-planes and in every open disk disjoint from \(\Sigma\). Only this implication of the multiplier criterion is needed. For growth, use coordinates \((f,f'/k)\) with \(k=\sqrt{|z|+\eta}\). The coefficient matrix has norm at most \(k\), giving \(\gamma(z)\le k\) by the differential norm inequality.

Define \(U(z)=\gamma(z)-\Im\sqrt z\) in the upper half-plane, taking the square root with positive imaginary part. Its continuous boundary values are \(\gamma(t)-\sqrt{(-t)_+}\). For \(z_\pm=\pm1+i\), the upper half-plane Poisson formula gives
\[
 U(z_+)-U(z_-)=\int_\mathbb R \frac{4t}{\pi(4+t^4)}
                       \big(\gamma(t)-\sqrt{(-t)_+}\big)\,dt.      \tag{17}
\]
For clarity, this use of the formula follows from the disk mean value property applied to \(U(x+iy(1+w)/(1-w))\) on \(|w|=r<1\). As \(r\uparrow1\), growth is bounded by a constant times \(1+|1-e^{i\theta}|^{-1/2}\) for \(r\ge1/2\). Thus passage to the boundary is valid, and \(t=x-y\cot(\theta/2)\) gives density \(y/(\pi((t-x)^2+y^2))\). Subtraction yields (17).

We bound the left side to second order. At either point take \(b=\sqrt{-z}\) with \(\Re b>.45\). There is a periodic solution to
\[
        w'+2bw=q-w^2,\qquad \|w\|_\infty\le2\eta.
\]
Indeed invert the left side by integrating from \(-\infty\) with kernel \(e^{-2bs}\) for \(s\ge0\). The resulting map on the indicated ball in periodic \(L^\infty\) takes values of norm at most \((\eta+4\eta^2)/(2\Re b)\le2\eta\), and its Lipschitz constant is at most \(4\eta/(2\Re b)<.28\). Iterating gives the solution, absolutely continuous locally. The exponential with logarithmic derivative \(b+w\) is a Bloch solution with growing multiplier. Write \(\langle\cdot\rangle\) for the period average. Then
\[
      \gamma(z)=\Re(b+\langle w\rangle),\qquad
      2b\langle w\rangle=-\langle w^2\rangle,\qquad
      |U(z_\pm)|\le 2\eta^2.
\]
Here \(|b|>1\) and \(\Re b=\Im\sqrt z\).

For \(t=-s\), \(s>\eta\), one has \(\gamma(-s)\le\sqrt s\). Indeed \(f''=(s+q)f\) has strictly positive monodromy entries and both diagonal entries greater than 1 by integrating the two solutions with standard initial vectors. Thus the larger eigenvalue has a positive eigenvector, directly by the quadratic formula. Its solution is positive with positive derivative over one period, so \(p=f'/f\) is periodic with \(\langle p\rangle=\gamma(-s)\). Averaging \(p'+p^2=s+q\) gives \(\langle p^2\rangle=s\). This proves the inequality. The contribution of \(t<-\eta\) to (17) is therefore nonnegative. Over \(-\eta\le t<0\), \(\gamma(t)\le\sqrt{2\eta}\), so the contribution is bounded below by \(-\eta^2\sqrt{2\eta}/(2\pi)\). On \(t>0\) the integrand is nonnegative, with the kernel greater than \(1/20\) for \(1/5\le t\le4/5\). We conclude
\[
                 \int_{1/5}^{4/5}\gamma(t)\,dt\le100\eta^2.
\]

To turn growth into distance, take \(t\in[1/5,4/5]\) and \(d=\operatorname{dist}(t,\Sigma)>0\). Plane waves and the residual bound give \(d\le\eta\). On any circle centered at \(t\) of radius \(0<r<d\), write \(z=x+iy\). For the multiplier of modulus \(e^{-l\gamma(z)}\) write its solution as \(f(s)=e^{-\gamma(z)s}g(s)\). Now \(g,g'\) have unit-modulus quasi-periodicity. Integration by parts of
\[
       -g''+2\gamma g'+(q-\gamma^2)g=zg
\]
over the period gives
\[
       \|g'\|_2^2\le(x+\gamma^2+\eta)\|g\|_2^2,\qquad
       |y|\le2\gamma\sqrt{x+\gamma^2+\eta}.
\]
Here the real part of \(\int\bar g g'\) vanishes. Thus \(\gamma(z)\ge |y|/4\), using \(x<.9,\ |y|<.07\) and treating \(\gamma>1\) directly. By harmonic averaging on the circle, \(\gamma(t)\ge r/(2\pi)\). Send \(r\uparrow d\), use \(2\pi<7\) and integrate to obtain (16).

### 5.2 Application (proved)

For a separable coefficient assume the summands are measurable. Boundedness of the sum makes them essentially bounded up to constants by fixing typical sections. A period translation \((a,b)\) gives \(v_1(x+a)-v_1(x)=v_2(y)-v_2(y+b)\) almost everywhere, hence both sides are constant and zero by iteration and boundedness. A full rank lattice supplies a nonzero period in each projection. Thus even an oblique period lattice causes no problem. The sum of the two essential oscillations is at most 2.

Work at gap midpoint 1. It suffices to take \(\delta\le1/32\), since \(w\le2\delta\) handles the rest. Set
\[
 q_j=-\delta(v_j-\langle v_j\rangle),\quad \eta_j=\|q_j\|_\infty,
 \quad b=1+\delta(\langle v_1\rangle+\langle v_2\rangle).
\]
Then \(\eta_1+\eta_2\le2\delta\), \(|b-1|\le\delta\). For \(t\in[1/4,3/4]\), both \(t,b-t\) belong to \([1/5,4/5]\). Denote the corresponding spectra by \(\Sigma_j\). From (3), for all such \(t\),
\[
 \operatorname{dist}(1,\sigma(H))=\operatorname{dist}(b,\Sigma_1+\Sigma_2)
 \le \operatorname{dist}(t,\Sigma_1)+\operatorname{dist}(b-t,\Sigma_2).
\]
Averaging and using (16) bounds the left side by \(1400(\eta_1^2+\eta_2^2)\le5600\delta^2\). Now apply (2) to get \(w\le12000\delta^2\). This completes Theorem 1.


## 6. A separate obstruction for bounded Fourier complexity (proved)

This argument does not assume separation. Work at midpoint 1. Write \(V_q\) for the cell-normalized coefficient at \(q\) in the reciprocal lattice. First suppose \(V\) has finite support. All subsequent averages in space in this section are cell means.

Let \(e\in S^1\). For a complex vector trigonometric polynomial \(B\) suppose \(B_0=c e\) with \(c\) real, and \(B_q\) is parallel to \(q\) for \(q\ne0\). Then \(B=c e+\nabla\psi\) with a complex periodic trigonometric polynomial \(\psi\), by taking \(\psi_q=(B_q\cdot q)/(i|q|^2)\) at \(q\ne0\). All dots without conjugation denote bilinear products. For
\[
 u=\exp(i((1+c)e\cdot x+\psi(x))),\qquad
 \mathcal L_e B=2e\cdot B-i\operatorname{div}B
\]
there is the exact identity
\[
          (H-1)u=u\,R,\qquad R=\mathcal L_e B+B\cdot B-\delta V.
          \tag{18}
\]
In particular \(|u|>0\) is periodic and the boundary phases of \(u\) have modulus one. With the probability measure \(d\mu=|u|^2 dx/\int_{\rm cell}|u|^2dx\) on the cell, one has
\[
    \operatorname{dist}(1,\sigma(H))\le\|R\|_{L^2(d\mu)},\qquad
    \int\Im R\,d\mu=0.                                            \tag{19}
\]
For the first fact, use the same expanding cutoff as before. For any periodic integrable \(f\) the average against a scaled continuous compactly supported weight tends after volume normalization to the cell mean times the weight integral, by Riemann sums over cells. Apply to \(|u|^2,|uR|^2,|\nabla u|^2\), so commutator terms disappear in the limit. For the second fact integrate \(\bar u(H-1)u\) over the cell. Boundary terms cancel by the common phases. A useful consequence is that if \(R=F+i b\), \(b\in\mathbb R\) constant, then
\[
          \|R\|_{L^2(d\mu)}^2=\|F\|_{L^2(d\mu)}^2-b^2
                         \le\|F\|_\infty^2.                       \tag{20}
\]
There is no need to bound the primitive \(\psi\) uniformly in the lattice. It is only its gradient which enters (18).

For a scalar trigonometric polynomial \(f\), define the real-linear inverse on nonresonant modes by
\[
    (\mathcal I_e f)_0=e\,\Re f_0/2,\qquad
    (\mathcal I_e f)_q=\frac{\hat q f_q}{|q|+2e\cdot\hat q}
      \quad(q\ne0),\qquad \hat q=q/|q|.
\]
Then \(\mathcal L_e\mathcal I_e f=f-i\Im f_0\).
Define \(d_0=2\) and \(d_q=||q|+2e\cdot\hat q|\) otherwise. For uniform \(e\) on the circle,
\[
             \mathbb P(d_q<s)\le\sqrt{s/2}.                       \tag{21}
\]
Indeed the condition for nonzero \(q\) selects an interval of length \(s\) in the cosine variable. For \(s\le2\) the greatest mass is at an endpoint of \([-1,1]\) because the density \(1/(\pi\sqrt{1-t^2})\) is convex, so the mass as a function of the interval location is convex. Clipping to the support cannot increase this maximum. The endpoint mass is \(\arccos(1-s)/\pi\le\sqrt{s/2}\) by concavity of the sine on \([0,\pi/2]\). The other cases are immediate.

For nonnegative weights \(a_q\) put \(D=(\sum_q\sqrt{a_q})^2\). Truncating each variable separately yields
\[
 \mathbb P\left(\sum_q a_q/d_q\ge T\right)
    \le T^{-1}\sum_q\mathbb E\min(a_q/d_q,T)
    \le \sqrt{2D/T}.                                              \tag{22}
\]
Here integrate (21) as \(\int_0^T\sqrt{a_q/(2t)}\,dt\). In particular for any \(T>2D\) there is a direction with sum less than \(T\) and no exact resonance among the finitely many modes.

Choose \(a_q=|V_q|\) and \(B=\delta\mathcal I_e V\). Then \(R=B\cdot B\) since \(V_0\) is real, and
\[
             \|R\|_\infty\le\left(\sum_q|B_q|\right)^2\le\delta^2 T^2.
\]
By (19), (2), and \(T\downarrow2D\), we have (1). For infinite support with finite \(D\), truncate symmetrically. The Fourier series converges absolutely and uniformly to a representative of \(V\) since \(\sum|V_q|<\infty\) and Fourier coefficients determine \(L^2\) functions on the cell. Apply the same test to the original operator, with additional residual at most \(\delta\sum_{\rm tail}|V_q|\), and take the limit. Finally \((\sum\sqrt{|V_q|})^4\le n^3\sum|V_q|^2\le n^3\) by two Cauchy-Schwarz inequalities and the normalized \(L^2\) bound. This proves Theorem 2's square law. In particular a gap of width at least \(c\delta^p\) requires \(n\ge(c/16)^{1/3}\delta^{-(2-p)/3}\).

## 7. Iteration and stretched exponential obstruction (proved)

Suppose all nonconstant frequencies of \(V\) belong to \(\{\pm q_1,\ldots,\pm q_k\}\), \(k\ge1\). On their integer span let \(\ell(q)\) be the least sum of absolute integer coefficients in a representation. Let \(F_N=\{q:\ell(q)\le N\}\), \(M=|F_N|\le(2N+1)^k\), \(N\ge1\). No independence of generators is needed. For a polynomial \(f\) supported on the span set
\[
      \|f\|_*=\sum_q2^{\ell(q)}|f_q|,\qquad
      D_*=\left(\sum_q\sqrt{2^{\ell(q)}|V_q|}\right)^2\le 2(2k+1)^{3/2}.
\]
Vector coefficient sizes are Euclidean. The norm bounds products, including bilinear dot products, by convolution and subadditivity of \(\ell\). Write \(\Pi_N\) for restriction to \(F_N\). The zero medium is immediate. Otherwise (22) with \(T=8D_*\) and weights \(2^{\ell(q)}|V_q|\), together with (21) and a union bound, gives a direction with
\[
      \|\mathcal I_e V\|_*\le 8D_*,\qquad
      d_q\ge 1/(4M^2)\quad(q\in F_N).
\]
The two failure probabilities sum to at most \(1/2+1/\sqrt8<1\). In particular \(\|\mathcal I_e\Pi_N\|\le K=4M^2\) in this norm.

If \(256\delta D_*M^2\le1\), let \(r=16\delta D_*\), so \(4Kr\le1\). On the radius \(r\) ball of polynomials supported in \(F_N\), the map
\[
           B\longmapsto\mathcal I_e\Pi_N(\delta V-B\cdot B)
\]
has size at most \(r/2+Kr^2\le r\) and Lipschitz constant at most \(2Kr\le1/2\). Its iterates converge to a fixed point, which has precisely the restrictions on \(B\) used in (18). By the equation, \(R=(1-\Pi_N)(B\cdot B)+ib\) for a constant real \(b\). This is the reason to keep the real part alone in the zero-mode inverse. By (20), (19) and (2),
\[
                    w\le 4(16\delta D_*)^2\,2^{-N-1}.              \tag{23}
\]
For example take \(D_k=2(2k+1)^{3/2}\), \(Y=(256\delta D_k)^{-1/(2k)}\). If \(Y\ge3\), (23) holds with \(D_k\) in place of \(D_*\) and \(N=\lfloor(Y-1)/2\rfloor\). This proves the advertised stretched exponential estimate. Neither a lower frequency bound nor a bound for the cell size has entered the proof.


## 8. Reproduction, dependencies and limits

**Proved by exact calculation.** The integer verifiers `primary.py` and `chords.cpp` are needed only for the coupled lower bound. Run them as described in the linked proofs or use `bash submission/reproduce.sh`. The C++ verifier covers the whole continuous parameter range via an upper comparison, with infinite tails bounded analytically.

**Numerical.** The remaining tests use Python 3, mpmath, NumPy, SciPy and SymPy as in `report.md`. Outputs are under `output/` with matching stem. No sampling test certifies any claim. The checks specific to the coupled case are listed in the linked proof files.

* `finite_torus.py` checks (6)–(10) for sizes through \(m=20\), including turning configurations. The worst displayed relative error in (6) is below \(6\cdot10^{-15}\), and the largest determinant discrepancy below \(2\cdot10^{-14}\). It also probes the tilt, cross-ratio, conditional variation and exponential moment inequalities by finite grids. The log-oscillation bound can be saturated.
* `closure.py` rounds, integrates and computes transfer matrices for \(m=2,3,4\) with illustrative periods \(400,640,960\). The maximum displayed angular error after one period is about \(1.1\cdot10^{-7}\). At both discretizations all sampled energies inside the prescribed shortened gaps and just below zero had absolute monodromy trace above 2. These small problems test closure and spectral behavior, with no claim that they satisfy the weak-contrast choice of \(m\).
* `constants.py` checks (2) on matrices, cutoff norms, period and localization arithmetic, amplitude, sum exclusion and width. The grid test approaches \(.08h\) as predicted. The largest sampled ratio to the allowed contrast is about .801.
* `sep_upper.py` tests (16)–(17), including the negative-axis signs, the complex-energy estimate, circle averages and the growth-to-distance conversion for two families of layered coefficients. The largest sampled integral in (16) divided by \(\eta^2\) is below .406. Equality of the two sides of (17) is subject to truncation and quadrature error.
* `riccati.py` tests (18)–(23), with frequencies from \(10^{-12}\) to \(10^8\), including the grazing value 2, and a primitive whose size exceeds \(10^7\). It reports examples inside and outside the sufficient contraction condition. Some very small residuals are below roundoff, so the algebraic check there uses absolute error.

**Proved dependencies and scope.** Seed B §5, Lemma F supplied the finite-gap input and the idea of transferring gaps by local comparison. I checked the polynomial and resolvent arguments and gave them in §2, with an independent source in Proposition 4.2 above. Seed A §3 and D §§2–4 supplied useful precedents for separation, normalization, cutoff and angular averaging, which I rederived. No numerical constants, existence theorem, recurrence claim, upper bound or lower bound from any seed is assumed. The seed summary, review and citation check and the supplied heuristics were used for background. The sector proof uses the one-way evolution idea of seed B §5b and the idea of rank comparison of seed C Lemma 1, with the needed arguments proved in [universal.md](universal.md). The sharper upper proof uses the same starting point and no additional external theorems. The named spectral results in §1.1 and the finite-gap reference in §2.1 are the external spectral sources. Other tools are elementary calculus, ODEs, probability and linear algebra, with the quantitative steps proved above.

**Heuristic and failed routes.** The seed's pointwise trace-formula bound by the sum of the gap lengths is of constant order for (4), far too large. The same issue would affect choosing random phases and following a dense exact orbit indefinitely. In the proof, the random point is used on a line that closes after a controlled time. Independence of the Dirichlet angles is **refuted** by (8), whose two-site factor has a nonconstant ratio when varying either site. In (18), an additive plane-wave correction with Fourier denominators \(|q|^2+2e\cdot q\) would be unbounded as \(|q|\to0\) for fixed coefficients. Only its phase gradient has the uniform denominator used here. Repeating (22) with just an \(L^2\) Fourier bound loses a power of the number of modes. This argument does not exclude the many-grating regime.

**Numerical and heuristic.** An additional preliminary calculation in `scripts/exploratory/nearest_chain.py` examines the ordered middle eigenvalues of a nearest-neighbor model with diagonal \(t^2+(-1)^j(E+2jt)\) and alternating link strengths. It was motivated by overlapping Bragg conditions. In `output/exploratory/nearest_chain.txt` each line gives \(t\), then two min/max pairs over a mesh of \(E\). Reversing \(t\) can close an apparent central gap. The truncation leaves out other couplings and there is no error estimate. It is used in no proof. The direct winding argument in [shell.md](shell.md) avoided this truncation.

**Numerical and heuristic.** The step-profile and local-graph experiments in the same folder helped select the angular matrix. Both sample limiting or finite models. They omit a uniform error bound. Another numerical experiment in `scripts/exploratory/development/pair.py` tries keeping a two-wave trial vector at the central crossing and bounding everything else using absolute values. At some offsets the trial energy or the comparison on the truncated grid fails. For positive energies near the halfway offset, (A3p) retains one central vector and both lists of outer positive coordinates, bounding the resulting block interactions. The other comparisons retain the whole angular matrix. The proof enumerates the additional interactions which have both energies in a large window, and estimates the rest. Even the bound \(T\le.00991\) for the central mean in (A3p) can fail for a coarse polygon. For example, at \(N=513\), \(x=.4699,\ \alpha=h\) it is about .00991327 in [the numerical test](output/pair_bounds.txt). The proof of that bound uses \(h\le10^{-14}\) or the explicit recheck through \(1.04\cdot10^{-12}\) in [the range extension](range17.md). The small nominal slack at the halfway offset is why the certificate includes large cutoffs and controls the tails on both sides.

**Numerical and heuristic.** A first bounded-product estimate used a sum of separate maxima over block pairs. Its constant depended heavily on how the cyclic graph was split into matchings. A test exposed an incorrect arithmetic estimate in an early count. A subsequent calculation used four matchings per dyadic scale, whose constants appear in the earlier numerical tests. The proof in [bounded_product.md](bounded_product.md) now leaves all terms crossing block ends unchanged, including wraparound terms, uses a single product and proves (B8) for the maximum of a pointwise sum. The simultaneous removal argument (B12) keeps that order of operations.

**Heuristic and failed upper estimates.** The absolute two-sided energy weights in [universal.md](universal.md) give logarithmic losses. On a fixed angular mesh I could not sum the resulting bounds over comparable large energies. A first phase correction also left a square of a gradient for which only a mean square estimate was available on the gradient itself. [gauge.md](gauge.md) inserts a spatial cutoff at each energy scale and [interaction.md](interaction.md) treats the products of derivatives separately.

**Open.** Removing the logarithm in the separable lower bound remains open here. The optimal constants and the minimum period needed for a gap of the indicated order are also open here. In view of the coupled lower bound the unrestricted \(O(\delta^2)\) conjecture, even with any fixed power of a logarithm, is **refuted**. The class obstructions are consistent with (P1). No Maxwell or three-dimensional conclusion is needed.
