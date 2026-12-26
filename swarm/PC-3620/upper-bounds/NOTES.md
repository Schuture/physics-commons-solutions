# Averaging over propagation directions in weak-contrast gaps

**Proved.** Uniformly for all admissible media, all lattices and \(0<\delta\le1/2\), I obtain \(W_3,W_{\rm M}\le 2^{410}\delta^{5/3}\) and \(W_2\le 2^{78}\delta^{4/3}\). For scalar media separable into two orthogonal groups of variables I get the square bound \(195\delta^2\). In both scalar dimensions I construct separable examples giving \(W_d\ge c\delta^2/(1+\ln\ln(2/\delta))\), with an explicit variant \(W_d\ge 2^{-22}\delta^2/\ln(2/\delta)\). I get a Maxwell lower bound \(c\delta^{12}/\ln^{3500}(2/\delta)\). A separate proof with smaller constants gives \(W_3\le64\delta^{3/2}\) and \(W_{\rm M}\le23\delta^{3/2}\). I use a first-order evolution with the whole potential, and average over its transverse channels. The sharper estimates compare evolutions on different angular scales and use the trace norm for the error. I also prove an obstruction to improving the 3D estimate by the same weighted singular count. The square law in 3D and matching lower bounds remain open here.

## Reading guide

* **Main result.** Sections 1–3 below supply the normalization and Fourier conventions. The [main proof](uniform.md) then gives the exponents \(5/3\) and \(4/3\) together, with the common prefactor \(2^{410}\). It is independent of the remaining proofs. For a quick independent check of progress on the target in 3D, read §§1–5 below for the \(3/2\) bounds with constants 256 and 90. The [rotation argument](rotated.md) brings these constants to 64 and 23 for all contrasts in the question, and to 26 and 10 for \(\delta\le10^{-8}\).
* **A prescribed region.** The [localization proof](local.md) gives the same powers for all measurable media, even without periodicity, with constant \(2^{434}\). In each cube of sufficient size it gives a subspace of vectors supported inside that cube whose spectral projections into the prescribed interval retain at least three quarters of their squared norms.
* **Minimum periods and band index.** The [occupied count proof](index.md) gives shortest period at least \(2^{-500}\delta^{-5/6}\) in both 3D problems and \(2^{-500}\delta^{-8/9}\) in 2D in midgap wavelengths, for \(\delta\le2^{-2000}\). This forces band index at least \(2^{-1600}\delta^{-5/2}\) and \(2^{-1600}\delta^{-16/9}\), respectively, at any gap. The [sparse frequency estimate](sparse.md) strengthens the 3D index bound to \(2^{-3000}\delta^{-78/31}\log_2^{-72}(2/\delta)\) for \(\delta\le2^{-12000}\), and improves the width power when cell volumes grow strictly more slowly in power than \(\delta^{-8/3}\). The [two-resonance estimate](lines.md) further improves the 3D power to \(73/29\) with a larger logarithmic loss for \(\delta\le2^{-100000}\). The [planar annulus estimate](index_2d.md) gives index at least \(2^{-2800}\delta^{-9/5}\log_2^{-64}(2/\delta)\) for \(\delta\le2^{-12000}\). It also gives a square width bound up to logarithms if a fixed annulus at radius two is free of transfers, with no restriction on slow frequencies.
* **Other planar estimates.** [Part II](planar.md) gives \(2^{36}\delta^{4/3}\log_2^{8/3}(2/\delta)\) by a simpler partition, and the [one-strip refinement](planar_sharp.md) gives \(2^{78}\delta^{4/3}\) using a positive commutator.
* **2D gratings.** The [winding proof](winding.md) improves the upper power to \(3/2\) if all transfers have length \(\le\sqrt\delta\) or \(\ge2-\delta\). It gives a square bound up to one logarithm for the ring of separated gratings in (V2) with \(r=O(\delta^{2/3})\). This elementary obstruction uses all bands below the gap. The [integrated version](charge.md) gives a lower spectral count and allows intermediate transfers controlled by a weighted Fourier square sum. For the separated ring it gives a count proportional to interval length at every fixed fraction of \(r^2\).
* **A limit on density-based arguments.** The [planar construction](density.md) makes the integrated count in a spectral interval of radius \(\delta^q\) about 1 arbitrarily small compared with its length, for every \(q>4/3\). The same examples still have spectrum much closer to the center for \(q<3/2\).
* **Scalar lower bound.** The [periodic approximation to a finite-gap flow](comb.md) puts the one-dimensional bands near a common energy grid. This gives an actual scalar gap in both dimensions and rules out uniform powers greater than 2. The [exact tuning argument](periods.md) achieves the same width in a cell of side at most \(2^{74}\delta^{-2}\ln(2/\delta)\) in midgap wavelengths. It also proves that every such one-dimensional factor in a fully separated medium requires period at least \(2^{-15}\delta^{-2}\) at any gap for \(\delta\le1/96\). The [trimming argument](trim.md) replaces the logarithm in the width and cell side by \(1+\ln\ln(2/\delta)\) with existential constants, using a phase derivative estimate and a spectral stability argument.
* **Maxwell lower bound.** The [nested one-dimensional construction](mirrors.md) improves the power 16 in attempt B to 12, with a larger logarithmic loss and an existential lower constant. It uses the tensor separation and product lamination of that attempt.
* **The limitation of weighted singular counts.** The separate [obstruction proof](obstruction.md) refutes a rank estimate at any higher power through 2 for two physical sectors and for a full slow background. It does not supply a gap.
* **Refinements toward a square bound.** The [frequency-dependent estimate](frequency.md) gives a square bound up to logarithms for mixtures of wavelength-scale and sufficiently slow components. The [angular transport bound](transport.md) gives another square estimate up to logarithms, for a bounded weighted mass near backscattering and arbitrary slow frequencies. The [directional test](directional.md) shows that even one fixed excluded ball centered at a backscattering vector improves the exponent to \(12/7\) up to logarithms. There are related tests on slow directions. The [rectangular-grid proof](anisotropic.md) gives \(12/7\) up to logarithms if the slow frequencies lie in a plane, with a quantitative allowance for deviations from it. If in one direction only very short transfers are resonant, [the time subdivision argument](shield.md) gives a square bound up to logarithms, even allowing unrestricted backscattering elsewhere.
* **A determinant sign in 3D.** The [parity test](parity.md) uses the scalar occupied subspace on a two-dimensional slice through the origin and a doubled direction multiplier. It yields the square bound (Pf15) for thin-shell gratings with an annulus mass condition and power \(11/6\) in (Pf14) under a spherical cap mass condition. The [circle incidence proof](circles.md) strengthens \(11/6\) to \(15/8\) under that same cap condition. Slow transfers up to length \(e\) are unrestricted. A different weighted version (Pf9) allows slow transfers on the scale \(e^{2/3}\). These estimates also apply to Maxwell via the transverse projection.
* **Additional results.** The [separable proof](separable.md) uses a complex-parameter estimate for a finite Hermitian pencil and depends only on the initial reduction and Fourier conventions here. The [energy average](energy.md) uses the angular transport bound and controls the sum of squared relative widths in an octave for all three problems. The [quadratic pencil proof](quadratic.md) sharpens this sum bound to \(2^{95}\delta^2\log_2^2(2/\delta)\) without angular estimates.

The status labels on sections apply to their constituent estimates and arguments. Numerical tests are separate from proofs. See [the report](report.md) for reproduction, sources and remaining questions.

## 1. Setting and reduction [proved]

The definitions are meaningful with the usual self-adjoint realizations below. None of the upper bounds requires a positive lower bound for the supremum. All widths are relative widths in \(\lambda=\omega^2\). For any individual gap denote its width by \(w\) and its midpoint by \(\lambda_c\). Write \(a=1\) for the scalar problem and \(a=1+\delta/2\) for Maxwell. In physical coordinates a lattice basis matrix \(B\) has columns measured in midgap wavelengths by \(\sqrt{\lambda_c}B/(2\pi)\). I use coordinates \(x'=\sqrt{a\lambda_c}\,x\), hence allow an arbitrary cell with basis \(\sqrt{a\lambda_c}B\). There is no restriction on its size, shape or orientation.

Set
\[
 e=\delta\quad\text{(scalar)},\qquad e=\delta/(2+\delta)\quad\text{(Maxwell)}.
\]
The mass in the new coordinates is \(M=1+eV\) with \(|V|\le1\), after dividing the original mass by \(a\). Let
\[
 A=-\Delta\quad\text{or}\quad A=\operatorname{curl}\operatorname{curl},
 \qquad H_0=A-1,\quad H=H_0-eV,\qquad g=\operatorname{dist}(0,\sigma(H)).
\]
The electric operator \(A\) acts on *all* three components. The free operators are self-adjoint Fourier multipliers on their maximal domains, with symbols \(|\xi|^2\) or \(|\xi|^2\Pi(\xi)\), where \(\Pi\) projects orthogonally onto \(\xi^\perp\) (value at zero immaterial). The operator \(H\) has the same domain as \(H_0\). Then
\[
 (1-e)w/2\le g\le e. \tag{1}
\]
For the upper bound use unit vectors supported in Fourier space arbitrarily near the unit sphere, transverse in the vector case. For the lower bound the normalized spectral problem has a gap of width \(w\) centered at 1. In the scalar case it is the spectrum of \(M^{-1/2}A M^{-1/2}\), with domain \(M^{1/2}D(A)\), by the unitary change from the mass-weighted space. This operator is self-adjoint by the closed form \(\|\nabla M^{-1/2}u\|^2\) on \(M^{1/2}H^1\). The definition of the form operator gives the stated domain.

For Maxwell put \(T=M^{-1/2}\operatorname{curl}\) on \(D(\operatorname{curl})\), the maximal Fourier domain. This is densely defined and closed, with \(T^*=\operatorname{curl} M^{-1/2}\) on \(M^{1/2}D(\operatorname{curl})\). The magnetic form \(\|T u\|^2\) gives \(T^*T\), which is the direct sum of the specified divergence-free operator in normalized units and zero on the longitudinal fields. Indeed the Fourier decomposition preserves the form domain and the longitudinal part is killed by curl. Moreover \(TT^*=M^{-1/2} A M^{-1/2}\) on \(M^{1/2}D(A)\). To see the equality of nonzero spectra, the block operator with rows \((0,T^*)\), \((T,0)\) on \(D(T)\oplus D(T^*)\) is self-adjoint by taking adjoints (here \(T^{**}=T\), also immediate from the formula for \(T^*\)). It anticommutes with \(\operatorname{diag}(1,-1)\). Its sign by spectral calculus, zero on the kernel, is off diagonal, is unitary on the orthogonal complement of the kernel and commutes with the square. Thus it interchanges the two restrictions of the square off the kernel.

In either case
\[
 H^{-1}= M^{-1/2}(M^{-1/2}AM^{-1/2}-1)^{-1}M^{-1/2},
\]
whose norm is at most \(2/((1-e)w)\). This proves (1), without any regularity of the mass.

We will prove, in three dimensions in both cases,
\[
 g\le 125 e^{3/2}\qquad (0<e\le 1/100). \tag{2}
\]
For \(e>1/100\), (1) gives \(w\le4e\le40e^{3/2}\). Otherwise use (1) and (2), noting \(250/.99<256\) and \(250/(.99\,2^{3/2})<90\). In the Maxwell case one can also use the exact \((1-e)^{-1}=(2+\delta)/2\), which gives \(w\le125\delta^{3/2}/\sqrt{2+\delta}\).

## 2. Preconditioning and trace conventions [proved]

Assume \(0<g\le e\le1/100\). Put \(f_b(s)=b^2/(b^2+s^2)\) and use
\[
 B_0=f_{2e}(H_0)^{1/2},\qquad F(\xi)=f_{2e}(|\xi|^2-1).
\]
For \(u\in D(H_0)\),
\[
 g\|u\|\le\sqrt2\,\|B_0 H u\|. \tag{3}
\]
Indeed \(\|H_0 H^{-1}\|\le1+e/g\le2e/g\), so \(\|B_0^{-1}H^{-1}\|\le\sqrt2/g\) by squaring the norm. Pair \(B_0 H u\) with \(B_0^{-1}H^{-1}v\) for arbitrary unit \(v\). In the scalar case \(B_0=F^{1/2}\). In the vector case the transverse part is \(F^{1/2}\) and the longitudinal part has norm at most \(2e\).

Here are the details of the trace used below. Group the Fourier transform into \(\{\widehat u(k+n): n\in\Lambda^*\}\), with \(k\) in a fundamental domain \(\mathcal B\) of the reciprocal lattice of the normalized cell \(Y\). This is unitary to the space of square-integrable families with measure \(dk\) and fibre \(\ell^2(\Lambda^*)\), with the appropriate number of components. Multipliers act on the diagonal. Multiplication by \(V\) is the same convolution matrix on every fibre, with entries \(V_{n-m}\) and
\[
 V_q=|Y|^{-1}\int_Y V(x)e^{-iq\cdot x}\,dx,\qquad \sum_q|V_q|^2\le1,\quad \|V\|_{\rm op}\le1 .
\]
For example, this follows first for finite Fourier series. Tensor products of the nonnegative Fejér kernels in lattice coordinates approximate \(V\) in cell \(L^2\), preserving the sup bound. In one coordinate the kernel is \(N^{-1}|\sum_{j=0}^{N-1}e^{ijx}|^2\), of normalized mass one, tending uniformly to zero off any neighborhood of zero. Translation continuity in \(L^2\) gives convergence, hence also completeness of the exponential system and Parseval by approximation. These bounded multiplications converge strongly on the whole space by testing first on bounded functions of bounded support. On the fibre they converge strongly by testing on finitely supported vectors and using the cell Fourier expansion.

For a positive family \(S\) write \(\mathcal T(S)=\int_{\mathcal B}\operatorname{tr} S(k)\,dk\), and \(\|X\|_{\mathcal T,2}^2=\mathcal T(X^*X)\), also for rectangular maps. We omit the same factor \((2\pi)^{-d}\) throughout (here \(d=3\)). These are ordinary fibre matrix sums and integrals with no normalization by \(|\mathcal B|\). We use the triangle inequality for the resulting \(L^2\) norm of matrix entries, the equality of the squared norms of \(X\) and \(X^*\), and the ideal inequality with bounded factors, all immediate from the column and row sums. For covariant families (relabeling indices upon reciprocal translations), the trace can also be computed by integrating the diagonal entry at the index zero over all \(k\in\mathbb R^d\). In particular translating the momentum argument by any vector in *all* factors preserves the integrated trace, by periodicity of the fibre trace. No alignment of the axial direction with the lattice is needed.

Inequality (3) applies columnwise in the integrated norm to the families with compact output momentum support used below. Indeed apply (3) in the full space separately to the section made from each column in the chosen fundamental domain, then sum. This avoids any assumption on exceptional fibres.

## 3. The auxiliary operator and its exact density [proved]

Write \(\xi=(p,z)\in\mathbb R^2\times\mathbb R\) in momentum space. Restrict the **scalar input** to the cylinder \(p\in D=\{|p|<\sqrt3/2\}\) with area \(b_D=3\pi/4\). Put
\[
 d(p)=\sqrt{1-|p|^2},\quad G(p)=(2d(p))^{-1/2},\quad
 L_0=z-d(p),\qquad L=L_0-eG V G
\]
on this input space, using extension by zero and compression at the disk boundary. In particular \(d\ge1/2\) and \(\|G\|\le1\). All three components of the Maxwell output will use this same scalar input. The fibres of \(L\) are self-adjoint with domain that of the real diagonal \(L_0\), and \(P_t={\bf1}_{(-t,t)}(L)\) is defined fibrewise. The families are measurable. For detail, extend by a decoupled zero operator on the complement of the cylinder. The diagonal resolvent is measurable and the bounded perturbation gives a convergent resolvent series for \(|\operatorname{Im}\zeta|>e\). The resolvent identity continues this locally by norm-convergent series throughout either half-plane. Interval projections are measurable by integrating \(\pi^{-1}\operatorname{Im}(L-x-i\eta)^{-1}\) over an interior interval and letting \(\eta\downarrow0\), then exhausting the open interval. The scalar kernels have integral at most one and converge to one inside, zero outside, with half values at the two endpoints, which disappear in the exhaustion. Compress back to the cylinder.

For every bounded nonnegative transverse multiplier \(C(p)\),
\[
 \mathcal T(P_t C P_t)=2t\int_D C(p)\,dp,\qquad N_t:=\|P_t\|_{\mathcal T,2}^2=2t b_D. \tag{4}
\]
In fact, write the left side as the trace of \(C^{1/2}P_t C^{1/2}\), unfold the zero-index entry, and fix \(p\in D\). The allowed reciprocal labels at \((p,z)\) are independent of \(z\), and on this space \(L(p,z)=L(p,0)+z I\). The spectral measure of the unit vector at label zero has mass one. Integration in \(z\) thus gives exactly \(2t\), by integrating each translated interval. This does not require compact resolvent.

Use the functions
\[
 \chi(p)=(1-4|p|^2/3)_+,\quad h(z)=\max(0,\min(1,2z,3-2z)),\qquad
 m(\xi)=\chi(p)h(z)
 \begin{cases}
 1 &\text{scalar},\\
 \Pi(\xi) e_1&\text{Maxwell},
 \end{cases}
 \qquad J=mG .
\]
Here \(e_1\) is a fixed unit vector transverse to the axis. \(m\) is defined globally, with value zero at the origin. It obeys
\[
 |m(\xi)-m(\xi')|\le\min(1,6|\xi-\xi'|),\quad
 |m(p,z)-m(p,z')|\le4|z-z'|. \tag{5}
\]
Indeed \(\Pi e_1\) lies in the ball of radius \(1/2\) about \(e_1/2\) and scaling by \([0,1]\) preserves that ball. The derivative of \(\Pi\) in a unit direction has norm at most \(1/|\xi|\), by differentiating the rank-one projection onto \(\xi/|\xi|\) (the derivative has two symmetric off-diagonal blocks). Multiplication by \(h\) bounds this cost by 2. The Lipschitz constants of \(\chi h\) and of \(h\) are at most \(\sqrt{16/3+4}\) and 2. These bounds apply along line segments by continuity at the break points and at zero.

On \(z=d(p)\) we have \(h=1\). The angular mean of the squared polarization factor in Maxwell is \(1-|p|^2/2\ge d(p)\), and the scalar factor is one. Thus the disk mean of \(|m(p,d(p))G|^2\) is at least half that of \(\chi^2\), hence at least \(1/6\). Since \(\|L_0P_t\|\le e+t\), (4), (5) and the triangle inequality give
\[
 \|J P_t\|_{\mathcal T,2}/\sqrt{N_t}
 \ \ge\ 1/\sqrt6-4(e+t). \tag{6}
\]

## 4. The residual [proved]

Define
\[
 K=(mV-Vm)G,\qquad R=L_0mG^2 V G,\qquad U=(z+d)J .
\]
The leftmost multiplier in \(R\) is extended by zero outside the cylinder. In the vector case \(V\) on the output multiplies each component. Then
\[
 HJ=U L+e(K+R). \tag{7}
\]
Indeed \(H_0J=(z+d)J L_0\) by transversality, and \((z+d)G^2=1+(z-d)G^2\). This identity holds on \(D(L_0)\), in particular on the range of \(P_t\). It involves no derivative of \(V\). Since \(z\ge0\) on the support of \(m\), \(z+d\ge1/2\), so
\[
 \|B_0R\|\le4e,\qquad \|U\|\le 5/2,\qquad \|K\|\le2.
\]
For the first bound use \(\sqrt F |z-d|\le 2e/(z+d)\) on the support and again transversality. The longitudinal part of \(B_0 K\) has norm at most \(4e\). Apply (3) to \(JP_t\) and use (6), (7):
\[
 \frac{g}{\sqrt2}\big(1/\sqrt6-4(e+t)\big)\le
 (5/2)t+e\big(8e+\|F^{1/2}K P_t\|_{\mathcal T,2}/\sqrt{N_t}\big). \tag{8}
\]

## 5. Passing from a thin spectral interval to a free shell [proved]

We claim
\[
 \limsup_{t\downarrow0} \|F^{1/2}K P_t\|_{\mathcal T,2}/\sqrt{N_t}\le31\sqrt e+4e. \tag{9}
\]
For the proof use a superscript \(r\) to shift every momentum by \(r\) in its axial coordinate. Then \(P_t^r={\bf1}_{(-t,t)}(L+r)\). For \(|r|\le e/2\),
\[
 (F^r)^{1/2}\le\exp(.255) F^{1/2},\quad \|K^r-K\|\le8|r|.
\]
Indeed the absolute logarithmic derivative of \(F^{1/2}\) in \(z\) is bounded by \(2(1+y/2)y/(4e^2+y^2)\le1/(2e)+1\), where \(y=||\xi|^2-1|\). The other inequality follows from (5). Translation invariance and the triangle inequality show
\[
 \|F^{1/2}K P_t\|_{\mathcal T,2}\le
 \exp(.255)\|F^{1/2}K P_t^r\|_{\mathcal T,2}+4e\sqrt{N_t}.
\]
Average over the interval of shifts and use the root mean square on the first term. By spectral calculus \(\int_{-e/2}^{e/2} P_t^r\,dr\le 2t P_{e/2+t}\). Writing the squared norm with the projection once between \(K\) and \(K^*\), this bounds the first term by
\[
 \exp(.255)\sqrt{(2t/e)}\,\|F^{1/2}K P_{e/2+t}\|_{\mathcal T,2}.
\]
Set \(c=3e/2+t\). We have
\[
 P_{e/2+t}\le 2 f_c(L_0).
\]
Indeed \(\|L_0P_{e/2+t}\|\le c\), so \(\| f_c(L_0)^{-1/2}P_{e/2+t}\|\le\sqrt2\). Factor the projection through \(f_c(L_0)^{1/2}\) and take the product with the adjoint. Thus, after division by \(\sqrt{N_t}\), the averaged estimate gives
\[
 \frac{\|F^{1/2}K P_t\|_{\mathcal T,2}}{\sqrt{N_t}}\le
 \exp(.255)\sqrt{\frac{2}{e b_D}}\,\|F^{1/2}K f_c(L_0)^{1/2}\|_{\mathcal T,2}+4e. \tag{10}
\]

The squared norm on the right equals
\[
 \sum_q |V_q|^2 \int_{D\times\mathbb R}
 f_c(z-d(p))G(p)^2 F(\xi+q)|m(\xi+q)-m(\xi)|^2\,d\xi. \tag{11}
\]
This is just the column sum followed by unfolding. The term \(q=0\) vanishes. The contribution of \(|z-d(p)|>1/4\) to each integral is at most \(8c^2 b_D\), by integrating \(c^2/(z-d)^2\) in the tails. On the remaining part \(|z+d|\le9/4\), so \(f_c(z-d)\le f_{9c/4}(|\xi|^2-1)\). For positive widths \(a_1,a_2\) and \(Q=|q|>0\),
\[
 \int_{\mathbb R^3} f_{a_1}(|\xi|^2-1) f_{a_2}(|\xi+q|^2-1)\,d\xi
 \le\frac{\pi^3 a_1 a_2}{2Q}. \tag{12}
\]
In cylindrical coordinates about \(q\), the two squared radii together with the azimuth give the measure \(du\,dv\,d\theta/(4Q)\) off the axis. Enlarge the two squared-radius ranges after subtracting 1 to the whole plane and use \(\int f_a=\pi a\).

Here the square of (5) cancels the singularity, since \(\min(1,6Q)^2/Q\le6\). Therefore (11) is at most
\[
 8c^2 b_D+6\pi^3 (9c/4)e .
\]
Its upper limit as \(t\downarrow0\) is less than \(671e^2\). In (10) we have \(\exp(.255)\sqrt{2\cdot671/b_D}<31\), proving (9). Finally let \(t\downarrow0\) in (8) to get
\[
 g\le\frac{\sqrt2(31+12\sqrt e)}{1/\sqrt6-4e}\ e^{3/2}
 \le125 e^{3/2}.
\]
The numerical margins can also be checked just using \(3.14159<\pi<3.14160\), \(\exp(.255)<1.291\) by its series, and squaring positive quantities. This proves (2).

## 6. Checks and limitations

**Numerical.** See `scripts/check_forward.py` and `output/check_forward.txt`. I tested the reductions and (7) on finite Fourier compressions of scalar and vector systems, with skew cells and slow and near-backscattering modes. I checked (4) by integrating the moving spectral intervals of a fixed finite pencil, the shift estimate by quadrature, the multiplier comparisons, projection inequality, and (12) by radial quadrature and a second polar integration. The reported ratios for equalities are errors divided by tolerances. The computation uses small models and does not certify any continuum assertion.

**Heuristic / failed routes.** Estimating the norm of the unfiltered cutoff commutator directly loses the shell factor. Directly using the inverse of a slow background at fine resolution also has the trapping problem identified in the supplied review. I do not use that proposed rank lemma. In two dimensions (12) has a tangency loss near \(Q=2\), where the commutator has no small factor. Part II addresses this by a different counting argument. In 3D the use of width \(e\) in (10) still costs a power compared with the conjectural square law.

**Proved here / sources.** I adapted the one-way dispersion and averaging idea of `files/seed/attempt-B/NOTES.md` §5b and checked the shell Jacobian and scale reductions in attempts B, C and D. The proof above establishes its estimates independently and assumes no seed theorem. For the background operator facts I opened K. Pankrashkin, [*Spectral theory of differential operators*, Oldenburg lecture notes, 2022](https://uol.de/f/5/inst/mathe/personen/konstantin.pankrashkin/spec22/spectral-2022-lectures.pdf), Theorem 1.37 and Proposition 1.39 (Fourier transform and differential operators), Definition 1.59 and Theorem 1.61 (closed forms), Theorems 3.8 and 3.11, Propositions 3.16 and 3.21 (spectral theorem, calculus, resolvent and projections), Theorem 4.13(i) (bounded symmetric perturbations). Only elementary integration and Hilbert-space facts beyond these are needed.
