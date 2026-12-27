# Complete weak-contrast gaps for in-plane TE and TM propagation

**Proved, computer assisted on the lower side.** Both \(W_2^{\rm TE}\) and \(W_2^{\rm c}\) have order \(\delta^{4/3}\), the same as TM. A single real trigonometric dielectric on a square lattice gives a common interval of this order. The polygon construction for TM transfers after correcting four angular Fourier entries. In TE a cosine factor averages two neighboring entries, changing the count of negative levels at the two joins of an alternating list. The correction restores the count and allows uniform control of all other chords. I also give examples in which the uncorrected weights lead to TE spectrum throughout the certified TM interval on this scale. For the upper bound, orienting the TE vectors toward a common half-plane makes the scalar comparison accurate near both forward and backward scattering. A two-circle Jacobian then bounds the integrated error.

## 1. Definitions and statements

There is no triviality or change of definition needed. We use \(0<\delta\le1/2\), measurable real \(\varepsilon\) in \([1,1+\delta]\) with a full-rank lattice of periods, and the in-plane spectra specified in the question. All widths are in \(\lambda=\omega^2\). The relative width of a bounded gap is \(w=(\lambda_+-\lambda_-)/\lambda_{\rm mid}\) with \(\lambda_{\rm mid}=(\lambda_++\lambda_-)/2\). Take the connected component of the resolvent set of the relevant spectrum (including the union for a complete gap). All lower bounds below give a positive lower endpoint and a finite upper endpoint in the spectrum in question.

**Theorem (proved).** Uniformly on this entire contrast range,
\[
 \begin{split}
        \exp(-3\cdot10^8)\,\delta^{4/3}
           &\le W_2^{\rm c}(\delta)
             \le\min(W_2^{\rm TE}(\delta),W_2^{\rm TM}(\delta)),\\
        \max(W_2^{\rm TE}(\delta),W_2^{\rm TM}(\delta))
           &\le 2^{170}\delta^{4/3}.
 \end{split}
                                                                    \tag{1}
\]
The comparison of complete and individual gaps follows by containment and monotonicity of the relative width in the endpoint ratio. The estimates in §2 ensure that those gaps are bounded and bounded away from zero. Constants and size thresholds are chosen for simplicity. In particular a strictly narrower complete-gap exponent is refuted.

For a more descriptive size formula, put
\[
 a=1+\delta/2,\qquad \epsilon=\delta/(2+\delta),\qquad
 N_0=\max\left(\exp(10^8),(10^8/\delta)^{2/3}\right).
\]
Let \(N\) be the least integer \(\ge N_0\) congruent to 1 modulo 4. Write \(h=\pi/N,\ \gamma=10^{-12}h^2\). The gaps in this construction contain \(1/a\) and have \(w\ge10^{-6}h^2\). A square period has side, **in the requested midgap wavelengths**,
\[
       \frac{\sqrt{\lambda_{\rm mid}}}{\gamma}
         \ \in\
       \left[\frac{1}{a\gamma},\,
             \frac{1}{\gamma\sqrt{a(1-\delta/2)}}\right].           \tag{2}
\]
This is \(O(\delta^{-4/3})\) in side length as \(\delta\downarrow0\), with no claim of primitivity. The endpoint ratio gives the width even when the center differs between the three relevant gaps. For sufficiently small contrast [Theorem W](warped.md) also gives the optimal common width power with side \(O(\delta^{-(4-2\beta)/3})\) for \(\beta=10^{-400}\).

**How much of the TM construction transfers? (Proved.)** No general guarantee carries over with the original weights. For example, on the original nearest grid with independent continuous uniform phases, TE spectral points come within \(o(h^2)\) of every point of a certified TM interval of length \(.02 h^2\), in the sense of [Theorem R](raw.md). In fact [Theorem V′](rotation.md) gives an upper bound \(h^2 N^{-10^{-41}}\) on that distance with probability tending to one. At the same time **every** TM input passing the amplitude and approximation tests (H1) on that grid can be made to open a common gap of order \(\delta^{4/3}\) by an explicit change of size \(O(\delta^{4/3})\) in supremum norm. This keeps the period, vertex rounding and phases, even for fixed fourth-root lists. The correction also works on any reciprocal lattice carrying the vertices with rounding errors \(\le10^{-6}h^2\) under (H1). This size of change is necessary on some inputs to clear a TE interval of that order in the indicated window. See [Theorem H](clipping.md). The physical behavior with both the original nearest rounding and the seed's particular fourth-root selection **without any change** is left open.

**Can either polarization have the gap alone? (Proved.)** Yes, in the sense that the other spectrum can be \(o(\delta^{4/3})\)-dense throughout a specified gap window of order \(\delta^{4/3}\). [Theorem S](switch.md) gives both directions. In particular the largest possible distance from one spectrum to the other divided by the test energy, in either direction, is of order \(\delta^{4/3}\). [Theorem J](packet.md) gives three media with the same period and phases, pairwise within \(O(\delta^{4/3})\) in supremum norm. The first has the TM gap alone, the second has the common gap and the third has the TE gap alone in this sense. To pass from the second to the third one can change the dielectric only at frequencies near \(\pm(1,1)\) with free radius normalized to 1. The TE spectral displacement near the gap in that step is \(O(n\delta^2)\) for \(n\) tending to infinity arbitrarily slowly. With a slight change of angles, [spectral flow](flow.md) and the [mixed-term comparison](tangent.md) give a path through the TE gap using a fixed finite number of new Fourier modes. Every prescribed energy of a common subinterval of the original gap is crossed by TM, while nearby TE spectrum moves by \(O(\delta^{8/3})\). Slow modulation on a longer period gives TM coverage to arbitrary accuracy.

**Further conclusions (proved).** For \(0<\delta\le\exp(-3\cdot10^8)\) the same common lower bound holds with the high dielectric occupying identical disjoint disks of total area fraction \(1/2\) on background 1, with radii and separation bounded below in wavelengths. [Theorem I](lattice.md) treats prescribed filling fractions and prescribed full period groups. Conversely, for fixed \(c>0\) and sufficiently small contrast, gaps of width at least \(c\delta^{4/3}\) in either polarization or the union require cell area \(\gtrsim_c\delta^{-2}\) in square wavelengths and substantial Fourier mass near the backscattering circle at angular resolution \(O_c(\delta^{2/3})\) outside an exceptional fraction of directions. A single medium has only \(O_c(1)\) such gaps over the entire positive axis. In the other direction, [Theorem M](multigap.md) puts any fixed number of prescribed nearby test energies in distinct complete gaps of optimal order, for sufficiently small contrast and separation as in (M1). The separation can itself be of order \(\delta^{4/3}\). [Theorem F](variance.md) gives another sharp law. One can replace the pointwise contrast by the root-mean-square variation of the dielectric about its mean divided by the mean, even with fixed pointwise range. The exponent in this measure is again \(4/3\). [Theorem Z](dilute.md) also allows a second perturbation charged by its mean absolute size. Its §8 shows that the number of states in a shrinking window is asymptotic to the free count uniformly once the ratio of its relative width to \(\delta^{4/3}\) tends to infinity. Section 9 there extends the count to finite squares with Dirichlet or Neumann conditions and gives the upper exponent even on the whole plane without periodicity. The appendices state precise thresholds and bounds.

### Reading guide

The [guide](guide.md) explains the two balances giving the power. The [combined PDF](Gaps.pdf) contains that guide, this proof and the appendices, with links between chapters. Formula numbers are local to each file.

* §2 gives the common spectral conventions. §3 proves the lower bound in (1) from two lemmas about weighted Fourier operators.
* [The polygon and the physical operator](lower.md) proves Lemma L. It controls every momentum in every fiber. It invokes [the two angular matrices](angles.md), which gives the correction to the original TM construction, and [the chord inequality](chords.md), which includes the finite certificate. The angular proof also gives a precise failure of the unmodified comparison.
* [The bounded product](product.md) proves Lemma P. It is what allows the lower bound with no logarithmic loss.
* §§4–5 prove the upper bound in (1), using Lemma U from [the strip count](strip.md). The new step for TE is §5. This side of the proof is analytic.
* The remaining results are independent additions to the conclusion of (1). The [transfer examples](raw.md), [phase criterion](discrete.md) and [obstruction on finer grids](rotation.md) concern unmodified angular weights. The [fixed-phase correction](clipping.md) gives a positive transfer result. The [right-angle changes](switch.md), [two short arcs](packet.md), [deterministic spectral flow](flow.md) and [TE displacement](tangent.md) give reverse examples and stability estimates. The [two-material realization](disks.md) applies to the positive construction.
* For the consequences of the strip method, start with [directional mass](directional.md) for the tools shared by [period area](area.md), [global gap counting](energies.md), [excitation at the critical angular scale](arcs.md), [counting smaller gaps](blocks.md), the [transmission estimate](transmission.md) and the [global inverse-cube estimate up to logarithms](count.md). The [angular sector argument](sectors.md) extends the global count to smaller widths. The [velocity estimate](velocity.md) gives a local count at all widths. The [variance estimate](variance.md) adapts the main upper proof using constraints on the exceptional directions. The [local state count](dilute.md) also uses a signed resolvent estimate. For examples in the other direction see [multiple gaps](multigap.md). The final two appendices treat [shorter periods](warped.md) and [prescribed period lattices and filling fractions](lattice.md).

## 2. Spectra and normalization (proved)

Use \(x'=\sqrt{a\lambda_0}\,x\) at any test energy \(\lambda_0>0\). The mass in the new coordinates is \(\rho(x')=\varepsilon(x)/a=1+\epsilon V(x')\) with \(|V|\le1\), and the spectral parameter becomes \(\lambda/\lambda_0\) in both problems. The lattice simply changes scale. In this section one may take any \(0<\epsilon\le 1/5\).

On a reciprocal translate \(k+\Gamma\), let \(D=-\mathrm i\nabla\) denote the column gradient with symbol \(p\in k+\Gamma\), and \(D^*\) the row with symbol \(p^T\). The Fourier basis on the cell uses normalized area measure. A scalar cell multiplication \(V\) acts by a convolution with entries \(V_{p-p'}\), so equivalently each component of a vector uses the same scalar cell multiplication. Here and below, identities with convolution by a measurable function can be obtained by the following bounded approximation. On the lattice torus convolve with products of the positive trigonometric kernels \(n^{-1}|\sum_{j=0}^{n-1}\exp(\mathrm i j t)|^2\) in the two lattice coordinates of period \(2\pi\). Each has normalized integral one and tends uniformly to zero away from zero modulo \(2\pi\) by geometric summation. This gives convergence in cell \(L^2\) by translation continuity, preserving the supremum bound. It also gives completeness of the Fourier basis and \(\sum_{q\in\Gamma}|V_q|^2\le1\). Bounded multiplication then converges strongly by density of bounded functions.

For TM use the mass-weighted problem, equivalently \(\rho^{-1/2}A\rho^{-1/2}\) on ordinary \(L^2\), with \(A=D^*D\). Its domain is \(\rho^{1/2}D(A)\), by testing the form \(\|D\rho^{-1/2}u\|^2\) on \(\rho^{1/2}D(D)\). For TE put \(T=\rho^{-1/2}D\) on the maximal gradient domain. The TE operator with form \(\|Tu\|^2\) is \(T^*T\). Here \(T\) is closed and densely defined, and \(T^*=D^*\rho^{-1/2}\) with domain \(\rho^{1/2}D(D^*)\). Its reverse product is
\[
         TT^*=\rho^{-1/2}A\rho^{-1/2},\qquad
                 A=DD^*,\quad A(p)=pp^T
\]
on \(\rho^{1/2}D(A)\). Matrix Fourier multipliers use their maximal domains. For instance the condition \(\sum|p|^2|p^T f(p)|^2<\infty\) for \(f\in L^2\) implies \(f\in D(D^*)\) as well. These descriptions require no differentiation of the coefficient.

The two products agree in nonzero spectrum. Indeed the block operator with off-diagonal entries \(T^*,T\), domain \(D(T)\oplus D(T^*)\), is self-adjoint by taking adjoints (the indicated formula for \(T^*\) also gives \(T^{**}=T\)). It anticommutes with \(\operatorname{diag}(1,-1)\). Its sign by spectral calculus is off diagonal and unitary off the kernel and commutes with its square. Thus it interchanges the two restrictions of the square off the respective kernels.

For clarity the union over all in-plane quasi-momenta is closed. On a compact set of \(k\)'s, with coordinates indexed by \(\Gamma\), the closed forms of the scalar TM and TE operators after adding identity are uniformly equivalent to the squared norms on \(\rho^{1/2}H^1\) and \(H^1\) of the torus, respectively. Here \(H^1\) means the Fourier space with weight \(1+|q|^2\) in squared norm. The forms differ at \(k,k'\) by \(O(|k-k'|)\) times the product of those norms, by expanding \(k+q\). Thus the inverses at \(-1\) vary continuously in operator norm. Indeed a solution with source \(f\) has form norm at most a uniform constant times \(\|f\|\), by testing with itself. Subtract the two form identities and test with the solution difference. This gives the same estimate times \(O(|k-k'|)\) on the difference. For a convergent sequence of spectral points at bounded energies, take a subsequence with \(k\) converging in the closed fundamental cell and apply this norm continuity to \(1/(1+\lambda)\) for the positive shifted inverses. The spectral theorem and the Neumann series give closedness. Periodic relabeling is understood. This also identifies the union with the periodic whole-space spectrum, by grouping the Fourier transform into translates and using the same continuity. More explicitly, each inverse at \(-1\) acts fiberwise by the form identities, first for bounded sets of Fourier labels, then by density in the form norm. A uniformly separated real value for the fiber inverses has a bounded inverse on the direct integral after subtraction. Conversely an approximate unit eigenvector in one fiber works in a neighborhood by norm continuity, giving whole-space approximate unit eigenvectors after multiplication by normalized neighborhood indicators.

In either polarization let \(H=A-\rho\), \(H_0=A-1\), with the respective free \(A\) above. Set
\[
    g=\inf_k\operatorname{dist}(0,\sigma(H(k))),\qquad
    d_1=\operatorname{dist}(1,\text{normalized spectrum}).
\]
Then
\[
               (1-\epsilon)d_1\le g\le(1+\epsilon)d_1,\qquad
               g\le\epsilon .                                   \tag{3}
\]
In fact, for each \(u\in D(A)\) the residual of the mass-conjugated operator at 1 on \(\rho^{1/2}u\) is \(\rho^{-1/2}Hu\). Take infima of ratios of norms. For a self-adjoint operator the infimum of the unit residual is its spectral distance, by the multiplication representation. For the upper bound on \(g\) use a unit plane wave with \(|p|=1\) (take the vector parallel to \(p\) in TE), available for some \(k\). This gives distance to 1 at most \(\epsilon/(1-\epsilon)<1\) in the mass-conjugated problem, so an added zero from reversing the TE product has no effect.

In original units this proves there is spectrum within \(\lambda_0\delta/2\) of every \(\lambda_0>0\). Hence every hole under discussion lies in a gap with positive finite endpoints, and \(w\le\delta\) at any gap midpoint. For a gap containing \(1/a\), this implies (2) when the period is \(2\pi/\gamma\). Finally an interval \((1-d,1+d)\) excluded in normalized units gives relative width at least \(2d\) for its containing gap, by monotonicity of \(2(b-1)/(b+1)\) in the ratio \(b=\lambda_+/\lambda_-\).

## 3. One dielectric, one interval (proved)

Take \(\lambda_0=1/a\), so there is no spatial dilation. Use the real \(Q\) from Lemma P and set
\[
                        \varepsilon=a(1-h^2 Q).
\]
The square period is \(2\pi/\gamma\) in each direction. Lemma P gives
\[
              h^2\|Q\|_\infty\le 2\cdot10^6\pi^2N^{-3/2}
                         \le .2\delta\le\epsilon ,
\]
so \(1\le\varepsilon\le1+\delta\). By Lemmas L and P, on every fiber for both scalar matrices \(U=U_{\rm M},U_{\rm E}\) defined in lower.md,
\[
 \|J^{-1/2}(d+U(Q))J^{-1/2}z\|\ge (10^{-5}-10^{-8})\|z\|,
 \qquad d(p)=(|p|^2-1)/h^2,\quad J=1+|d| .
                                                                    \tag{4}
\]
In particular \(S=d+U(Q)\) on the domain of \(d\) is invertible with inverse norm \(<2\cdot10^5\). The weighted operator \(B\) in (4) is bounded self-adjoint and bounded below in norm, hence invertible. The formula \(J^{-1/2}B^{-1}J^{-1/2}\) gives the inverse of \(S\), since it solves the equation coordinatewise and \(U(Q)\) is bounded, which puts the solution in the diagonal domain.

For TM, \(H/h^2=S\). For TE, decompose the two components at each \(p\) along the unit vector \(a(p)\) of lower.md and perpendicular to it, including the arbitrary convention at \(p=0\). The first diagonal block of \(H/h^2\) is then \(S\) with \(U_{\rm E}\). The second is \(D_0=-h^{-2}I+Q_\perp\). Both \(Q_\perp\) and the off-diagonal block \(C\) have norm at most \(\|Q\|_\infty\). Thus
\[
 \|D_0^{-1}\|\le h^2/(1-\epsilon),\qquad
       \|C D_0^{-1} C^*\|\le 8\cdot10^{13}/N<10^{-8}.
\]
The Schur complement \(S-CD_0^{-1}C^*\) has inverse norm below \(2\cdot10^5\) by (4) with the same perturbation in the middle (or by the unweighted lower bound \(10^{-5}-10^{-8}\) following from (4)). The triangular factors for elimination and back substitution have norms \(\le 1+\epsilon/(1-\epsilon)<2\). The domain is \(D(d)\) in the first component and all of \(\ell^2\) in the second, so these substitutions solve on the required domain. Consequently \(g\ge10^{-6}h^2\) in both problems by the inverse bounds.

Equation (3) now excludes at least \((1-5\cdot10^{-7}h^2,1+5\cdot10^{-7}h^2)\) in normalized energy simultaneously. By §2 this proves the width and period assertions. Finally \(N\le 2N_0\le 2\exp(10^8)\delta^{-2/3}\) gives (1).


## 4. Upper bound and the scalar comparison (proved)

Take \(\lambda_0\) to be a gap midpoint for either polarization and normalize as in §2. We will show
\[
                w\le 2^{170}\delta^{4/3}.
                                                                    \tag{5}
\]
Set
\[
                   t=2^{160}\epsilon^{4/3}.
\]
If \(t\ge\epsilon\), then \(w\le\delta\le3t\) suffices. In the rest of the proof \(t<\epsilon\), hence \(\epsilon<2^{-480}\). In particular \(\epsilon^2\le t\) and \(t^{3/2}=2^{240}\epsilon^2\).

Put \(f_l(s)=l^2/(s^2+l^2)\), \(E(\xi)=|\xi|^2-1\), \(F(\xi)=f_{2\epsilon}(E(\xi))\) and \(B_0=f_{2\epsilon}(H_0)^{1/2}\). On each fiber we have
\[
              g\|u\|\le\sqrt2\,\|B_0 H u\|.                         \tag{6}
\]
Indeed \(g>0\) by (3), and
\(\|H_0H^{-1}\|\le1+\epsilon/g\le2\epsilon/g\). Thus
\(\|B_0^{-1}H^{-1}\|\le\sqrt2/g\) by squaring the vector norm. Pair \(B_0 H u\) against \(B_0^{-1}H^{-1}v\) for arbitrary unit \(v\). This proves (6) on the domain and hence everywhere since \(B_0 H\) extends to a bounded operator.

Use coordinates \(\xi=(p,z)\) in **in-plane momentum**, so \(z\) here has nothing to do with a third spatial direction. For a nonnegative family \(X\) denote by \(\mathcal T(X)\) the integral of its ordinary fiber trace against \(dk\) over one reciprocal cell, with no normalization. For covariant families (those relabeled by reciprocal translations) this equals the integral of the diagonal entry at label zero over \(\xi\in\mathbb R^2\), including the sum over components, by tiling the plane. We use \(\|X\|_{\mathcal T,2}^2=\mathcal T(X^*X)\), also for rectangular families.

Let \(b\) be uniform in \([1/4,1/3]\), and let \(P\) project onto the strip \(p\in D=[-b,b]\), with the entire \(z\) axis allowed. Use
\[
 d(p)=\sqrt{1-p^2},\qquad G(p)=(2d(p))^{-1/2},\qquad B=PGVGP .
\]
Take two copies of the scalar strip, indexed by \(\sigma=+1,-1\). Define
\[
 \begin{split}
   A_\sigma&=\sigma z-d(p),\qquad \mathbb A=A_+\oplus A_-,\\
   S y&= G(y_++y_-)\quad\text{extended by zero to the plane},\\
   \widetilde L&=\mathbb A-\epsilon S^* V S,\qquad
   \mathcal P={\bf1}_{(-4t,4t)}(\widetilde L).
 \end{split}                                                        \tag{7}
\]
The four blocks of \(S^* V S\) are all \(B\).

**Lemma U (proved in [strip.md](strip.md)).** With these parameters the scalar operator in (7) satisfies
\[
                  N_*:=\mathbb E_b\mathcal T(\mathcal P)\ge t .      \tag{8}
\]
This is the log-free strip count of the supplied seed2/wg2-upper. Its proof in the appendix controls both signs and arbitrary Fourier transfers, with the scalar \(V\) of the normalized problem. The next step gives the same order for TE even though (7) lacks its polarization factors.

## 5. Oriented synthesis (proved)

Write \(\Xi\) for the projection choosing the plus copy for \(z\ge0\) and the minus copy for \(z<0\). Put \(J=S\Xi\). For \(y=\mathcal P y\),
\[
 \|\mathbb A y\|\le6\epsilon\|y\|,\qquad
 \|(1-\Xi)y\|\le12\epsilon\|y\|,\qquad
 \|Jy\|\ge\tfrac12\|y\|,\qquad
 \mathcal P\le2 f_{6\epsilon}(\mathbb A).                            \tag{9}
\]
Indeed \(\|S\|\le\sqrt2\), inactive copies have \(|A_\sigma|\ge1/2\), and \(1/\sqrt2\le G\le1\). The last bound follows from
\(\|f_{6\epsilon}(\mathbb A)^{-1/2}\mathcal P\|\le\sqrt2\) by multiplying the resulting bounded operator on the left by \(f_{6\epsilon}(\mathbb A)^{1/2}\) and taking the product with its adjoint. The axial integral of the weight gives \(N_*<\infty\).

On the active copies \(E=2d A_\sigma+A_\sigma^2\). With \(K=(G^{-1},G^{-1})\Xi\), extended by zero, we have \(KS^*=P\), and
\[
 F^{1/2}P(E-\epsilon V)J y
     = F^{1/2}\big(K\widetilde L y+J\mathbb A^2 y
                        +\epsilon PV(S-J)y\big).                   \tag{10}
\]
The middle expression is understood coordinatewise after the filter. It only needs \(y\in D(\mathbb A)\) because on active entries
\(F^{1/2}|A_\sigma|\le4\epsilon\), from \(|z|+d\ge1/2\). The three norm costs for unit \(y\) are at most \(4\sqrt2 t,\ 24\epsilon^2,\ 12\sqrt2\epsilon^2\), totaling at most \(50t\).

For TM put \(R(\xi)=1\). For TE choose
\[
                        R(\xi)=\operatorname{sgn}(z)\,\xi/|\xi|,    \tag{11}
\]
with positive sign at \(z=0\) and \(R(0)=(0,1)^T\). In both cases \(R\) gives an isometry into the physical space of the pencil \(H\), with \(H_0 R=R E\). In TE the multiplier \(B_0\) is \(F^{1/2}\) on this direction, and at most \(2\epsilon\) on its orthogonal complement. In particular the perpendicular part of \(B_0 H R J y\) costs at most \(2\epsilon^2\|y\|\). Its parallel scalar coordinate is
\[
     R^* B_0 H R J y
       =F^{1/2}P(E-\epsilon V)J y-\epsilon\, C y,
  \qquad C=F^{1/2}(R^* V R-PV)J.                                  \tag{12}
\]
The same formulas apply for TM with zero perpendicular part. To treat the second term without assuming that \(V\) is concentrated near forward or backward transfers, we prove
\[
           \mathbb E_b\|C\mathcal P\|_{\mathcal T,2}^2
                         \le 2^{24}\epsilon^2 .                   \tag{13}
\]

### Two-circle estimate

For any transfer \(q=(u,v)\) put \(\eta=\xi+q\), \(E'=E(\eta)\),
\[
         D_q(\xi)=|E(\xi)|+|E'|+|\det(\xi,\eta)| .
\]
For both choices of \(R\),
\[
 \mathbb E_b\!\left[{\bf1}_{p\in D}
     |R(\eta)^*R(\xi)-{\bf1}_{p+u\in D}|^2\right]
                        \le 128\,D_q(\xi).                         \tag{14}
\]
To see this, first
\[
                  \min(|\xi-\eta|,|\xi+\eta|)\le5D_q(\xi).
\]
When \(|E|+|E'|\ge1/2\) use \(|\xi|+|\eta|\le2+|E|+|E'|\). Otherwise both lengths are at least \(1/\sqrt2\). Choose the sign giving angle \(\theta\le\pi/2\). The radial difference is at most \(|E|+|E'|\) and the remaining displacement costs at most \(\sqrt2\min(|\xi|,|\eta|)\sin\theta\le2|\det(\xi,\eta)|\). Now the probability of starting inside and landing outside is at most
\[
       12\,\big||p+u|-|p|\big|
       =12\min(|u|,|2p+u|)\le60D_q(\xi),
\]
using the centered strip. The squared factor on such an exit is at most one.

If both points are inside, only TE needs a bound. For \(|E|+|E'|\ge1/2\) use \(4\le8D_q(\xi)\). Otherwise the absolute axial coordinates are each at least \(\sqrt{1/2-1/9}\), with transverse coordinates at most \(1/3\) in modulus. Thus the two vectors in (11) make the acute or zero angle chosen above. We have \((1-\cos\theta)^2\le\sin\theta\le 2|\det(\xi,\eta)|\). This proves (14). The orientation in (11) ensures small error also for opposite points.

For any \(l>0\), uniformly in \(q\),
\[
     \int_{\mathbb R^2} f_l(E) f_l(E') D_q(\xi)\,d\xi
                       \le 2\pi^2 l^2 .                            \tag{15}
\]
Indeed \(\int f_l(E)\,d\xi\le\pi^2 l\) by polar integration, and \(|E| f_l(E)\le l/2\), also with primes. For \(q\ne0\), take coordinates \((x,y)\) along \(q\) and perpendicular to it. The map to \(E,E'\) has absolute Jacobian \(4|q||y|=4|\det(\xi,\eta)|\) and multiplicity at most two off \(y=0\), since \(E'-E=2|q|x+|q|^2\) and \(E=x^2+y^2-1\). Thus the determinant term costs at most \(\pi^2 l^2/2\) by two one-dimensional substitutions. It vanishes for \(q=0\).

To prove (13), use \(\|C\mathcal P\|_{\mathcal T,2}^2=\mathcal T(C\mathcal P C^*)\), (9), and unfold the free weights. At the input momentum only one copy is active. The bound is
\[
 2\sum_{q\in\Gamma}|V_q|^2\int_{\mathbb R^2} F(\eta)
    \,\mathbb E_b\!\left[
    {\bf1}_{p\in D}G(p)^2 f_{6\epsilon}(|z|-d(p))
      |R(\eta)^*R(\xi)-{\bf1}_{p+u\in D}|^2\right]\,d\xi .         \tag{16}
\]
For \(|z|>2\) the axial weight is at most \(144\epsilon^2/z^2\), giving an integral at most \(4\cdot144\epsilon^2\) since the strip has width at most one. For \(|z|\le2\) bound the axial weight by \(f_{24\epsilon}(E)\) using \(|z|+d\le3\), and \(F(\eta)\le f_{24\epsilon}(E')\). Apply (14), (15) and \(\sum|V_q|^2\le1\). This gives (13) since \(2(4\cdot144+128\cdot2\pi^2\cdot24^2)<2^{24}\).

### Conclusion

Apply (6) to the columns of \(R J\mathcal P\) and take the square-sum norm, integrating over \(k,b\). By (9)–(13),
\[
             \frac{g}{2\sqrt2}\sqrt{N_*}
               \le 52 t\sqrt{N_*}+2^{12}\epsilon^2 .
\]
By (8), \(2^{12}\epsilon^2\le t\sqrt{N_*}\), so \(g\le 2^8 t\). Equation (3) at the gap midpoint gives \(w\le 2g/(1-\epsilon)\le2^{10} t\), proving (5). Containment gives this upper bound for the complete gap as well.

**Numerical.** [oriented.py](scripts/oriented.py) tests (6), (9)–(16), including large, small, forward and opposite transfers, direct quadrature and the synthesis with matrices mixing the two axial signs. See [output](output/oriented.txt). These tests do not enter the proof.


## 6. Evidence, failed approaches and dependencies

**Proved, computer assisted.** The precise finite inputs to the common lower bound are (9) and the endpoint bounds following (10) of [angles.md](angles.md), and the bounded-range part of (C1) in [chords.md](chords.md). They are integer checks at fixed sizes, independent of contrast. The continuum and tail estimates are analytic. The bounded product uses a finite probabilistic existence argument. Its sign vector need never be found at the enormous size imposed here. All conclusions concern actual spectral gaps, with no identification of a finite plane-wave cutoff with the full spectrum.

**Refuted.** The unmodified TE substitution in the angular lemma fails by the change of inertia in §8 of angles.md. This explains the need to revisit the TM construction. Theorem R of [raw.md](raw.md) gives a physical failure for two variants. Theorem V of [rotation.md](rotation.md) proves a deterministic version with finer rounding. On the original nearest grid with independent uniform fourth roots, the auxiliary inverse estimate (R9) fails by [discrete.md](discrete.md). This is a limitation of the obstruction proof. Theorem H works on that grid with the correction. No uniqueness of the correction is claimed.

**Numerical and unsuccessful approaches.** Direct use of a larger norm bound in both signs of the angular inverse comparison lost too much in the chord test. I used the shifted upper estimates only on the positive side and a different ordered matrix on the negative side. Several attempted parameter choices for the upper majorant failed the finite test. Failure of that sufficient test is inconclusive about gaps. The exploratory scripts and logs contain these trials. Small polygons also need not have the coverage or three-shift count used in the proofs, as recorded in lower.md and product.md. Tests of the spectral reduction and final scaling are in [spectra_test.py](scripts/spectra_test.py) with [output](output/spectra_test.txt). Other diagnostics are linked at the ends of the appendices. All floating-point tests are separate from the proof.

**Reproduction.** From the task directory run `bash submission/reproduce.sh proof` for the three finite checks of (1) and an additional junction margin for Theorem W using Python 3 and GNU C++17. The [script](reproduce.sh) also accepts `secondary` for an independent reconstruction of the chord inequalities with the saved witness, `ubsan` for an instrumented build, and `diagnostics` for the small numerical tests. The programs and recorded outputs accompany the proof. See report.md for details.

**Seed dependencies.** I used the supplied unrefereed seed2 attempts as starting arguments. From `wg3-lower2d` I used the rounded polygon and lifting method, the regular angular comparison and its exact endpoint and chord checks, and the bounded product and triple-count method. For the optional results I adapted the disk moment construction and the variable angular spacing of that attempt, including the singular kernel comparison from warp_angular.md. I checked these arguments and give the versions used here, including their proofs. The modified lists, the two small-offset junction comparisons, their new chord checks, the treatment of even lags and the TE lift are needed for the common construction. From `wg2-upper` I used the normalization, preconditioning and integrated trace arguments of NOTES.md, the counting and synthesis methods of planar.md, and the one-strip time estimate of planar_sharp.md. I checked and rederive the needed scalar count in strip.md. The orientation and joint discrepancy bound (11)–(16) allow use of that one scalar count for TE. The optional results also draw on axial averaging in its NOTES.md §5 and the detuning filter of index_2d.md. The estimates for smaller gaps adapt the change of coordinates of `uniform.md` §§1,10–11 and the pressure test of `quadratic.md` §§3–5 in the same seed. The area and shortest-period powers match scalar claims of `wg3-lower2d/complexity.md`, with the proofs here applying to both polarizations. No width, existence or optimality statement in the seeds is taken as a theorem.

**External source.** I opened K. Pankrashkin, [*Spectral theory of differential operators*, Oldenburg, April–July 2022](https://uol.de/f/5/inst/mathe/personen/konstantin.pankrashkin/spec22/spectral-2022-lectures.pdf). I use Theorem 1.37, Proposition 1.39 and Corollary 1.41 for the unitary Fourier transform, weak derivatives and Sobolev spaces, Definition 1.59 and Theorem 1.61 for the form operator, Proposition 2.7, Theorems 3.8 and 3.11 and Corollary 3.17 for spectral representation, bounded Borel calculus and spectral distance, and Theorem 4.13(i) for bounded self-adjoint perturbations. The Hilbert spaces here are separable. For the closed forms, adding the identity makes the forms positive and coercive on their indicated complete form domains. The rest uses elementary calculus, measure, linear algebra, series and probability, with the less immediate estimates proved above or in the appendices. The external results precede the 2026-12-24 freeze.

