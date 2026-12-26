# Results and proof dependencies

[NOTES.md](NOTES.md) contains the summary, conventions, sources and the complete proofs of Theorems 1–3. The sections below give the other statements with links to their proofs. All theorem numbers refer to this submission. Use \(0<\delta\le1/2\), the squared-frequency relative width \(w\), and the reciprocal vectors in the mid-gap variables of NOTES.md. In Maxwell the profile whose coefficients \(v_q\) are used is \((\varepsilon-1)/\delta\). Letter conventions within a proof are local.

## Reading routes

The first three routes below are independent ways of proving the class alternative in the question. The first two upper bounds are short. The later routes treat more general spectra or investigate other aspects of the question. Each linked chapter specifies the estimates it borrows.

| Goal | Read in this order |
|---|---|
| Both 3D problems with bounded Fourier support size or absolute sum, no spacing restriction | [NOTES §§2–3](NOTES.md#2-residual-tests-at-energy-1). For improvements see §4, [WEIGHTS](WEIGHTS.md) for scalar, [FLUX](FLUX.md) for Maxwell, or [WIENER](WIENER.md) and [GROWING](GROWING.md) for both |
| Arbitrary scalar profiles on orthogonal axes, including uniform errors of order \(\delta\) in the normalized profile | [NOTES §§2,5](NOTES.md#5-separable-media-with-arbitrary-bounded-profiles). For the matching power from below read [LADDER](LADDER.md) |
| Arbitrary plane plus line in the scalar equation | [NOTES §2](NOTES.md#2-residual-tests-at-energy-1), [EVOLUTION](EVOLUTION.md). The earlier two-log proof [ENERGY](ENERGY.md) gives another energy estimate |
| Necessary periods and band index for each scalar factor | [NOTES §2](NOTES.md), [EVOLUTION](EVOLUTION.md), [PRODUCT](PRODUCT.md) |
| Number and range of frequencies in the scalar class | [SECTORS S.1](SECTORS.md) and [REVERSAL](REVERSAL.md) for obstructions. [LADDER](LADDER.md) and [BANDLIMIT](BANDLIMIT.md) for examples |
| Arbitrary plane plus line for Maxwell | [SECTORS S.1–2](SECTORS.md), [MULTISCALE M.2–3](MULTISCALE.md), [SLABS](SLABS.md). See also [GRATINGS](GRATINGS.md) for nonorthogonal reflection systems |
| Unrestricted slow structure with a condition only near backscattering | [SECTORS S.1–6 and S.8](SECTORS.md), [MULTISCALE M.1–3](MULTISCALE.md), [CURVED](CURVED.md). These three chapters form the angular argument |
| Radially distributed power near length two, flat Fourier intensities or independent sign changes | Angular argument, [FILTER §§3–5](FILTER.md), [RADIAL](RADIAL.md). For the last two add the period proof from [SKEW §1](SKEW.md) and [DIFFUSE](DIFFUSE.md) |
| Strongest radial and unrestricted bounds | Angular argument, [FILTER §§3–5](FILTER.md), [RADIAL](RADIAL.md) and [TILTED](TILTED.md). This route does not use the propagator estimates |
| Strongest period and deformation bounds | Add [PRISMS](PRISMS.md), [PERIOD](PERIOD.md) with [SKEW §1](SKEW.md), [ESCAPE](ESCAPE.md) and [OUTPUT](OUTPUT.md) |
| Large or small dilations of interfaces of bounded area | Angular argument, [DETUNING](DETUNING.md), especially D.6 |
| Arbitrary skew and stretching of the cell, and squared-mean errors | Angular argument, [ESCAPE](ESCAPE.md), [DETUNING](DETUNING.md), [PRISMS](PRISMS.md) through P.5, [PERIOD](PERIOD.md) K.1–6 with the replacement in [SKEW](SKEW.md) §1, then SKEW §§2–4 |
| Tubes, angular separation, translated correlations, or a gain from small mean square | Angular argument, then respectively [PRISMS](PRISMS.md), [CONES](CONES.md), [DECORRELATION](DECORRELATION.md) and [COMPACT](COMPACT.md) using [RAYS R.1](RAYS.md), or [ROWS](ROWS.md) |
| Exceptional backscattering in just a shrinking axial belt | Angular argument, [CONES](CONES.md), [LAYERED](LAYERED.md), [AXIAL](AXIAL.md), [TRAP](TRAP.md) and for arbitrary axial bandwidth [DETUNING](DETUNING.md) and [AXIAL_ALL](AXIAL_ALL.md) |
| Why a count of strongly coupled states alone can overestimate gap size | [TRAP](TRAP.md), lower example in the proof of (T2), and the independent scalar upper bound [EVOLUTION](EVOLUTION.md) |
| Earlier unrestricted upper bound and period estimate | Angular argument, [PATCH J.4](PATCH.md), [RAYS](RAYS.md), [FOCUS](FOCUS.md), [FILTER](FILTER.md). For period size add [PRISMS](PRISMS.md) and [PERIOD](PERIOD.md) |
| A local test with one propagation direction | [PATHS](PATHS.md), independently of the angular argument for (W1)–(W12). For the three-pair improvement see [FLUX](FLUX.md) and [SPIN](SPIN.md) |
| Binary gratings with many vectors of exactly the same length | Angular argument, [RAYS R.1](RAYS.md), [DECORRELATION D.1](DECORRELATION.md), [COMPACT §§1–2](COMPACT.md), [SPHERES](SPHERES.md). For fewer carriers see [PERMUTATIONS](PERMUTATIONS.md) for arbitrary phases or [BINARY](BINARY.md) for random phases |
| Arbitrary frequencies above 3 and a matching power for binary scalar stacks | [NOTES §§2–3](NOTES.md), [EVOLUTION](EVOLUTION.md), [LAMELLA §§1–2](LAMELLA.md). For the lower bound add [LADDER](LADDER.md) and LAMELLA §3. For the Maxwell plane and line upper bound use [SLABS](SLABS.md) |
| Reduction to binary coefficients or a prescribed group of periods | [NOTES §2](NOTES.md), [LAMELLA §§1,3–4](LAMELLA.md), [CUBIC](CUBIC.md) for Maxwell, and [LATTICE](LATTICE.md). The reductions are independent of the lower bounds |
| Smooth scalar permittivities with complete Maxwell gaps | [LADDER](LADDER.md), [MAXWELL](MAXWELL.md). For the second construction read V.1–2 and V.5–6 of MAXWELL and [MIXED](MIXED.md) |

## Statements

* **Theorems 1–3 (proved, [NOTES.md](NOTES.md)).** The bounds for absolute Fourier sums, fixed scalar mode counts, and sums of orthogonal profiles are stated and proved there.

* **Theorem 4 (proved, [full proof in LAYERED.md](LAYERED.md)).** Decompose reciprocal vectors into axial and transverse components along any one reciprocal direction. Write \(Q\) for transverse length and \(p=|q|\). In both 3D problems,
  \[
    w\le 10^{20}\delta^2\log^5(2/\delta)\,(1+\mathcal J_e),\qquad
    \mathcal J_e=\sum_{0<Q\le4,\ |q_z|\le4}
       \frac{|v_q|^2}{p}\left(1+\frac{1}{\sqrt{Q^2|1-p^2/4|+\delta(Q+\delta)}}\right).
  \]
  This includes an arbitrary layered background plus arbitrary bounded 3D structure with its nonaxial spectrum in that box away from \(Q=0\) and \(p=2\). Neither Fourier summability nor smallness of this added profile is needed. The proof treats the axial operator exactly in a finite Fourier cylinder, then estimates pairs of its spectral projections after integrating out two transverse variables. It uses the counting idea of seed C Lemma 1, re-proved in finite dimensions.

* **Theorem 5 (proved, [full proof in GRATINGS.md](GRATINGS.md)).** In either 3D problem suppose the Fourier support lies on a fixed finite set of lines permuted by reflection across each of their normal planes. Then \(w\le K^{700}\delta^2\log^2(2/\delta)\) with \(K\) specified in G.2. For example all nine grating directions given by the coordinate axes and face diagonals may be used simultaneously, with any number of harmonics per direction. This permits nonsummable spectra, slow variations on multiple nonorthogonal axes, and resonant harmonics at \(p=2\).

* **Theorem 6 (proved, [full proof in LADDER.md](LADDER.md)).** In the scalar problem in 3D and 2D the supremum over the orthogonally separable subclass satisfies
  \[
      W_{d,\mathrm{sep}}(\delta)\ge 10^{-7}\delta^2/\log(2/\delta).
  \]
  The examples have identical smooth profiles on all axes, with a cubic or square cell of side at most \(2\cdot10^{13}\lceil10^5\delta^{-2}\log(2/\delta)\rceil\) in mid-gap wavelengths. In particular, by Theorem 3, \(\lim_{\delta\downarrow0}\log W_{3,\mathrm{sep}}(\delta)/\log\delta=2\). The same limit holds with fixed \(K\delta\) uniform errors allowed in the normalized profile. The examples also give the indicated lower bound for unrestricted scalar media.

* **Theorem 7 (proved, [full proof in SECTORS.md](SECTORS.md)).** In both 3D problems let \(0<h\le1/4\). Suppose the root-mean-square gradient of the part at \(|q|<h\) is at most \(K\delta\), and \(||q|-2|<h\) has squared Fourier mass at most \(K\delta\) outside \(N\) balls of radii \(K\delta\) centred in that annulus. Then
  \[
         w\le (10^5/h)^{40}\big(1+K+\sqrt K+\sqrt{N(1+K)}\big)
                   \delta^2\log^6(2/\delta).
  \]
  In particular one may modulate a finite set of carriers, including backscattering ones, by arbitrary envelopes band-limited to \(K\delta\) in all three coordinates. Unlimited additional harmonics separated from 0 and 2 are allowed. The more general (S1) controls tails. The proof keeps all couplings within angular sectors, using a two-parameter spectral averaging formula and a separate trace norm estimate at their boundaries.

* **Theorem 8 (proved, [SECTORS.md, §S.8](SECTORS.md#s8-uniform-estimate-for-an-entire-low-frequency-annulus)).** In Theorem 7 replace the gradient condition by
  \[
      |q|\le a\ \text{on occupied modes below }h,\quad
      a\sum_{0<|q|<h}\frac{|v_q|^2}{\max(|q|,\delta^2)}\le K,\qquad 0<a\le h .
  \]
  The very same bound holds. This includes all low modes in an annulus \(a/K\le|q|\le a\) at **any** slow scale, or in a ball with sufficient decay of Fourier mass near its centre. The constant does not depend on \(a\). For instance \(a=\delta^{1/3}\) with order-one Fourier power in that annulus satisfies neither the small-gradient hypothesis in Theorem 7 nor the bounded slow norm of seed C. The proof removes a controlled rank in a strip about the angular boundaries.

* **Theorem 9 (proved, [MULTISCALE.md](MULTISCALE.md)).** In both 3D equations fix \(0<h\le1/4,\ A=10^5/h,\ K\ge1\). Allow arbitrary occupied lengths below \(h\) in \([0,A^4\delta]\) and in \(m\) annuli \([a_i/K,a_i]\) with \(a_i\le h\). With the same hypothesis near 2 as in Theorem 7, the bound is
  \[
     w\le [(AK)^{100}\log^6(2/\delta)]^{m+1}
                 (1+\sqrt{N(1+K)}+\sqrt K)\delta^2 .
  \]
  There is no condition on the ratios \(a_i/a_j\), directions or number of Fourier modes. The proof iterates the angular boundary estimate on successively smaller cells in momentum space and proves a nonlinear version of the two-variable spectral average. See (M1) for the general tail estimate.

* **Theorem 10 (proved, [ENERGY.md](ENERGY.md)).** Suppose \(|V_0|\le1\) is an arbitrary bounded periodic function of two coordinates plus an arbitrary bounded periodic function of the perpendicular coordinate. Then for the scalar problem
  \[
       w(V)\le10^{17}\delta^2\log^2(2/\delta)+4\delta\|V-V_0\|_\infty.
  \]
  There is no Fourier condition on either part. The proof gives an estimate on energies deep inside gaps of arbitrary scalar additive potentials in dimensions 1–3. Combining this result with Theorem 6 also pins down the exponent two on the class of sums of a plane and a line.

* **Theorem 11 (proved, [CURVED.md](CURVED.md)).** For either 3D problem use \(0<h\le1/4\) and suppose only that \(||q|-2|<h\) has squared Fourier mass at most \(K\delta\) outside \(N\) balls of radii \(K\delta\) centred there. Then
  \[
      w\le (10^5/h)^{200}\big(1+\sqrt K+\sqrt{N(1+K)}\big)\delta^2\log^{100}(2/\delta).
  \]
  There is no low frequency restriction. See (C1) for the general tradeoff. The proof covers the sphere up to small area by patches with curved boundaries and estimates the interaction across each boundary using a spectral average weighted by the normal component of momentum. It uses S.1–S.6, (S19) and M.1–M.3.

* **Theorem 12 (proved, [MAXWELL.md](MAXWELL.md)).** There are smooth scalar permittivities giving
  \[
      W_{\rm M}(\delta)\ge e^{-31000}\delta^4/\log^{12}(2/\delta)
  \]
  with a cubic cell of side at most \(2\cdot10^{13}\lceil e^{30000}\delta^{-4}\log^{12}(2/\delta)\rceil\) mid-gap wavelengths for a realizing example. A first-order factorization relates a vector operator to the scalar ladders. Fast tensor oscillations implement a quadratic polarization correction, then finer scalar oscillations produce the tensor in the limit. See I.7 of [MIXED.md](MIXED.md) for a sufficient last fine scale.

* **Theorem 13 (proved, [CONES.md](CONES.md)).** For either 3D problem take \(0<\alpha\le.01,\ h=10^{-12}\alpha^2,\ B=(10^5/h)^{100000}\). Suppose that whenever \(0<|q|<2h,\ \big||Q|-2\big|<2h\) and both Fourier coefficients are nonzero we have \(|q\cdot Q|\ge\alpha |q||Q|\). Then
  \[
         w\le B^{1000}\delta^2\log^{100}(2/\delta).
  \]
  There is no power or clustering condition. A localized phase transform for the full slow operator is used on patches in the directions of backscattering. The transformed interaction estimate uses cancellation of the odd powers of the displacement from tangency on a pair of equal spheres.

* **Theorem 14 (proved, [RAYS.md](RAYS.md)).** For either 3D problem let the normalized profile be \(U+W\) with \(\|\partial^\gamma U\|_\infty\le K\delta^{3|\gamma|/2}\) through order 120, including the order-zero bound, and let \(W\) have Fourier support in \(|q|\ge h>0\). Then
  \[
          w\le C(K)(1+(h^{-1}+h^{-8})\|W\|_2^2)
                            \delta^2\log^6(2/\delta).
  \]
  Here \(K\ge1\) and \(C(K)\) is explicit in (R1), which also gives a weighted version. This includes an arbitrary bounded slow part supported at \(|q|\le K_1\delta^{3/2}\) and arbitrary fast structure, with no restrictions near length 2. A finite-time propagator controls products of two spectral kernels by stationary phase in time and two transverse spatial variables.

* **Theorems 15 and 15a (proved, [PRISMS.md](PRISMS.md)).** In either 3D problem take \(0<h_0\le1/4,\ A=10^{40}/h_0,\ K\ge1\). Suppose each occupied \(q\) in \(\big||q|-2\big|<h_0\) lies within \(K\sqrt{\max(\delta,||q|-2|)}\) of one of \(N\) lines through zero. Then
  \[
         w\le A^{1000}(1+N^2(1+K)^4)\delta^2\log^{120}(2/\delta).
  \]
  There is no slow condition. The \(N\) axes may even be chosen separately on dyadic bins of distance from length 2. See (P1),(P16) for versions allowing exceptions and a better dependence on \(K\) for fixed tube width. This includes arbitrary sums of finitely many one-variable profiles in directions with no reflection-group condition. Near a chosen axis the proof uses a displacement of fixed size along the axis and a shrinking transverse displacement with independently translated partitions.

* **Theorem 16 (proved, [DECORRELATION.md](DECORRELATION.md)).** In either 3D problem suppose \(V=U+W\), both periodic for \(\Gamma\), with \(U\) periodic for \(\Lambda\supset\Gamma\), \(\|U\|_\infty\le K\), and squared Fourier mass at most \(K\delta\) for \(U\) in \(||q|-2|<h\), where \(K\ge1,\ 0<h\le1/4\). Suppose for a.e. \(|x-y|\le\delta^{-3}\)
  \[
      \frac1{|\Lambda/\Gamma|}\sum_{\gamma\in\Lambda/\Gamma}
                  W(x+\gamma)W(y+\gamma)\le\frac{K}{1+|x-y|}.
  \]
  Then \(w\le(10^5 K/h)^{1000}\delta^2\log^{120}(2/\delta)\). There is no slow frequency condition. The proof obtains linear growth up to logs for the local squared integral of an averaged spectral kernel. Section D.5 gives examples using many length-two waves with coprime phase orders under the translations.

* **Theorem 17 (proved, [PATCH.md](PATCH.md)).** In both 3D equations one can use just a patch of directions under the transfer condition (J1). In particular let the support consist of slow modes on \(N\) lines at \(|q|\le\beta/4\), arbitrary modes in \(||q|-2|\le\beta^2/100\), \(m\) additional pairs at arbitrary frequencies and any \(|q|\ge3\). For \(\alpha=1/[1000(1+m+N)],\ \beta=\alpha/(10^4\log(2/\delta)),\ B=(10^{17}/\beta^2)^{100000}\), we have \(w\le B^{1000}\delta^2\log^{120}(2/\delta)\). There is no angle condition between the slow and fast modes. The bound has the square power up to very large logarithmic losses. An alternative in (J2) allows arbitrary slow directions if one pair of opposite caps has little backscattering power.

* **Theorem 18 (proved, [FLUX.md](FLUX.md)).** For Maxwell with at most \(N\) pairs of nonconstant Fourier modes, set \(K=10^{20}(2N+1)^{100},\ G=K^{10^8}\). Then \(w\le G^{10}\delta^4\), uniformly even when frequencies coalesce. The proof estimates the motion of a spectral projection of a quadratic matrix pencil and constructs an approximately conserved angular cutoff through order three, including the effect of the two polarizations.

* **Theorem 19 (proved, [MIXED.md](MIXED.md)).** Smooth scalar permittivities give
  \[
              W_{\rm M}(\delta)\ge e^{-101000}\delta^4/\log(2/\delta)
  \]
  with cubic cell side at most \(2\cdot10^{13}\lceil e^{100000}\delta^{-4}\log(2/\delta)\rceil\) in mid-gap wavelengths. Here a combination of scalar carriers and weaker tensor carriers corrects the polarization terms of Theorem 12, leaving the logarithm from the scalar construction. This improves the asymptotic logarithm at a cost in the constant. For both Maxwell lower bounds, at most \(e^{332} M^2\) repetitions in each coordinate are needed for the fast argument of the final mixture (I.13), with the corresponding ceiling \(M\) from each construction.

* **Theorem 20 (proved, [AXIAL.md](AXIAL.md)).** In both 3D problems take \(0<\alpha\le .001,\ K\ge1,\ h=10^{-12}\alpha^2,\ B=(10^5/h)^{100000},\ Y=\log(2/\delta),\ d_0=10^{60}K\sqrt\delta Y\). Write \(Q\) for transverse length and \(q_z\) for the axial component along a reciprocal axis. Assume all modes below \(2h\) are axial and have \(|q_z|\le K\sqrt\delta\). Among all remaining modes just assume
  \[
            \sum_{|4-Q^2|\le d_0^2,\ |q_z|\le4d_0}|v_q|^2\le K d_0 .
  \]
  Then \(w\le [B(1+K)]^{1200}Y^{110}\delta^2\). This permits order-one power spread over the entire sphere of radius two without any assumption on correlations. A pair of axial phase transforms and an average along the curves of fixed transverse discriminant resolve tangencies outside the shrinking region.

* **Theorem 21 (proved, with an intermediate conjecture refuted, [TRAP.md](TRAP.md)).** In Theorem 20 call the sum on the left of the power condition \(Z^2\), and remove the condition. Then
  \[
        w\le [B(1+K)]^{1200}Y^{110}(\delta^2+\delta^{11/6}Z^{4/3}).
  \]
  In particular \(Z^2\le K\delta^{1/4}\) suffices for the square power up to logs. For the associated count of strongly coupled states this estimate matches, up to logs, a scalar example with a slow axial trap and planar waves. Even the number of singular values above one of the fast perturbation weighted on each side by \((|-\Delta-1-\delta U|+t)^{-1/2}\) can exceed the square rate by a power. Here \(U\) is the exact slow profile, \(t\) is a trial half-width parameter, and the count integrates over the reciprocal cell. The same failure occurs with the angular references in Theorem 11. The example has actual gaps of width **at most** the square rate by Theorem 22, so it refutes this intermediate estimate only.

* **Theorem 22 (proved, [EVOLUTION.md](EVOLUTION.md)).** Under the hypotheses of Theorem 10,
  \[
             w(V)\le 2\cdot10^5\delta^2+4\delta\|V-V_0\|_\infty .
  \]
  This log-free improvement uses a determinant of a compressed unitary evolution. For a Hermitian pencil \(H(x)=H_0+x\,\operatorname{diag}(v_i)\) it yields the estimate
  \[
       \int_{\mathbb R}\sum_{i,j}|v_i-v_j|\,|\exp(-iT H(x))_{ij}|^2\,dx
                      \le 2\pi T\sum_{v_i\ne v_j}|(H_0)_{ij}|^2,\qquad T>0 .
  \]
  Tested against a spectral projection derivative, this gives a log-free estimate (U6) on energies deep inside gaps of arbitrary additive potentials.

* **Theorem 23 (proved, [SLABS.md](SLABS.md)).** In Maxwell suppose \(0\le V_0\le1\) is any sum of a bounded periodic planar profile and a bounded periodic profile in the perpendicular coordinate. Then
  \[
             w_{\rm M}(V)\le 10^{2000}\delta^2\log^2(2/\delta)
                                       +8\delta\|V-V_0\|_\infty .
  \]
  This analogue of Theorem 10 uses a corrected cutoff in axial momentum, a first-order change of transverse frames and a joint average in an axial spectral value and planar momentum. There is no assumption of scalar spectral separation in Maxwell.

* **Theorem 24 (proved, [DETUNING.md](DETUNING.md)).** In both 3D problems put \(A=10^5/h,\ 0<h\le1/4,\ Y=\log(2/\delta)\),
  \[
       S=\sum_{0<|q|<h}\frac{|v_q|^2}{\max(|q|,\delta^2)},\qquad
       Z^2=\sum_{||q|-2|<h}|v_q|^2 .
  \]
  Then
  \[
          w\le A^{200}Y^{100}\delta^2
                   (1+Z\sqrt{\min(S,1/\delta)}).
  \]
  This product estimate gives the square bound up to logs under **arbitrary dilation** of a profile of bounded variation on a fixed reference torus. In a cubic cell of side \(L\) mid-gap wavelengths, use \(S\le L\) and \(L Z^2\le2D_0\) for total variation \(D_0\) on the unit torus. Neither the shape inside a cell nor \(L\) needs to be fixed. The proof estimates an integrated first absolute moment of free detuning on spectral subspaces and removes the largest contributions by rank.

* **Theorem 25 (proved, [AXIAL_ALL.md](AXIAL_ALL.md)).** In both 3D problems use \(h,B,Y\) from Theorem 20 but assume only that the modes below \(2h\) are axial. With \(Q,q_z\) the transverse length and axial component and \(d_*=10^{90}\sqrt\delta\,Y\), let
  \[
  \mathcal C=\sup_{d_*\le d\le .1}d^{-1/2}
     \sum_{\substack{||q|-2|<2h,\ |4-Q^2|\le d^2,\ |q_z|\le d}} |v_q|^2
  \]
  using zero for the empty supremum. Then \(w\le B^{1500} Y^{120}\delta^2 (1+\mathcal C^{2/3})\). In particular the square power up to logs holds for bounded \(\mathcal C\) at every axial bandwidth. With no power restriction this gives \(2 B^{1500}Y^{120}\delta^{11/6}\). The proof compares axial eigenstates with those of a filtered profile separately for each range of transfers.

* **Theorem 26 (proved, [FILTER.md](FILTER.md) and [FOCUS.md](FOCUS.md)).** In both 3D problems take \(0<h\le1/4,\ Y=\log(2/\delta),\ M_0=(10^5/h)^{10^{10}},\ M_{j+1}=M_j^{10^6}\). With no condition on the media,
  \[
          w\le M_{10000}Y^{150}\big[\delta^2+\delta^{13/8}Z_0\big],
         \qquad Z_0^2=\sum_{||q|-2|<h}|v_q|^2 .
  \]
  In particular both unrestricted suprema are \(O(\delta^{13/8}Y^{150})\) by taking \(h=1/4\). The square power up to logs holds if the squared mass in that annulus is \(O(\delta^{3/4})\). As in Theorem 11 this mass can exclude finitely many clusters of radius \(O(\delta)\), with a change of constant. The proof compares angular blocks with those obtained by filtering at frequency \(\delta^{3/4}\). It uses a spectral weight at the larger width of order \(\delta^{5/4}\) before restoring the trial gap width.

* **Theorem 27 (proved, [PERIOD.md](PERIOD.md)).** For either 3D problem any gap, however narrow, forces **every** nonzero lattice period of length \(L\) in mid-gap wavelengths to satisfy
  \[
       L^{-2}\le M_{10001}Y^{180}(\delta^2+\delta^{13/8}Z_0).
  \]
  Here the constants are as in Theorem 26 with \(h\) replaced by \(\min(h,10^{-36})\), and \(Z_0\) is the root-mean-square mass in the original annulus. See (K1) for clusters. In particular \(L\) must be at least of order \(\delta^{-13/16}\) up to logarithms without any restrictions, and \(\delta^{-1}\) up to logarithms when \(Z_0^2=O(\delta^{3/4})\). This uses a Fourier coefficient of a constant Bloch count, with cancellation on angular cells proved by moving the momentum perpendicular to the period into the complex plane.

* **Theorem 28 (proved, [PATHS.md](PATHS.md)).** In either 3D problem and in scalar 2D, fix \(0<b\le.01,\ \delta\le10^{-12}b\), a unit \(e\), and the labels \(p\in e+\Gamma^*\) with \(\big||p|^2-1\big|\le b\). If getting from \(e\) to \(p\cdot e<1/2\) using occupied transfers between those labels requires at least \(b/(10\delta)\) steps, then
  \[
                              w\le 4\cdot10^6\delta^2/b .
  \]
  It suffices that this happens for one \(e\), including if there is no path. See (W1)–(W3) for the stronger test with multiple transfers. It gives a log-free square bound under the slab and incidence condition (W8) with \(s=O(\delta)\), and exponential decay for planar modulations of carriers obeying a nonresonance condition (W11). Three Fourier pairs in 3D, with one frequency bounded below, give stretched-exponential decay also for Maxwell (W14). The main input is a single diagonal resolvent entry and an exact elimination of the complement of the shell.

* **Theorem 29 (proved, [SPIN.md](SPIN.md)).** In Maxwell with at most \(N\) nonconstant Fourier pairs and maximum occupied length \(\kappa\), the bound is \(F_N\delta^4\min(1,(\kappa+\delta)^4)\). With **three pairs** this combines with Theorems 27–28 to give
  \[
                w\le F_3 M_{10002}\delta^6\log^{194}(2/\delta)
  \]
  uniformly over all frequencies, with the constants of (Z1)–(Z2). An elementary period bound instead gives exponent five without logs. The proof uses the cancellation of a frame rotation for two nearly opposite transfers and a finite formal calculation retaining terms linear in a matrix remainder.

* **Theorem 30 (proved, [WIENER.md](WIENER.md)).** In both 3D problems \(w=o(\delta^2)\) uniformly when the off-mean absolute sum is bounded and for each \(u>0\) the absolute sum outside some \(N(u)\) pairs is at most \(u\), uniformly in the family. The locations of the modes can depend on \(\delta\). In particular one can use any invertible linear changes of variables on a fixed absolutely summable profile. See (W30) for the constants. A transport equation along the propagation direction treats near cancellation of two frequencies.

* **Theorem 31 (proved, [ROWS.md](ROWS.md)).** In both 3D problems with \(S^2=\sum_{q\ne0}|v_q|^2>0\), one has
  \[
      w\le10^{4000}\delta^2\log^{100}(2/(\delta S))\,
                     S\left(1+\sum_{||q|-2|<1/4}|v_q|\right).
  \]
  There is no condition at zero and no restriction on the number of carriers near length two. This improves the power for bounded absolute sums if the root mean square \(S\) decays by any fixed power of \(\delta\). The proof controls spectral weight in individual Fourier rows.

* **Theorem 32 (proved, [ESCAPE.md](ESCAPE.md)).** For either 3D equation set \(Y=\log(2/\delta),\ h=1/(10^4Y)\). For any unit vector \(e\) put \(Z^2=\sum|v_q|^2\) on the set \(|q|\le3,\ |q\cdot e|>h,\ |q-(q\cdot e)e|>h\). Then
  \[
                     w\le(10^9Y)^{200}Y^{100}
                                      (\delta^2+\delta^{3/2}Z).
  \]
  Thus one can modulate a plane and a perpendicular line by arbitrary envelopes of bandwidth \(h\) and add errors of root mean square \(O(\sqrt\delta)\). The axial momentum squared stays within a fixed belt on short paths using only the other transfers. A free correction at the output controls leakage from the belt.

* **Theorem 33 (proved, [SKEW.md](SKEW.md)).** In both 3D equations take arbitrary invertible \(B\), with \(2\pi B\) a period basis in the normalized variables, and \(V(x)=P((2\pi B)^{-1}x)\). Suppose \(P\) is periodic of total variation \(\le D_0\) on the unit torus, or obeys the translation inequality (G34). Then
  \[
             w\le 10^{400000}\delta^2\log^{650}(2/\delta)
                                      (1+2\sqrt{D_0})^4.
  \]
  Neither the condition number of \(B\) nor the volume occurs. Errors of root mean square \(K\sqrt\delta\) on the same cell are allowed with \(1+3\sqrt{D_0}+2K\) in the last factor. For a long singular direction the proof uses Theorem 32. For shorter cells it combines Theorem 24 with a period estimate in terms of the same power product, proved in (G35).

* **Theorem 34 (proved, [WEIGHTS.md](WEIGHTS.md)).** In scalar 3D put \(A_p^p=\sum_{q\ne0}|v_q|^p\) for \(0<p<1,\ b=\delta A_p\). For small \(b\) the width is at most \(C(p)(b\log(e/b))^{1+1/p}\). There is a 2D bound \(C(p)b^{1+1/(3p)}\) for \(0<p\le1\). For exponentially decreasing coefficients on a \(k\)-dimensional lattice of formal labels one gets stretched exponential decay, also for arbitrary linear deformations. With \(N\) pairs the power of \(1/\delta\) in the exponential in Theorem 2 improves to \(1/N\) in 3D and \(1/(2N)\) in 2D. See (Y1)–(Y2) and (Y7)–(Y8) for the constants. This uses a contraction for the differentiated phase in a weighted space of absolutely summable coefficients.

* **Theorem 35 (proved, [GROWING.md](GROWING.md)).** In both 3D equations let \(M\) count nonconstant Fourier modes, including both signs, and \(b=\delta\sum_{q\ne0}|v_q|\). Then
  \[
  \begin{split}
    w_{\rm sc}&\le 10^{25} b^3 M\log^4(100M),\\
    w_{\rm M}&\le 10^{200} b^{5/2}\log^{20}(100/\sqrt b)
                                   \quad\text{when }M^2 b\le1
  \end{split}
  \]
  for \(M\ge2\). In particular \(M\le\delta^{-2/5}\) suffices for square bounds up to logs, with no restriction on lengths or clusters. The scalar argument uses an angular cancellation in the second-order phase. For Maxwell an additional grouping by the combined mass of neighboring frequencies gives an antiderivative estimate for the polarization equation.

* **Theorem 36 (proved, [APERTURE.md](APERTURE.md)).** In either 3D problem, on \(\big||q|-2\big|<10^{-36}\) split the modes into two parts. On the first part let \(D_\ell^2\) be the sum of \(|v_q|^2\) times squared distance from \(q\) to some line through zero. On the other part let \(Z^2\) be the squared Fourier mass. Then
  \[
                   w\le M_{10000}Y^{150}
                     (\delta^2+\delta^{3/2}D_\ell+\delta^{13/8}Z)
  \]
  with \(M_j\) from Theorem 26 for \(h=10^{-36}\). In particular this gives square bounds up to logs under a second moment condition \(D_\ell^2=O(\delta)\), allowing the other part power \(O(\delta^{3/4})\). The proof uses the angular refinement of [PRISMS](PRISMS.md) down to \(\sqrt\delta\) independently of the aperture, and a trace estimate on the inner disk for each group of transfers.

* **Theorem 37 (proved, [APERTURE.md](APERTURE.md) §§3–4).** The conclusions for arbitrary linear deformations and root-mean-square errors in Theorem 33 extend to the rougher class with reference coefficients obeying
  \(\sum_{|j|\ge J}|P_j|^2\le D_0 J^{-20/23}\) at every \(J>0\). Use the upper bound \(M_{10005}Y^{500}\delta^2(1+\sqrt{D_0}+K)^4\), with constants from Theorem 36. This uses the angular second moment and the period bound of Theorem 27, keeping all three singular lengths of the cell matrix.

* **Theorem 38 (proved, [RADIAL.md](RADIAL.md)).** In both 3D equations take \(h\in(0,1/4],\ Y=\log(2/\delta)\). If the squared Fourier mass at \(||q|-2|<h,\ ||q|-2|\le r\) is at most \(K r\) for all \(\delta\le r\le1\), then
  \[
               w\le (10^5/h)^{600} Y^{135}\delta^2(1+\sqrt K).
  \]
  This is a radial condition only. Neither direction nor power below \(2-h\) is restricted. The proof refines the angular cells differently at each radial scale. A first moment of the finer matrix controls how much the refinement changes the relevant states. It uses the angular argument and [FILTER §§3–5](FILTER.md), independently of the propagation estimates.

* **Theorems 39–40 (proved, [DIFFUSE.md](DIFFUSE.md)).** In both 3D equations let \(P\) be the cell volume in cubic mid-gap wavelengths. The individual bounds \(|v_q|^2\le D/P\) on \(||q|-2|<1/4\) suffice for \(w\le10^{100000}Y^{135}\delta^2(1+\sqrt D)\) for every lattice. For independent signs on disjoint pieces of volume at most \((2\pi)^3 D\) in fixed units on an arbitrary period cell, superimposed on a deterministic background with no Fourier modes of lengths in \([7/4,9\sqrt2/4]\), the bound with \(Y^{136}\) holds simultaneously for all gaps with centres in \([1,2]\) with probability at least \(1-\delta^{10}\). See (I40) for the hypotheses. This uses Theorem 38 and the period estimate in [SKEW §1](SKEW.md).

* **Theorem 41 (proved, [COMPACT.md](COMPACT.md)).** Theorem 16 extends to arbitrary distributions of approximate translations of the background with mean-square change at most \(K^2\delta^2\). A bound on the positive part of the conditional correlation through distance \(R\) of the form (J42), or the local covariance operator bound (J43), gives \(w\le(10^5K/h)^{1000}Y^{120}\delta^2+512/R\). In particular \(R=\delta^{-2}\) suffices. Averaging positive comparisons over momentum shifts gives a majorant with kernel of finite range.

* **Theorem 42 (proved, [TILTED.md](TILTED.md)).** Theorem 38 improves to
  \[
       w\le (10^5/h)^{700}Y^{135}\delta^2
          \left(1+\sup_{\delta\le r\le1} r^{-1/3}
             \bigg[\sum_{||q|-2|<h,\ ||q|-2|\le r}|v_q|^2\bigg]^{1/2}\right).
  \]
  In particular squared radial power \(K r^{2/3}\) suffices for the square bound up to logs. Both unrestricted suprema are at most \(2(4\cdot10^5)^{700}Y^{135}\delta^{5/3}\). The proof adapts the size of the averaging region in three momentum coordinates to the separation from opposite incidence. It uses [RADIAL](RADIAL.md) §§1–2,4–5 and the mixed velocity argument of §3 there. It does not use propagation.

* **Theorems 43–45 (proved, [OUTPUT.md](OUTPUT.md)).** Every nonzero period for a gap in either 3D problem has length at least \((2\cdot10^{123000})^{-1/2}Y^{-90}\delta^{-5/6}\) mid-gap wavelengths. Theorem 32 improves to (U44), using a second spectral width on the output of a transfer leaving the tested belt. Together these estimates extend Theorem 37 on arbitrary deformations and root-mean-square errors to the exponent \(2/3\) on squared Fourier tails, with constant \(10^{400000}Y^{4000}(1+\sqrt{D_0}+K)^4\) multiplying \(\delta^2\). This uses the angular argument, Theorem 42, the period method in SKEW §1 and the proofs in [PRISMS](PRISMS.md) and [ESCAPE](ESCAPE.md).

* **Theorems 46–48 (proved, [SPHERES.md](SPHERES.md)).** In either 3D problem take fixed physical units, a periodic \(V=U+D F\) with \(U\pm|D|\) admissible and \(\widehat U=0\) at lengths in \([7/4,9\sqrt2/4]\). All slow structure is allowed. For waves of common length \(R\in[1,3]\) use probability measures with mass at most \(K\delta^4\) in each ball of radius \(\delta^2\), \(K\ge1\). All gaps centred in \([1,2]\) have
  \[
                   w\le(10^{10}K)^{1000}Y^{150}\delta^2 .
  \]
  In Theorem 46 take the empirical measure of the \(m\) carriers, \(F=\operatorname{sgn}\sum_j\cos(q_j\cdot x+\phi_j)\) with any phases, and the short integer relation exclusion (S49) modulo the reciprocal lattice of \(U,D\). The sign itself has at least \(1/3\) of its power on the signed carriers, which can all have length 2. In Theorem 47 the measure is the average sampling law of \(m\ge\lceil\delta^{-2}\rceil\) independent draws and the response is smooth and odd with the stated derivative bounds. In Theorem 48 take fixed directions with the indicated weighted measure and a threshold on independent Gaussian waves. These last two conclusions hold with probability at least \(1-\delta^{10}\) without a relation condition. The method uses the trace estimate of Theorem 41 to pass from a discrete law to uniform integration on a sphere.

* **Theorem 49 (proved, [PERMUTATIONS.md](PERMUTATIONS.md)).** The conclusion with arbitrary phases in Theorem 46 also holds with probability at least \(1-\delta^{10}\) over independent directions, conditional in the sense of the implication stated there. It suffices to use \(m\ge\lceil\delta^{-1}\rceil\) carriers if \(D\) has bandwidth \(1/4\), or \(m\ge\lceil\delta^{-2}\rceil\) in general. Require the relation exclusion at order \(2m^{20}\) and the mass condition on the average sampling law at radius \(\delta^2/(10m^{20})\) as in (P49). Section 5 constructs laws that always satisfy the arithmetic requirement. The proof averages over permutations of the carriers assigned to an index of the phase Fourier series.

* **Theorems 50–51 (proved, [BINARY.md](BINARY.md)).** For \(m\ge\lceil\delta^{-2}\rceil\) independent draws with average law as in Theorem 47, use the binary threshold on a sum of cosines with independent uniform phases or with Gaussian amplitudes in the two quadratures. The same bound applies with probability at least \(1-\delta^{10}\) without any extra periodicity or relation condition. Each assertion is for all gaps with centres in \([1,2]\) of a single periodic sample. The proof uses a trace exponential inequality with a bound on the excess per unit volume and a derivative estimate for the expectation of a threshold after adding phase noise.

* **Theorem 52 (proved, [LAMELLA.md](LAMELLA.md)).** Back in mid-gap units, let \(0<\eta\le1\), and let \(A\) count the absolute sum off the mean through \(|q|\le2+\eta\), \(E\) the part of this sum outside a given plane through zero and its normal axis. In both 3D equations \(w\le10^4(1+A)^2\delta^2/\eta\). Also
  \[
        w_{\rm sc}\le(3\cdot10^6+80/\eta)\delta^2+4\delta E,\qquad
        w_{\rm M}\le(10^{2004}Y^2+80/\eta)\delta^2+4\delta E .
  \]
  No restriction on higher frequencies is required. One exterior correction reduces this to Theorems 1, 22 and 23.

* **Theorem 53 (proved, [LAMELLA §3](LAMELLA.md)).** For scalar binary \(V=\pm1\), the supremum over gaps with \(E=0\) for some axis at \(\eta=1\) is at least \(10^{-10}\delta^2/Y\) and at most \((3\cdot10^6+80)\delta^2\). Smoothly varying the duty fraction in flat slabs of thickness between \(10^{-9}/\sqrt Y\) and \(2\cdot10^{-8}/\sqrt Y\) in mid-gap wavelengths suffices. The proof realizes specified low coefficients by a contraction and uses the lower construction of Theorem 6.

* **Theorems 54–55 (proved, [LAMELLA §4](LAMELLA.md), [CUBIC](CUBIC.md)).** In scalar 2D and 3D and in Maxwell, using just the two endpoint materials leaves the unrestricted supremum unchanged. For scalar even smooth graph interfaces with arbitrarily small slope and a common reference plane direction suffice. For Maxwell a cubic fast variable gives an isotropic effective dielectric. The proofs preserve any fixed closed interval inside a gap and keep the original periods.

* **Theorems 56–57 (proved, [LATTICE](LATTICE.md)).** One may also prescribe any lattice as the full group of periods. The unrestricted suprema are unchanged, even with only the endpoint materials or only smooth profiles. Formula (N56) bounds the cell in terms of the loss of width and the original cell. On each prescribed lattice, sums of scalar planar and perpendicular line profiles with a linear change of norm distance at most \(\delta^2\) from the identity and normalized sup-norm error at most \(\delta\) give a supremum between \(5\cdot10^{-8}\delta^2/Y\) and \((2\cdot10^5+130)\delta^2\). The proof moves a linear change of variables into the weights of a first order equation.

* **Theorems 58–59 (proved, [REVERSAL](REVERSAL.md)).** For any scalar orthogonally separable profile in 2D or 3D, suppose on each of two axes at most \(N\) positive frequencies in \([.7,2.1]\) are occupied. Then
  \[
                         w\le10^{26}(1+N)^2\delta^4Y^2 .
  \]
  All frequencies outside that interval are unrestricted, as is the third axis. See (R59)–(R66) for clusters, sums of several frequencies, and errors. After eliminating all but two short momentum intervals in a one-dimensional problem, the proof uses a two-variable spectral integral with the determinant computed on lifted vectors.

* **Theorem 60 (proved, [BANDLIMIT](BANDLIMIT.md)).** The near-square lower bound in Theorem 6 holds already with trigonometric polynomials on the axes, maximum reciprocal length \(2\cdot10^7\), and at most \(10^7 T\) signed nonconstant modes in total, \(T=2\cdot10^{13}\lceil10^5\delta^{-2}Y\rceil\). An analytic continuation from negative spectral parameters gives a strip in the spatial variable of width proportional to \(Y\).

* **Theorems 61–62 (proved, [PRODUCT](PRODUCT.md)).** A scalar separable gap in dimension \(d=2,3\) forces every nonzero period to have length at least \(10^{-9}\delta^{-2}\) in mid-gap wavelengths and the band index below the gap to be at least \((10^{-9}\delta^{-2})^d\). The lower examples have side at most \(T\) and index at most \(8T^d\). For an arbitrary scalar planar plus perpendicular line profile in 3D, the line period has the same necessary lower bound, and the planar cell area must be at least \(10^{-10}\delta^{-2}\). These statements use no lower bound on gap width. The energy estimate (U6) forces many distinct complementary intervals in the spectrum of each factor.

* **Theorem 63 (proved, [PRODUCT §6](PRODUCT.md)).** On scalar binary media in 3D with all occupied frequencies of length at most \(10^7\sqrt Y\) on three orthogonal axes, the supremum lies between \(10^{-10}\delta^2/Y\) and \((3\cdot10^6+80)\delta^2\). Any gap as wide as the lower bound requires nonzero periods of length at least \(10^{-11}\delta^{-2}\) and band index at least \((10^{-11}\delta^{-2})^3\). The examples match these powers up to logarithms. See (P67) for a comparison with errors and arbitrary cutoffs.
