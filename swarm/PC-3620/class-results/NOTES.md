# Weak three-dimensional gaps with slow modulation

**Proved, option 2 for classes.** For scalar 3D sums of a bounded periodic planar profile and a bounded periodic profile in the perpendicular coordinate, the optimal width has exponent two up to one logarithm. The upper bound is \(2\cdot10^5\delta^2\). Trigonometric polynomials summed over three orthogonal axes attain at least \(10^{-7}\delta^2/\log(2/\delta)\). In both 3D problems I also get a log-free square upper bound for bounded absolute Fourier sum, including bounded support size, and square bounds up to logs for all invertible linear deformations of bounded-variation profiles on a reference cell. These classes allow arbitrarily slow modes. I also obtain the same width exponent on a binary scalar class and determine the necessary cell size and band index up to logarithms on the separable class. The unrestricted square laws remain open here.

## 1. Results, normalization and dependencies

**Proved.** The definitions require no correction. The positive lower edge ensures \(0<w<2\), where \(w\) denotes the relative width. We impose no a priori restriction on the primitive cell or band index. Put \(x_{\rm new}=\sqrt{\lambda_{\rm mid}}x_{\rm old}\), drop subscripts and use \(D=-i\nabla\). In these variables the gap is \((1-w/2,1+w/2)\). For a physical basis matrix \(P\) of periods the basis in mid-gap wavelengths is \(\sqrt{\lambda_{\rm mid}}P/(2\pi)\). The Fourier vectors \(q\) here are physical reciprocal vectors divided by \(\sqrt{\lambda_{\rm mid}}\). Thus a single mode has spacing \(1/|q|\) in those wavelengths. We use \(\langle\cdot\rangle\) for cell average and \(\|\cdot\|_p\) for norms with this probability measure when applied to periodic quantities. The normalization also applies to the norms of quasi-periodic waves.

Throughout, \(0<\delta\le 1/2\). Use \(\rho=1+\delta V\) with \(|V|\le1\) in the scalar problem. In the Maxwell results only, \(V=(\varepsilon-1)/\delta\in[0,1]\) and \(\rho=\varepsilon\). All widths are for \(\lambda\), including Maxwell.

* **Theorem 1 (proved, §3).** In 3D let \(v_q=\langle V e^{-iq\cdot x}\rangle\), \(A=\sum_{q\ne0}|v_q|<\infty\). Then
  \[
       w_{\rm sc}\le 256(\delta A)^2,\qquad w_{\rm M}\le128(\delta A)^2 .
  \]
  In particular with at most \(N\) pairs \(\pm q\), use \(A\le\sqrt{2N}\) by orthogonality and Cauchy–Schwarz. The constants are uniform even if frequencies coalesce, or the cell is highly skew. For scalar profiles a version using an arbitrary finite symmetric selection of the coefficients is
  \[
       w\le 256(\delta A_{\rm sel})^2+4e\delta\|V-V_{\rm sel}\|_2 ,
       \tag{1}
  \]
  where the mean is always retained.
* **Theorem 2 (proved, §4).** Suppose the scalar profile has at most \(N\ge1\) pairs. In 3D put
  \[
      X=(64\sqrt{2N}\delta)^{-1/(2N)},\qquad m=\lfloor(X-1)/2\rfloor .
  \]
  Whenever \(X\ge3\),
  \[
          w\le4\delta\sqrt{2N}\,2^{-m}.
          \tag{2}
  \]
  In 2D the same conclusion holds with \(X=(256\sqrt{2N}\delta)^{-1/(4N)}\). Thus at fixed \(N\) these scalar classes give \(o(\delta^p)\) for every fixed power \(p\). No independence or Diophantine condition on the frequencies is needed.
* **Theorem 3 (proved, §5).** Suppose in 3D that \(|V_0|\le1\) and \(V_0\) is a sum of bounded real measurable periodic functions of separate orthogonal coordinates. Write their essential oscillations in increasing order as \(b_1\le b_2\le b_3\). Then for any admissible scalar \(V\)
  \[
    w\le \frac{15\pi(b_1^2+b_2^2)}{4\sqrt2\,(1-\delta)^{5/2}}\delta^2+
        \frac{2\delta}{1-\delta}\|V-V_0\|_\infty
      \le 15\pi\delta^2+4\delta\|V-V_0\|_\infty .
      \tag{3}
  \]
  In particular \(\|V-V_0\|_\infty\le K\delta\) gives a uniform square bound with constant \(15\pi+4K\). The first inequality applies in 2D with both oscillations, then \(b_1^2+b_2^2\le4\) suffices. The periods and profiles may depend on \(\delta\).


### The optimal power on a large scalar class

**Theorems 6 and 22 (proved).** Let \(W_{3,\mathrm{sep}}\) denote the supremum restricted to the exactly separable profiles \(V=V_0\) in Theorem 3, and \(W_{3,\mathrm{pl}}\) that for sums \(V_0=U(x_1,x_2)+W(x_3)\) in some orthogonal coordinates, with bounded real periodic summands and \(|V_0|\le1\). Then
\[
 10^{-7}\frac{\delta^2}{\log(2/\delta)}
   \ \le\ W_{3,\mathrm{sep}}(\delta)
   \ \le\ W_{3,\mathrm{pl}}(\delta)
   \ \le\ 2\cdot10^5\delta^2 .
\]
In particular the logarithm of either supremum divided by \(\log\delta\) tends to 2. The same holds for the enlarged classes allowing sup-norm errors up to \(K\delta\) in the normalized profile, at fixed \(K\ge0\). For the planar class the upper estimate for arbitrary admissible \(V\) is
\[
        w(V)\le 2\cdot10^5\delta^2+4\delta\|V-V_0\|_\infty.
\]
The [short proof in EVOLUTION.md](EVOLUTION.md) integrates changes in the velocity of a finite matrix evolution. This controls the set of energies far from the spectrum of each summand. Splitting energy 1 between the two summands then gives a spectral point close to the putative gap centre. It is independent of §5 and of the angular estimates below. [SLABS.md](SLABS.md) proves the Maxwell version with two logarithms when \(0\le V_0\le1\).

The [lower construction in LADDER.md](LADDER.md) also works for scalar \(d=2\). It uses identical smooth one-dimensional potentials with allowed energies near multiples of a common spacing. The forbidden intervals have nearly equal lengths. Adjusting their endpoints closes the phase flow with a period linear in the number of intervals. Concentration on its phase torus keeps the potential weak even though the total forbidden length is of order one. The cell side is at most
\[
       2\cdot10^{13}\left\lceil10^5\delta^{-2}\log(2/\delta)\right\rceil
\]
mid-gap wavelengths. The logarithm in the bound on width comes from controlling a whole period of this orbit.

### How large a cell and how many Fourier modes?

**Theorems 58–62 (proved).** For either scalar dimension \(d=2,3\), consider a fully separable gap. Use \(Y=\log(2/\delta)\) and \(T=2\cdot10^{13}\lceil10^5\delta^{-2}Y\rceil\). These are additional conclusions about the same class.

* Even an arbitrarily narrow gap requires **every** nonzero period to have length at least \(10^{-9}\delta^{-2}\) in mid-gap wavelengths. The band index below the gap is at least \((10^{-9}\delta^{-2})^d\). The lower examples above have side at most \(T\) and index at most \(8T^d\). [PRODUCT.md](PRODUCT.md) proves this using the energy estimate from EVOLUTION. Each summand must have at least order \(\delta^{-2}\) distinct intervals missing from its spectrum at small contrast. The line period estimate applies also to the line of a general planar plus perpendicular line profile.
* [BANDLIMIT.md](BANDLIMIT.md) shows that the lower examples can use trigonometric polynomials with reciprocal lengths at most \(2\cdot10^7\) and at most \(10^7 T\) nonconstant modes, counting both signs. [REVERSAL.md](REVERSAL.md) gives a converse restriction. If on each of two axes at most \(N\) positive frequencies in \([.7,2.1]\) are occupied then
  \[
                           w\le10^{26}(1+N)^2\delta^4Y^2 .
  \]
  This leaves arbitrary slow and high frequencies on those axes and the third axis unrestricted. There remains a gap between the necessary and sufficient mode counts.

### Binary media, equal-length waves and the unrestricted bounds

**Proved.** The [index](INDEX.md) gives quantitative statements, reading routes and dependencies for the additional results. The upper bounds above can be checked independently of the following extensions. Put \(Y=\log(2/\delta)\).

* **Binary scalar media.** In 3D take \(V=\pm1\) and require only that its Fourier coefficients through \(|q|\le3\) lie on a plane through zero and its normal axis. There is no condition on the rest. [Theorems 52–53](LAMELLA.md) give
  \[
        10^{-10}\delta^2/Y\le W_{\rm bin}(\delta)
                                    \le (3\cdot10^6+80)\delta^2
  \]
  for the supremum over such gaps. The lower construction uses layers with smooth interfaces. The positive fraction in each slab stays between \(1/4\) and \(3/4\). Its cubic cell side is at most \(2\cdot10^{13}\lceil6.4\cdot10^6\delta^{-2}\log(16/\delta)\rceil\) mid-gap wavelengths. A Maxwell upper bound with two logarithms holds under the analogous short-frequency restriction. [Theorem 63](PRODUCT.md) gives the same two-sided scalar width bound if all modes through \(10^7\sqrt Y\) must be on three orthogonal axes. Even with the remaining high frequencies unrestricted, a width at least \(10^{-10}\delta^2/Y\) then forces band index at least \((10^{-11}\delta^{-2})^3\).
* **Equal-length carriers.** For example in fixed units take \(V=U+D\operatorname{sgn}\sum_{j=1}^m\cos(q_j\cdot x+\theta_j)\), \(U\pm|D|\) admissible, with no frequencies of \(U\) at lengths in \([7/4,9\sqrt2/4]\). Use \(m\ge\lceil\delta^{-2}\rceil\) independent draws on a common reciprocal lattice at length exactly 2 with independent uniform phases. Suppose the average sampling law has mass at most \(K\delta^4\) in each ball of radius \(\delta^2\), \(K\ge1\). With probability at least \(1-\delta^{10}\), every gap centred in \([1,2]\) has \(w\le(10^{10}K)^{1000}\delta^2Y^{150}\) in either problem by [Theorem 51](BINARY.md). Under additional arithmetic and direction conditions, [Theorem 46](SPHERES.md) works deterministically for arbitrary phases. [Theorem 49](PERMUTATIONS.md) permits choosing the phases after the directions are sampled.
* **Power near length 2.** In either 3D problem, with arbitrary slow components, [Theorem 42](TILTED.md) gives a square upper bound up to logs if squared Fourier power within distance \(r\) of length 2 is at most \(K r^{2/3}\) for \(\delta\le r\le1/4\). For a shorter proof under stronger hypotheses see [Theorem 11](CURVED.md). Without hypotheses,
  \[
         W_3(\delta),\,W_{\rm M}(\delta)
             \le 2(4\cdot10^5)^{700}\delta^{5/3}Y^{135}.
  \]
  [Theorems 43–45](OUTPUT.md) give a necessary period length at least \((2\cdot10^{123000})^{-1/2}\delta^{-5/6}Y^{-90}\) mid-gap wavelengths. They also give square bounds up to logs under all invertible linear deformations of reference profiles with squared Fourier tails at most \(D_0 J^{-2/3}\) beyond radius \(J\), even with root-mean-square errors of order \(\sqrt\delta\) on the same cell. In particular this includes bounded variation, for which [Theorem 33](SKEW.md) gives a shorter proof.
* **Number of modes and modulation.** The [growing mode estimate](GROWING.md) permits up to \(\delta^{-2/5}\) nonconstant Fourier modes, counting both signs, in either 3D problem. It gives \(w\le10^{220}\delta^2Y^{20}\) with arbitrary placement. [Theorem 32](ESCAPE.md) gives a square bound up to logs for planar and perpendicular line structures each modulated by arbitrary envelopes of bandwidth \(1/(10^4Y)\), even with root-mean-square errors \(O(\sqrt\delta)\). For Maxwell [Theorem 18](FLUX.md) gives \(O_N(\delta^4)\) with \(N\) Fourier pairs.
* **Lower bounds and cell choices.** The unrestricted Maxwell supremum satisfies \(W_{\rm M}\ge e^{-101000}\delta^4/Y\) by [Theorem 19](MIXED.md), using smooth scalar dielectrics with cell side at most \(2\cdot10^{13}\lceil e^{100000}\delta^{-4}Y\rceil\) mid-gap wavelengths. In all three problems one may require just the two endpoint materials and even prescribe any full lattice of periods without changing the unrestricted supremum, by [Theorems 54](LAMELLA.md), [55](CUBIC.md) and [56](LATTICE.md). Formula (N56) bounds the cost in cell size. [Theorem 57](LATTICE.md) gives the scalar class exponent two on every prescribed lattice, allowing a linear distortion of size \(\delta^2\) and sup-norm profile errors of size \(\delta\).

**Refuted, intermediate estimate only.** The number of singular values above one of a fast perturbation weighted on each side by the inverse square root of the regularized absolute slow operator need not have a square bound up to logs. [Theorem 21](TRAP.md) gives a slow axial trap and planar gratings with integrated count at least \(10^{-25}\delta^{11/6}/\log(2/\delta)\) over a range of trial widths, including \(1000\delta^2\). The actual scalar widths of these profiles obey Theorem 22. This distinguishes an obstruction to the counting argument from a counterexample to the conjecture.

**Proved, scope.** For example, use a simple cubic cell of side \(L\) wavelengths and \(V=\tfrac13\sum_{j=1}^3\cos(x_j/L)\). Here \(A=1\) and the slow-mode quantity \(\sum_{q\ne0}|v_q|^2/|q|\) in seed C is \(L/6\). For any positive power law in \(1/\delta\) for \(L\), Theorems 1–3 retain their constants. Multiplying those cosines by fixed trigonometric polynomials in the three variables, with arguments scaled by any integers and with an admissible normalization, still allows Theorems 1–2 if the number of terms is bounded. Step functions on the axes need not have summable coefficients and are covered by Theorem 3. In particular any sequence beating the square law by an unbounded factor in 3D requires unbounded \(A\) (infinity allowed), and in the scalar case must also escape the approximation bounds (1) and (3).

**Sources and status.** No seed theorem is assumed. I used the reduction at the centre and the separable sum idea, as in seeds C §0 and A Lemma 1, and checked them directly below. Seed D's slow phase idea provided motivation. For Theorem 6 I rederive the trace formula from seed B §5 Lemma F and use the suggestion there to seek a short closed orbit. For Theorem 12 I used the idea of an effective diagonal tensor in seed B §3.1, with a new proof for arbitrary small symmetric tensors. The earlier \(4/3\) and negative Sobolev norm estimates, existence claims and external lower bounds are not inputs. I use the following general functional analysis from [G. Teschl, *Mathematical Methods in Quantum Mechanics*, second edition, 2014, author's PDF](https://www.mat.univie.ac.at/~gerald/ftp/book-schroe/schroe2.pdf), opened and checked in that edition. Theorems 3.6 and 3.7 give the spectral theorem and the spectral projection characterization of the spectrum, Theorem 4.10 the polar decomposition, Theorem 4.17 the closure and spectrum of tensor sums, Theorem 7.5 Plancherel, Theorems 7.17 and 6.4 the free Laplacian and bounded real perturbations, and Theorem 3.20 the half-plane Herglotz representation. Section 5 derives the moment estimate, including the constant, directly using the last result. No specialized periodic spectral estimates or claims postdating 2026-12-24 are used.

## 2. Residual tests at energy 1

**Proved.** Write \(c=1-\delta\) for scalar and \(c=1\) for Maxwell. In either case let \(L\) be the free differential operator, \(D^2=-\Delta\) for scalar and \(C^2\) with \(C=\nabla\times\) on all vector fields for the electric Maxwell test. For any nonzero \(u\in\operatorname{Dom} L\) on \(\mathbb R^d\),
\[
   \frac w2\le
   \frac{\|\rho^{-1/2}(L-\rho)u\|_{L^2}}{\|\rho^{1/2}u\|_{L^2}}
   \le\frac{\|(L-\rho)u\|_{L^2}}{c\|u\|_{L^2}}.                       \tag{4}
\]
Indeed \(B=\rho^{-1/2}\) is bounded positive with bounded inverse, so \(BLB\) on \(B^{-1}\operatorname{Dom} L\) is self-adjoint. Testing the definition of the adjoint with \(Bu\) running through \(\operatorname{Dom} L\) gives this assertion. In the scalar case this is precisely the weighted problem under the unitary multiplication by \(\rho^{1/2}\). The norm inequality for \(BLB-1\) follows by integrating \(|s-1|^2\) against its spectral measure at \(B^{-1}u\).

For Maxwell, \(C\) is self-adjoint on its maximal domain by its Hermitian Fourier multiplier \(i\xi\times\). Take \(T=BC\) closed and densely defined, with \(T^*=CB\). Then \(TT^*=BC^2B\) and \(T^*T=C\rho^{-1}C\). Their nonzero spectra agree by polar decomposition. The kernel of the latter is \(\ker C\), whose orthogonal complement is exactly the divergence-free subspace by Fourier transform. This justifies testing the magnetic gap by any electric field. Possible zero spectrum is distance 1 from the centre and \(w/2<1\).

We use (4) with cell norms on \(u=e^{ik\cdot x}\) times a periodic scalar \(C^2\) function, \(k\) real. To see this, first cut off by \(\chi(x/R)\), with \(0\ne\chi\in C_c^\infty\). Derivatives on the cutoff cost \(O(R^{d/2-1})\) in norm. The leading squared norms divided by \(R^d\) tend to the cell means times \(\int|\chi|^2\), by tiling in cells and using the uniform continuity of the fixed cutoff. All these limits are taken for one fixed lattice and wave. We also use the argument with bounded one-dimensional quasi-periodic waves of locally bounded second weak derivative.

**Proved, electric lift.** Write \(\mu=1+\delta v_0\), and let \(p\) be a real unit vector. For the scalar wave \(u\) form
\[
     h=D(p\cdot Du),\qquad E=p u-h/\mu .
\]
Then
\[
  (C^2-\rho)E=p(D^2-\rho)u +\frac{\rho-\mu}{\mu}h,\qquad
  \|E\|_2\ge \|u\|_2\left(1-\frac{\|p\cdot Du\|_2^2}{\mu\|u\|_2^2}\right).
  \tag{5}
\]
The identity uses \(C^2=D^2 I-DD^{\mathsf T}\) and curl annihilating gradients. Pair \(E\) with \(p u\) and integrate by parts on the cell for the inequality. For (4) **cut off \(u\) before taking this lift**. The gradient then has zero curl distributionally and \(p u_R\in H^2\), so the field is in the domain of \(C^2\). The two sides of (5) cost at most two derivatives of \(u_R\) and do pass to cell means. In particular no derivative of a measurable dielectric occurs.

Taking the uncorrected plane wave with \(|k|^2=1\) (transverse for Maxwell) gives \(w\le2\delta/c\). This also supplies a finite, lattice-independent elementary bound. We make no existence inference from it.

## 3. The exponential corrector and the Wiener norm

**Proved.** Use the full Fourier series, or in the proof of (1) the selected series including the same mean. Denote the working series by \(V_*\), its off-mean absolute sum by \(A\) and set \(x_* = \delta A\). The summable series represents the profile a.e. when using all coefficients, by Fourier uniqueness on the torus. The case \(A=0\) follows by a plane wave with \(|k|^2=\mu\). In the Maxwell proof if \(x_*>1/32\), this plane wave with transverse polarization gives \(w\le2x_*\le64x_*^2\). Hence take \(x_*\le1/32\) for Maxwell.

### 3.1 Selecting a direction

Let \(r=\sqrt\mu\), so \(r\ge1/\sqrt2\) for scalar and \(r\ge1\) for Maxwell. Use
\[
 B_0=8\ \text{(scalar)},\qquad B_0=\sqrt{32}\ \text{(Maxwell)},\qquad
 b=B_0/\sqrt e,\qquad t=B_0x_* .
\]
Write \(a_q=|v_q|\), taking only nonzero modes of the working series. Choose \(n\) uniformly on \(S^2\) and \(k=rn\). Put
\[
    d_q=|q|+2 k\cdot q/|q|.
\]
Keep \(q\) if \(|d_q|,|d_{-q}|\ge t\), and drop the others. The following three nonnegative quantities have sum less than one for some \(n\)
\[
  R=\frac{\delta}{t^2}\sum_{\rm drop}a_q,\qquad
  P=2\delta\sum_{\rm keep}\frac{a_q}{|d_q d_{-q}|},\qquad
  Z=\sum_q\min\left\{1,\left(\frac{a_q}{bA|d_q|}\right)^{4/3}\right\}.
                                                               \tag{6}
\]
Here and below zero coefficients are omitted. Each \(d_q\) has density \(1/(4r)\) on an interval of length \(4r\), since the spherical area in the height coordinate is \(2\pi\,dh\). Thus the drop probability is at most \(t/r\), so \(\mathbb ER\le1/(r B_0)\). By pairing and \(1/|uv|\le(u^{-2}+v^{-2})/2\), the sum defining \(P/(2\delta)\) is bounded by \(\sum_{|d_q|\ge t}a_q/d_q^2\). Its expectation is at most \(A/(2rt)\). Finally
\[
   \int_{\mathbb R}\min(1,(s/|d|)^{4/3})\,dd=8s\quad (s>0)
\]
gives \(\mathbb E Z\le 2/(r b)\). Consequently
\[
   \mathbb E(R+P+Z)\le(2\sqrt e+2)/(r B_0)<0.937.
\]
This works also for an infinite series by monotone summation. Fix a direction with sum less than 1. Then **no** summand in \(Z\) is capped.

### 3.2 Residual estimates

Set
\[
 F=\sum_{\rm keep}\frac{\delta v_q}{|q|d_q}e^{iq\cdot x},\quad
 g=DF,\quad u=e^{ik\cdot x+F}.
\]
For a fixed lattice \(|q|\) has a positive minimum over nonzero vectors. The series and its first two derivatives converge absolutely since \(|q|/|d_q|\le 1+2r/|d_q|\) and \(|d_q|\ge t\) on kept terms. The minimum never enters the estimates. In fact \(F\) can have huge imaginary part. Since \(v_{-q}=\overline{v_q}\) and \(d_q+d_{-q}=2|q|\), the coefficients of \(\operatorname{Re}F\) are \(\delta v_q/(d_qd_{-q})\) on kept terms. In particular
\[
  \|\operatorname{Re}F\|_\infty\le P/2\le 1/2,\qquad
  \frac{D^2 u}{u}=\mu+(D^2+2k\cdot D)F+g\cdot g .
                                                               \tag{7}
\]
All nonconjugated dots here are bilinear. The linear part in \(F\) is exactly the kept portion of \(\delta(V_*-v_0)\).

For a vector Fourier series with coefficient lengths \(c_q\) we use \(\|f\|_4\le\|c\|_{\ell^{4/3}}\). Indeed Parseval applied to \(|f|^2\) bounds \(\|f\|_4^2\) by the \(\ell^2\) norm of the autocorrelation of \(c\). In each autocorrelation sum, apply Hölder with exponents \(2,4,4\) to \((c_j c_{j+l})^{2/3}, c_j^{1/3},c_{j+l}^{1/3}\). Squaring and summing in \(l\) gives at most \((\sum c_j^{4/3})^3\) for the squared autocorrelation norm. This proves the bound.

Let \(\|f\|_{p,u}^p=\langle |f|^p|u|^2\rangle/\langle|u|^2\rangle\). By (7), \(\|f\|_{p,u}\le e^{2/p}\|f\|_p\). Hence
\[
   \|g\|_{4,u}\le \sqrt e\,\delta
       \left(\sum_{\rm keep}(a_q/|d_q|)^{4/3}\right)^{3/4}
       \le t Z^{3/4}.
\]
Therefore
\[
 \frac{\|(D^2-1-\delta V_*)u\|_2}{\|u\|_2}
  \le t^2R + \|g\|_{4,u}^2 \le t^2(R+Z^{3/2})\le t^2.              \tag{8}
\]
Adding a discarded profile \(V-V_*\) costs at most \(e\delta\|V-V_*\|_2\) by the same weight estimate. Apply (4), using \(2/c\le4\). This proves the scalar claims.

### 3.3 Maxwell

Use the full series and take \(p\perp k\). Then \(p\cdot Du=u p\cdot g\) and
\[
     h/u=D(p\cdot g)+(k+g)(p\cdot g).
\]
Coefficients of \(D(p\cdot g)\) have length at most \(\delta a_q |q|/|d_q|\). The same fourth-mean estimate yields
\[
  \|D(p\cdot g)\|_{4,u}\le \sqrt e\,x_* +2rt,\qquad
  \|h\|_2/\|u\|_2 \le \sqrt e\,x_*+3rt+t^2 \le 24x_*.
\]
The last inequality uses \(r\le\sqrt{3/2},\ x_*\le1/32\). By (5), \(\|E\|_2\ge(1-t^2/\mu)\|u\|_2\ge(31/32)\|u\|_2\). Since \(\|\rho-\mu\|_\infty\le x_*\), (4), (5) and (8) give
\[
     w\le \frac{2(32+24)}{31/32}x_*^2\le128 x_*^2 .
\]
This proves Theorem 1.

## 4. Higher orders without a lower bound on the reciprocal spacing

**Proved.** We can correct the scalar equation through any fixed order for a finite Fourier set. Handling a change in the mean wave vector is important here. We give a more flexible estimate than (2).

Let \(V'=V-v_0\), \(A=\sum_{q\ne0}|v_q|>0\), \(r=\sqrt{1+\delta v_0}\). For an integer \(m\ge1\) let \(M\) count the distinct nonzero sums of at most \(m\) frequencies from the support of \(V'\), with repetitions allowed. In 3D set \(J=2M\) and in 2D set \(J=4M^2\). Then
\[
       \theta=8J^2\delta A\le1\quad\Longrightarrow\quad
       w\le4\delta A\theta^m.                                      \tag{9}
\]

There exists \(k=rn\) with \(|d_q|\ge1/J\) simultaneously on the \(M\) sums. Indeed in 3D the excluded probability is at most \(M/(2rJ)<1\). In 2D the probability for a single sum is at most \(\sqrt{1/(2rJ)}\). To see this, the mass of an interval of length \(2h\le2\) for the coordinate of a uniform point on the circle is maximized against an endpoint of \([-1,1]\), by the even density increasing with absolute value (or by differentiating with respect to the centre). This mass is \(2\arcsin(\sqrt h)/\pi\le\sqrt h\), by convexity of arcsine on \([0,1]\). Use \(h=1/(2rJ)\) and take the union bound.

Use \(|\!|f|\!|\) for the sum of Euclidean lengths of Fourier coefficients, also for vector-valued polynomials. Convolution gives \(|\!|a\cdot b|\!|\le |\!|a|\!|\,|\!|b|\!|\). On polynomials supported on those sums and 0 define the real-linear map
\[
     \widehat{Tf}(q)=\frac{q}{|q|d_q}\hat f(q)\quad(q\ne0),\qquad
     \widehat{Tf}(0)=\frac{n}{2r}\operatorname{Re}\hat f(0).
\]
Thus \(|\!|Tf|\!|\le J|\!|f|\!|\) and
\[
    (2k+D)\cdot Tf=f-i\operatorname{Im}\hat f(0).
\]
The nonzero part is a \(D\)-gradient, and the constant part is real. Recursively set
\[
   f_1=V',\qquad f_j=-\sum_{a=1}^{j-1} g_a\cdot g_{j-a}\quad(j\ge2),
   \qquad g_j=T f_j\quad(1\le j\le m).
\]
Only sums of length at most \(j\) can occur at order \(j\), by induction. Write
\[
    g=\sum_{j=1}^m \delta^j g_j=\beta+DF
\]
with \(\beta\) real constant and \(F\) periodic, and use \(u=\exp(i(k+\beta)\cdot x+F)\). The identity (7) now has linear term \((2k+D)\cdot g\) and quadratic term \(g\cdot g\). In particular
\[
   (D^2-\rho)u/u=i c_0+H,\qquad
   H=\sum_{1\le a,b\le m,\ a+b>m}\delta^{a+b}g_a\cdot g_b,\qquad c_0\in\mathbb R .
\]
There is no need to assume the intermediate zero modes are real. Integrate against \(|u|^2\) on the cell. The result is real by integration by parts and reality of the Bloch vector and density. Thus \(|c_0|\le \|H\|_\infty\).

Put \(s=1/(8J^2 A)\) and \(U_j=\sum_{a\le j}s^a|\!|g_a|\!|\), starting with \(U_0=0\). The recurrence gives
\[
    U_j\le J s A+J U_{j-1}^2\le 2J s A
\]
by induction, since \(4J^2sA=1/2\). For \(\theta=\delta/s\le1\), this implies
\[
    \|H\|_\infty\le\theta^{m+1} U_m^2
       \le\tfrac12\delta A\theta^m.
\]
The residual quotient in (4) is therefore at most \(\delta A\theta^m\) before division by \(c\). This proves (9). If \(N\) pairs generate the support, then \(M\le(2m+1)^N-1\) by recording the signed multiplicity of each pair. Substitute the \(m\) of Theorem 2 and \(A\le\sqrt{2N}\). This gives \(\theta\le1/2\) in the respective dimensions and proves (2). The case of a constant profile was covered in §3.

## 5. Separable media with arbitrary bounded profiles

### 5.1 A one-dimensional estimate independent of the period

**Proved.** Let \(0\le Q\le1\) be measurable of any period \(T>0\), \(H=-\partial_x^2+Q\) on the line, and \(d_Q(E)=\operatorname{dist}(E,\sigma(H))\). We will use
\[
      \int_0^{3/2}\sqrt E\, d_Q(E)\,dE
          \le \frac{5\pi}{8}\langle Q^2\rangle.                       \tag{10}
\]
In particular a great many extremely narrow allowed bands cause no problem.

Consider the period transfer matrix taking \((u(0),u'(0))\) to \((u(T),u'(T))\) for \(-u''+Qu=z^2u\). Its determinant is 1 by the Wronskian. It is entire in \(z\), as is seen by iteration of the integral equation for the first-order system (the ordered integration simplex gives the factorial denominator locally uniformly). For \(\operatorname{Im} z>0\) it has no multiplier of modulus 1. Such a multiplier would give a quasi-periodic solution with the same unit factor for the value and derivative at the endpoints, and integration by parts would force \(z^2\in[0,\infty)\). Thus the multiplier \(m(z)\) inside the unit disk is simple, holomorphic, and nonvanishing there in the upper half-plane. Choose a holomorphic logarithm there, and put
\[
    K(z)=\frac{\log m(z)}{iT},\qquad L(z)=\operatorname{Im}K(z)>0.
\]
The quantity \(L\) is also \(1/T\) times the log of the spectral radius of the transfer matrix. It therefore extends continuously to the real axis, including at repeated multipliers, and is even there.

**Moment estimate (proved).** Theorem 3.20 of Teschl gives, for a positive measure \(\nu\) integrating \((1+s^2)^{-1}\), and \(b\ge0\),
\[
    L(x+iy)= b y+\int_{\mathbb R}\frac{y}{(x-s)^2+y^2}\,d\nu(s),\qquad y>0 .
                                                               \tag{11}
\]
We compute only what is needed on the imaginary axis. For fixed \(y>0\) the equation
\[
   v'=y^2+Q-v^2
\]
has a real periodic solution in \([y,\sqrt{y^2+\|Q\|_\infty}]\). The endpoints are lower and upper solutions, so solutions started there or in between stay in the interval. For measurable \(Q\) this follows directly by multiplying the difference with either constant by the integrating factor with logarithmic derivative the sum of the two functions. Local solutions exist by integral iteration with locally Lipschitz dependence on \(v\), and the invariant bounds continue them for a full period. The continuous time-\(T\) map of the interval into itself has a fixed point. The function \(\exp(\int_0^x v)\) solves the transfer equation for \(z=iy\) with growing multiplier. Thus with \(f=v-y\ge0\),
\[
 L(iy)=y+\langle f\rangle,\quad
 2y\langle f\rangle+\langle f^2\rangle=\langle Q\rangle,\quad
 2y\langle f^2\rangle+\langle f^3\rangle=\langle Qf\rangle .
\]
The last two formulas follow by integration, first of \(f'\), then of \(ff'\). Cauchy–Schwarz gives \(4y^2\langle f^2\rangle\le\langle Q^2\rangle\).

Divide (11) at \(iy\) by \(y\) and let \(y\to\infty\) to get \(b=1\) by dominated convergence. Monotone convergence next gives
\[
 \nu(\mathbb R)=\lim_{y\to\infty} y(L(iy)-y)=\langle Q\rangle/2.
\]
Subtracting the mass identity at finite \(y\) gives
\[
  \int \frac{y^2s^2}{s^2+y^2}\,d\nu(s)
   =y^2\big(\nu(\mathbb R)-y(L(iy)-y)\big)
   =\tfrac12 y^2\langle f^2\rangle\le\langle Q^2\rangle/8.
\]
Thus \(\int s^2\,d\nu\le\langle Q^2\rangle/8\). To pass to the boundary, integrate (11) against a continuous, compactly supported function of \(x\) and let \(y\downarrow0\). The left side converges by continuity on compacta. On the right, the change \(x=s+yz\) and the integrability of \(1/(1+z^2)\) give \(L(x)\,dx=\pi d\nu(x)\) by dominated convergence and finiteness of \(\nu\). Evenness yields
\[
       \int_0^\infty s^2 L(s)\,ds\le \pi\langle Q^2\rangle/16.       \tag{12}
\]

**Distance estimate (proved).** For \(E\ge0\), set \(\eta=L(\sqrt E)\). Choose a multiplier of modulus \(e^{-\eta T}\) and associated nonzero solution \(u\), and put \(a=e^{\eta x}u\). Then \(a\) and \(a'\) satisfy the same unit-modulus matching condition. The equation becomes
\[
    (H-E)a=-2\eta a'+\eta^2a,\qquad
    \|a'\|_2^2+\langle Q|a|^2\rangle=(E+\eta^2)\|a\|_2^2.
\]
The second formula follows by taking the real part after pairing with \(a\). These are cell norms. Cutting off as in §2 and using the line spectral theorem gives
\[
     d_Q(E)\le (2\sqrt{E+\eta^2}+\eta)\eta.
\]
For \(E\le3/2\) and \(\eta\le1\) this is at most \(5\eta\). For \(\eta>1\) use \(d_Q(E)\le\|Q\|_\infty\le1\) from the cutoff free plane wave. Substitution \(E=s^2\) in the integral in (10) now gives at most \(10\int_0^\infty s^2L(s)ds\), proving (10).

### 5.2 How to split the energy

**Proved.** Write \(V_0=m_0-\sum_j v_j(x_j)\) after an orthogonal change of coordinates, where each \(v_j\) is its original profile's essential supremum minus that profile. Then \(0\le v_j\le b_j\), \(m_0\le1\), \(m_0-\sum b_j\ge-1\), by independence of coordinates. Let \(H_j=-\partial_j^2+Q_j\), \(Q_j=\delta v_j\in[0,1]\). We seek a point of the spectrum of their sum near \(1+\delta m_0\). Any sum of spectral points is available. Indeed, by the spectral theorem each has unit approximate eigenvectors in \(H^2(\mathbb R)\). Products of these vectors are in \(H^2(\mathbb R^d)\), and the norm of the residual for the sum is at most the sum of the residual norms.

In 3D take \(e_3=\inf\sigma(H_3)\in[0,\delta b_3]\) by nonnegativity and the free constant wave with cutoffs. In 2D put \(e_3=0\). Thus
\[
     S=1+\delta m_0-e_3\in[1-\delta,1+\delta].
\]
Write \(d_j=d_{Q_j}\). For any \(a\in[0,S]\), take nearest spectral points to \(a\) and \(S-a\) for the first two factors. Then
\[
  \operatorname{dist}(0,\sigma(D^2-1-\delta V_0))
       \le d_1(a)+d_2(S-a).
\]
Average in \(a\) with weight \(\sqrt{\min(a,S-a)}\), whose integral is \(\sqrt2\,S^{3/2}/3\). By (10) the resulting bound is
\[
   \frac{3}{\sqrt2 S^{3/2}}\frac{5\pi}{8}
        (\langle Q_1^2\rangle+\langle Q_2^2\rangle)
   \le\frac{15\pi(b_1^2+b_2^2)\delta^2}{8\sqrt2 (1-\delta)^{3/2}} .
\]
Using approximate eigenvectors, adding \(-\delta(V-V_0)\) costs at most \(\delta\|V-V_0\|_\infty\) in this distance bound. Apply (4) to obtain (3). Finally \(b_1+2b_2\le2\) implies \(0\le b_1\le2/3\) and \(b_1^2+b_2^2\le b_1^2+(1-b_1/2)^2\le1\), by checking the endpoints of this convex quadratic. This proves the asserted 3D constant.

## 6. Numerical tests and limitations

**Numerical.** Scripts and their text outputs are in `scripts/` and `output/` with matching stems. The computations use double precision. They check inequalities and identities in small examples. They do not certify gaps or replace the proofs.

* `wave_test.py` checks direction probabilities, the derivative bounds, scalar and electric residuals by independent FFT differentiation, and the weighted spectral test against plane-wave generalized eigenvalues for two 3D cases (box radii 1, 2, 3). It uses a simpler preliminary cutoff that can drop just one sign of a pair. The largest FFT residual-identity error divided by the scalar norm was below \(1.3\cdot10^{-9}\), including a stress test with a frequency above 100. The smallest wave number in the separate large-phase test was about \(1.5\cdot10^{-4}\), with imaginary phase exceeding 31 in magnitude.
* `wiener_test.py` implements §3 including both signs, the combined expectation bound, coefficient and fourth-mean bounds, and electric lift. The worst of the three individual angular expectation ratios was 1 to displayed precision. Ten tests with 245 pairs included almost parallel directions, very small frequencies down to \(10^{-22}\), mixed scales and deletions. The largest tested scalar residual ratio to \(t^2\) including the scalar step for Maxwell was below 0.11. For the very small frequencies it computes the paired real part analytically to avoid cancellation in floating point.
* `order_test.py` tests (9), the polynomial norm estimates, choice of order and projected constant mode in 2D and 3D. In one three-dimensional example with smallest wave number \(10^{-8}\), at \(\delta=.008\) the successive residual norm estimates were \(8.89\cdot10^{-6},2.37\cdot10^{-8},8.6\cdot10^{-11},3.59\cdot10^{-13}\). This last sequence explores orders beyond the crude uniform sufficient condition.
* `transfer_test.py` uses exact constant-layer transfer formulas and numerical quadrature. For constant, binary, asymmetric, and longer-period inputs, the ratios of the truncated moment to (12) were about \(1,0.980,0.991,0.994\). It also checks the Riccati identities, Poisson kernel, distance and weighted assembly estimates. A first midpoint rule for the kernel overestimated the constant example by about \(1.3\cdot10^{-6}\), fixed by Gaussian quadrature in the angle variable.
* `seed_averaging.py` tests the last weighted averaging step treating the four interval arrays in seed A as numerical inputs only. The test includes nonzero pair minima. For the 3D file at \(\delta=.35\) (cell side about 2212 wavelengths at the test energy), the pair minimum with the third energy fixed at its bottom was \(6.29\cdot10^{-8}\), the weighted average \(0.00200\) and its bound \(0.12071\). No accuracy or gap claim from those files is assumed.

**Heuristic and limitations.** Directly adding a first-order Fourier corrector to a plane wave encounters a factor \(1/|q|\) at low frequencies. The exponential avoids this in the scalar residual, but using absolute sums for the *gradient* after an angular cutoff still costs a logarithm by integration of \(1/|d|\). The paired real-part bound and fourth-mean argument remove that loss. For unrestricted profiles the proof of (6) costs \(\ell^1\) mass and can be ineffective. The higher-order argument pays for every signed sum, which grows rapidly with the number of modes. Separation in §5 needs tensor products and does not by itself treat general Maxwell fields or scalar perturbations larger than the error term in (3). I have no construction beating \(\delta^2\) and no general upper bound at exponent two. The lower bound in Theorem 6 still loses one logarithm. The numerics and limitations specific to the additional theorems are given with their proofs. The [report](report.md) describes how to replay the tests.


**Heuristic and numerical, a failed construction search.** I tried a slow fan of gratings with vectors \((a,j a^2)\) in transverse and longitudinal coordinates. The idea was to flatten transverse bands in each angular region by using a resonant member of the fan, then backscatter from a fast wave. The tentative balance \(a\sim\delta^{2/3}\) comes from putting order \(a^2\) amplitude on order \(1/a\) vectors in squared mean. If two transverse directions could be flattened over angles \(a\), a count of \(a^{-2}\) fast vectors would suggest width \(\delta a\). This ignores coherence, angular overlap, and the cost of a uniform bound. I tested the simpler local dispersion
\[
  \big[(D_X+\theta)^2+2D_Z+A\sum_{j=-J}^J\cos(X+jZ+\phi_j)\big]/2
\]
in transverse and longitudinal plane waves and by an independent split-step propagation over \(Z\), in transverse_pilot.py. I measured concentration of the central transverse mode, averaged over 33 quasi-momenta and the longitudinal period, in arcs of the quasienergy circle. At \(A=6\) a single grating gave mass about .43 in the best arc of length .01. Five harmonics on either side with chirped phases gave only .0415 at plane-wave cutoffs 5 and 18, and .0292 at transverse cutoff 16 with time propagation. These latter figures are sensitive to truncation. A separate enlarged calculation at one quasi-momentum cross-checks low moments to .0003. This gave me no evidence for the intended flattening. It is not a complete 3D construction or a proof of failure.
