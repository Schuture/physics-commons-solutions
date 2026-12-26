# One starting momentum and the cost of leaving a cap

**Theorem 28 (proved).** Use either problem in 3D, or the scalar problem in 2D, in the mid-gap normalization of [NOTES.md](NOTES.md). Fix \(0<b\le .01,\ 0<\delta\le10^{-12} b\), a unit vector \(e\) and the **single finite set**
\[
       \mathcal S=\{p\in e+\Gamma^*: \big||p|^2-1\big|\le b\}.
\]
Thus \(e\) itself is a label. Let \(\mathcal Q_j\) consist of sums of at most \(j\) occupied Fourier vectors of \(V\), allowing repetitions and the empty sum. Use any \(f:\mathcal S\to[0,1]\) with \(f(e)=1\) and \(f(p)=0\) when \(p\cdot e<1/2\). Put
\[
   \tau_j=\max\{|f(p)-f(p')|:p,p'\in\mathcal S,\ p-p'\in\mathcal Q_j\},
                      \qquad \omega=10\delta/b .
\]
Then
\[
                w\le 10^5\delta \sum_{j\ge1}\omega^{j-1}\tau_j .      \tag{W1}
\]
In particular put edges between these shell labels with cost \((2\omega)^{1-j}\) when their difference is a sum of \(j\) occupied vectors. Intermediate momenta in a sum need not stay in the shell. If \(D\) is the least total cost to reach a label with \(p\cdot e<1/2\) from \(e\), then
\[
                         w\le 2\cdot10^5\delta/D .                    \tag{W2}
\]
Infinite distance rules out the gap. Even a first-step test gives a square law without logarithms. It suffices that a path using only single transfers needs at least \(1/\omega\) steps to leave the cap. Indeed a path using any other edge already costs at least \(1/(2\omega)\). If no sum of at most \(m\) transfers, used as an edge and iterated **arbitrarily often**, connects the starting point to the exterior of the cap, then
\[
                          w\le 2\cdot10^5\delta\,\omega^m .           \tag{W3}
\]
See W.5–W.6 for classes of slow modulations. No bound on the number of Fourier modes in a modulation is needed.

**Idea.** Eliminate the complement of the shell exactly. The commutator with \(f\) is bounded using transfers one order at a time. For the remaining argument only a *single label* with \(f=1\) is needed, even when the starting wave spreads across many perturbed levels. We integrate a resolvent matrix entry in a complex radial shift. A comparison of two imaginary parts at different dampings gives a vector from the **square** of a resolvent, with controlled relative residual after applying the cutoff. The argument is independent of the longer angular partition proofs. All statements through W.6 are **proved**.

## W.1. Exact elimination

Use \(a=b/1000\). Move the momenta to \(p+xe\), \(|x|\le a\), keeping the labels fixed. For scalar use the kinetic symbol minus 1. For Maxwell use the electric symbol \((|p+xe|^2-1)I-(p+xe)(p+xe)^{\mathsf T}\). In Maxwell rotate coordinates on the shell by the shortest rotations from \(\widehat p\) to \(\widehat{p+xe}\), starting from any fixed orthonormal frames at the unshifted labels with longitudinal direction last. Use physical coordinates off the shell. Keep all scalar shell components or the two transverse components per shell label, and eliminate everything else including longitudinal shell components. Denote the exact Schur complement of the kinetic matrix minus \(1+\delta V\) by \(H(x)\).

We record bounds also for \(x=z\) complex, \(|z|\le b/100\). Continue analytically with bilinear squares and the transposes of the real rotations. The free inverse on the eliminated space has norm \(\le10/b\). On an outside label it is
\[
   \frac{1}{P\cdot P-1}\qquad\text{or}\qquad
   \frac{I-PP^{\mathsf T}}{P\cdot P-1},\qquad P=p+ze.
\]
For \(|p|\le2\) the denominator has modulus at least \(.95 b\), and beyond 2 it is at least \(.7|p|^2\). On the longitudinal shell components the inverse is \(-1\). The rotations and their analytic transposes have norm \(\le2\). For example write \(u=\widehat p,\ v=P/\sqrt{P\cdot P},\ J=vu^{\mathsf T}-uv^{\mathsf T}\). The formula \(I+J+J^2/(1+u\cdot v)\) works since \(|v-u|<.01\) by the binomial series on this disk. Thus multiplication by \(V\) in the rotated system has norm \(\le4\), and at real arguments norm \(\le1\). A geometric series on the exterior gives a perturbed inverse of norm \(\le20/b\). Consequently
\[
     H(z)=\operatorname{diag}\big((p+ze)\cdot(p+ze)-1\big)+E(z),
           \qquad \|E(z)\|\le100\delta,\quad
              \sup_{|z|\le a}\|E'(z)\|\le10^5\delta/b .             \tag{W4}
\]
Indeed \(4\delta+16\delta^2(20/b)\) bounds the perturbation and the derivative follows from the Cauchy integral on a circle of radius \(b/200\). These arguments also prove analyticity in operator norm, by the uniform symbol bounds on the larger disk and the convergent series. At real arguments \(H\) is Hermitian.

Given a shell vector \(v\), add the eliminated solution so that the original residual vanishes there. Its full norm is at least \(\|v\|\), and its residual has norm \(\|H(x)v\|\). The exterior solution is in the free graph domain, since it is obtained by the free inverse acting on square-summable data. Thus after Fourier truncation in the graph norm the quasi-periodic test of §2 of NOTES.md applies. In particular
\[
                         (w/4)\|v\|\le\|H(x)v\|                     \tag{W5}
\]
by (4) there. This avoids any need for continuity of eigenvectors with respect to the radial shift.

## W.2. A bound on the commutator

Let \(X\) be the scalar diagonal \(f\) on the retained components. At real \(x\) expand \(E(x)=\sum_{j\ge1}E_j(x)\) from the Schur complement and exterior series, with exactly \(j\) multiplications by \(\delta V\) in each term. Then
\[
 \|E_j\|\le\delta\omega^{j-1},
        \qquad (E_j)_{p,p'}=0\quad\text{if }p-p'\notin\mathcal Q_j.
\]
The rotations, exterior free inverses and coordinate selections preserve the momentum label. This support assertion also holds for infinite Fourier series since each application of the bounded multiplication to a vector supported in a given set can be taken as a norm limit with finitely supported input.

For a matrix \(B\) vanishing between labels with \(|f(p)-f(p')|>s\), we have \(\|[X,B]\|\le4s\|B\|\). The case \(s=0\) is immediate. Otherwise group labels by \(\lfloor f(p)/s\rfloor\), and replace \(X\) by its rounded-down values in multiples of \(s\), with norm change at most \(s\). The rounded commutator is the difference of two off-diagonals in these blocks times \(s\). Each of those two matrices has norm at most \(\|B\|\), being between orthogonal input and orthogonal output blocks. Hence
\[
                 \|[X,H(x)]\|\le c,\qquad
               c=4\delta\sum_{j\ge1}\omega^{j-1}\tau_j .            \tag{W6}
\]
In particular there is no sum of absolute Fourier coefficients here.

## W.3. A vector near the starting point

Let \(C(z)\) denote the compression of \(H(z)\) to the cap \(p\cdot e\ge1/2\). Let \(v_0\) be a unit vector at the single label \(p=e\), with either component in the Maxwell case. For \(0<\eta\le a/10^4\) we claim that for some \(-a<x<a\), writing \(R=(C(x)+i\eta)^{-1}\),
\[
                    \|R v_0\|\le4\eta\|R^2 v_0\| .                  \tag{W7}
\]
The location \(x=0\) itself need not work.

For \(|z|\le a,\ y=\operatorname{Im}z\ge0\), (W4) and the cap condition give \(\operatorname{Im}C(z)\ge(y/2)I\) in Hermitian form order. Indeed the kinetic imaginary part is \(2y(p\cdot e+\operatorname{Re}z)\) and \(\|\operatorname{Im}E(z)\|\le10^5(\delta/b)y\). For \(\lambda=\eta,2\eta\), the function
\[
          g_\lambda(z)=\langle v_0,(C(z)+i\lambda)^{-1}v_0\rangle
\]
is thus analytic on the closed upper half-disk, with the inner product linear in its second variable. On the upper semicircle \(z=ae^{i\theta},\ 0<\theta<\pi\), compare the inverse applied to \(v_0\) with \((2z)^{-1}v_0\). We have
\[
  |g_\lambda(z)-(2z)^{-1}|
      \le \frac{a^2+100\delta+\lambda}{2a}\frac{2}{y}.
\]
The error numerator follows by applying \(C(z)+i\lambda-2zI\) to \(v_0\). Multiply by \(h(z)=1-z^2/a^2\), whose modulus on the arc is \(2y/a\). The error of the arc integral is at most \(2\pi(a+100\delta/a+\lambda/a)<.01\). The comparison integral of \(h(z)/(2z)\) on the arc from \(a\) to \(-a\) is \(i\pi/2\). The contour integral of \(h g_\lambda\) vanishes. Consequently
\[
   1.5\le I_\lambda:=-\int_{-a}^a h(x)\operatorname{Im}g_\lambda(x)\,dx
       =\lambda\int_{-a}^a h(x)\|(C(x)+i\lambda)^{-1}v_0\|^2dx
                                                               \le1.65 .
\]
On subtracting half of \(I_{2\eta}\) from \(I_\eta\), the scalar factor at eigenvalue \(s\) in the integrand, apart from \(h\), is
\[
          \frac{3\eta^3}{(s^2+\eta^2)(s^2+4\eta^2)}
                              \le\frac{3\eta^3}{(s^2+\eta^2)^2}.
\]
Thus
\[
           .675\le3\eta^3\int_{-a}^a h(x)\|R^2v_0\|^2\,dx .
\]
Together with \(I_\eta\le1.65\) this implies (W7) since \(1.65<16\cdot .675/3\).

## W.4. Applying the cutoff

If \(c>0\), take \(\eta=32c\). When this exceeds \(a/10^4\), \(w\le4\delta\le10^4 c\) by our contrast range. For \(c=0\) take any sufficiently small positive \(\eta\). At the shift of (W7) put \(u=R^2 v_0\), extended by zero outside the cap. For the next commutator restrict \(X\) to the cap, so \(Xv_0=v_0\) and \(\|[X,C]\|\le c\). From \([X,R]=-R[X,C]R\),
\[
   \|Xu-u\|\le (c/\eta)\|R^2v_0\|+(c/\eta^2)\|Rv_0\|
                          \le(5c/\eta)\|u\|,\quad
                    \|Cu\|\le5\eta\|u\| .
\]
Return to the full shell. Because \(X\) vanishes off the cap, \(X H u=X C u\). Therefore
\[
       \|H X u\|\le(5\eta+c)\|u\|,\qquad \|X u\|\ge .8\|u\| .
\]
Estimate (W5) gives \(w\le10^4 c\) when \(c>0\), and rules out a gap when \(c=0\) by letting \(\eta\downarrow0\). This proves (W1) with room in its constant.

For (W2), when \(D<\infty\) take \(f(p)=(1-\operatorname{dist}(e,p)/D)_+\) using the least path costs and zero for unreachable labels. Then \(\tau_j\le(2\omega)^{1-j}/D\) and the geometric sum gives (W2). If \(D=\infty\) use the indicator of the connected component. For (W3) take the indicator of the component reached with edges of order at most \(m\), so all \(\tau_j=0\) for \(j\le m\).

## W.5. Modulations in a plane or a slab

Take \(0<r\le .1,\ b=r^2/10,\ \delta\le10^{-12} b\), and a fixed unit \(e\). Suppose each occupied Fourier vector satisfies at least one of
\[
  |q\cdot e|\le s,\qquad
       \big||q|^2-2e\cdot q\big|>2b+4r|q| .                        \tag{W8}
\]
The second alternative is automatic at \(|q|>3\). Then
\[
                  w\le 10^5\delta\big(s/r^2+20\delta/b\big).         \tag{W9}
\]
This is a log-free square bound at \(s\le K\delta\). The modes in the slab can have arbitrary tangential lengths, including arbitrarily slow variations and backscattering. The remaining Fourier support may be fully three-dimensional.

Indeed take \(f(p)=\min(1,(1+(p\cdot e-1)/r^2)_+)\). Where it is positive on the shell we have \(|p-e|^2\le b+2r^2\). For \(q=p-p'\), \(p,p'\) in the shell, \(f(p)>0\), we have \(\big||q|^2-2p\cdot q\big|\le2b\). This rules out the second condition in (W8). Interchange the two endpoints if needed, since the Fourier support is symmetric. Thus \(\tau_1\le s/r^2\), giving (W9). More generally if (W8) holds with \(j s\) in place of \(s\) on \(\mathcal Q_j\) for \(1\le j\le m\), then
\[
                  w\le 2\cdot10^5\delta (s/r^2+\omega^m)            \tag{W10}
\]
by the sum of \(j\omega^{j-1}\). The first term alone suffices if the condition holds at every order.

Here is an exponential bound allowing an unbounded number of carriers. Let \(\Lambda\) be a discrete additive group of carrier frequencies with
\[
        \big||Q|^2-2e\cdot Q\big|\ge 100r
                         \qquad(0<|Q|\le4,\ Q\in\Lambda).
\]
Suppose every occupied mode lies in \(\Lambda+\{v:v\perp e,\ |v|\le u\}\), where \(0<u\le r\). Take \(m=\lfloor r/u\rfloor\). Each word of at most \(m\) letters then has the form \(q=Q+z,\ Q\in\Lambda,\ z\perp e,\ |z|\le r\). If \(|q|\le3\) and \(Q\ne0\), the left side of the second condition of (W8) is at least \(100r-8r\) by the difference of squared lengths. For \(Q=0\) use \(s=0\). Therefore
\[
                  w\le 2\cdot10^5\delta(10\delta/b)^{\lfloor r/u\rfloor}.
                                                                    \tag{W11}
\]
In particular \(u\le\delta^\beta\) at fixed \(r,\beta>0\) gives decay faster than every power. The same proof covers length-\(u\) modulations in a slab of thickness \(2s\) around that plane using (W10), since the additional change of the linear term is at most \(2r\). These statements require the total profile to be periodic as in the question. The carrier group need not itself contain the modulations. This matters because a fixed short spatial period would already obstruct gaps.

There is also a direct derivative bound. If \(\partial_e V\) in the weak sense has \(L^\infty\) norm at most \(K\), then for \(b=.01,\ \delta\le10^{-14}\) we have
\[
                               w\le 10^6\delta K .                  \tag{W12}
\]
To see it first use the diagonal \(P\) of \(p\cdot e\) on the shell. In a term \(E_j\) of W.2 the commutator with \(P\) is the sum of \(j\) products with one multiplication replaced by multiplication by \(-i\partial_e V\) with the same contrast factor. Indeed conjugate by the unitaries multiplying all labels by \(\exp(i t p\cdot e)\). They preserve the kinetic, rotation and projection factors and translate \(V\) by \(te\). A difference of the two translated profiles is bounded by \(K|t|\) in essential supremum, by smoothing and then taking the limit in cell \(L^2\). This difference bound and telescoping products suffice directly to give
\(\|[P,E_j]\|\le j K\delta\omega^{j-1}\) upon taking the finite shell derivative. Use \(f(p)=(1-4(p\cdot e-1)^2)_+^4\). Its divided differences multiply the commutator with \(P\) at cost at most 100 in operator norm. Here are details. For the function \(F(x)=(1-4x^2)_+^4\) use \(\widehat F(\xi)=\int e^{-i\xi x}F(x)dx\). Fourier inversion and the integral of the derivative of the exponential along a segment bound the cost by
\[
   \int|\xi||\widehat F(\xi)|\,d\xi/(2\pi)
       \le \big(\|F'\|_2^2+\|F''\|_2^2\big)^{1/2}/\sqrt 2 <100 .
\]
Indeed use Cauchy–Schwarz with \((1+\xi^2)^{-1}\), Plancherel and the explicit polynomial. In the divided difference each exponential factorizes into left and right unitaries. Thus we can take \(c\le 200 K\delta\) in (W6). The last numerical step in W.4 gives \(w\le 5(5\cdot32+1)c\) for the small-\(c\) case, sufficient for (W12). For the other case \(w\le4\delta\le c\) since \(c>a/(32\cdot10^4)\) and \(\delta\le10^{-12}b\).

## W.6. Three pairs in three dimensions

Consider the 3D scalar or Maxwell problem with at most three occupied nonzero pairs, say \(\pm q_i\), and put \(Q=\min(1,\max_i |q_i|)>0\). Let \(m\ge1\) be integral. One sufficient condition is
\[
                    10^3 m^7 \sqrt\delta\le10^{-24} Q^2 .           \tag{W13}
\]
Then
\[
                  w\le2\cdot10^5\delta
                              \left(10^{10}m^5\delta/Q^2\right)^m.   \tag{W14}
\]
In particular one frequency of length bounded away from zero gives stretched-exponential decay for this Maxwell class. If using Theorem 27, one can replace \(10^3\sqrt\delta\) in (W13) by \(10 M_{10001}\delta Y^{90}\), with its constants at \(h=1/4\). This permits \(Q\ge\delta^\beta\) at small contrast for any fixed \(\beta<1/2\), still with stretched-exponential decay by taking \(m\) to grow as a sufficiently small power of \(1/\delta\).

Here are the period bounds used in this corollary. For any unit direction \(e\) with \(q_i\cdot e\in t_0\mathbb Z\) for all \(i\), \(t_0>0\), one has
\[
                       t_0\le 10^3\sqrt\delta .                    \tag{W15}
\]
When the \(q_i\) fail to span space there is no gap at all, since one can use \(e\) normal to their span in (W3) at all orders under (W13), or use the arbitrary short periods in K.1 of [PERIOD.md](PERIOD.md). For the latter one can take a period lattice generated by a sufficiently short translation in a direction perpendicular to all \(q_i\) and two suitably chosen independent periods. For full span take the lattice dual to the basis \(q_i\) with the usual \(2\pi\) convention. It contains \(R=2\pi e/t_0\), of length \(>\pi/2\) by K.1. Use just (K2) and (K13) with free radius 1. To bound the integrated **absolute** count error, use the Schur complement in K.1 on \(|p|\le2\). The distance in operator norm from the free compression is at most \(\delta+\delta^2/(1-\delta)\le2\delta\). At our small \(\delta\) only transverse or scalar modes with \(\big||p|^2-1\big|\le2\delta\) enter this count error, by the finite variational principle. Its integral is at most \(100\delta\) by the shell volume. By K.6 with \(\kappa=1\) the Fourier coefficient at a suitable multiple of \(R\) has free modulus at least \(.005/|R|^2\), whereas the perturbed one vanishes. This proves (W15). For the improved condition use (K1) with \(L=1/t_0,\ B_0\le\sqrt6,\ Z_0=0\), putting each occupied frequency in the annulus in its own group.

For either sufficient condition let \(D_*\) be the corresponding upper bound for \(t_0\), so \(m^7D_*\le10^{-24} Q^2\), \(D_*\ge\delta\). Define
\[
          \alpha=Q/(100m^2),\qquad \eta=1/[100(2m+1)^3],
              \qquad b=\min(\eta\alpha,\alpha^2)/100 .
\]
Then \(b\ge Q^2/(10^9m^5)\), and \(\delta\le10^{-12} b\). The words in \(\mathcal Q_m\) of length (Euclidean norm) \(<\alpha\) span at most a plane. Indeed three independent ones would give an invertible integer matrix of their coefficients in the \(q_i\) basis, with entries of absolute value at most \(m\). Its inverse has entries bounded by \(2m^2\), by the cofactors and integer determinant. This would give \(\max_i|q_i|\le6m^2\alpha<Q\).

* If the short words lie on a line of direction \(u\) (arbitrary if absent), take \(e\) with \(|e\cdot u|\ge1/4\) and
  \[
                 \big|2e\cdot q+|q|^2\big|\ge\eta|q|
               \quad(q\in\mathcal Q_m,\ |q|\ge\alpha).
  \]
  This is possible by uniform spherical height and at most \((2m+1)^3\) words. Starting at \(e\), the reachable shell labels using edges of orders up to \(m\) stay at \(e+z\) with \(z\) on the line, \(|z|\le3b\). Indeed for a longer word \(|q|\ge\alpha\) we have \(\big|2(e+z)\cdot q+|q|^2\big|\ge(\eta-6b)\alpha>2b\), so it cannot join two shell points. For a shorter one the new shift \(Z=z+q\) has \(|Z|\le3b+\alpha\). The shell condition gives \(b\ge |2e\cdot Z+|Z|^2|\ge(1/2-\alpha-3b)|Z|\), which proves the induction.
* If the short words span a plane, take its unit normal \(e\). Take two independent short words. The two rows of their integer coefficients have cross product \(c\ne0\) with entries bounded by \(2m^2\). Thus \((q_i\cdot e)_i\) is a scalar multiple of \(c\), of factor \(\pm t_0\) with \(t_0>0\) by full span. Every word \(q\) of order at most \(m\) has \(|q\cdot e|\le2m^3D_*\le\alpha^2/100\). Starting at \(e\), shifts \(z\) reached using short words lie in the plane and obey \(|z|\le\sqrt b\) by the shell condition. From such a point a longer word has
  \[
                |e+z+q|^2-1\ge(.9\alpha)^2-2\alpha^2/100>b,
  \]
  so no longer word can occur.

In either case all reached labels are in the cap of (W3). Apply that estimate to obtain (W14). These arguments do not assume any fixed lower bound on the lengths of the other frequencies or on any nonzero sum of frequencies.

## W.7. Tests and scope

**Numerical.** The script one_label.py checks the semicircle, the weighted real integrals, squared-resolvent comparison and commutator. At dimension 35 the central vector had inverse participation ratio above 18 in both tests. Real and arc computations agreed to below \(10^{-13}\). For a chain test an initial prescribed shift had ratio \(4.96\) in (W7), above 4. With the freedom to select the shift, the test attained \(2.46\) or better. The cutoff loss was below .016 in that test. The script transfer_graph.py tests the exterior inverse, support of successive Schur terms, a shortest path example, cap and three-mode geometry and constants. The first shortest-path call failed because of a non-contiguous array. The output uses a contiguous copy.

**Limitations.** A short path might use very small Fourier coefficients. The graph bound pays only for the order and ignores those small sizes. In particular generic profiles with diffuse full support need a different bound. For three pairs, when all three frequencies are very small relative to \(\sqrt\delta\), (W13) and its improved variant do not apply. The fourth-power estimate of Theorem 18 remains available.
