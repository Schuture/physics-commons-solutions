# Correlations over a finite range and approximate periods

**Theorem 41 (proved).** In the mid-gap coordinates of [NOTES.md](NOTES.md) take either 3D problem, \(0<\delta\le1/2,\ 0<h\le1/4,\ K\ge1,\ A=10^5 K/h,\ Y=\log(2/\delta)\). Write \(V=U+W\) for real profiles on the same period cell, with
\[
    \|U\|_\infty\le K,\qquad
          \sum_{||q|-2|<h}|\widehat U(q)|^2\le K\delta.
\]
Let \(\gamma\) be a translation drawn from **any** probability measure on the period torus, and suppose
\[
       \mathbb E\|U(\cdot+\gamma)-U\|_2^2\le K^2\delta^2,
          \qquad C(x,y)=\mathbb E W(x+\gamma)W(y+\gamma).           \tag{J41}
\]
The norm is root mean square on the cell. For some finite \(R\ge1\), impose either one of the following conditions, with \(\langle\cdot\rangle\) the cell average and \(C_+=\max(C,0)\).
* For every dyadic \(1\le L<R\),
\[
 \left\langle\operatorname*{ess\,sup}_{L<|x-y|\le\min(2L,R)}
                                C_+(x,y)\right\rangle_x\le K/L.     \tag{J42}
\]
* Denote by \(C_Q\) the operator with kernel \(C\) on \(L^2(Q)\) for a cube \(Q\), with ordinary Lebesgue measure. Assume
\[
                   \langle\| C_{a+[0,R]^3}\|\rangle_a\le K.        \tag{J43}
\]

Then
\[
                w\le A^{1000}Y^{120}\delta^2+512/R.                 \tag{J44}
\]
Thus \(R=\delta^{-2}\) suffices for the square bound up to logs, and one can shorten the range further by logarithms. The result allows approximate repetitions, with no subgroup condition. Under (J42) only an average over the starting point is needed. Frequencies of \(W\) can have order-one total power on the **exact** sphere of radius 2.

**Idea.** Start with the independent spectral weights of [DECORRELATION.md](DECORRELATION.md). Enlarge the averaging ball for the reference. Momentum shifts of size at most the trial width then give an operator upper bound for the original weight. Averaging these majorants with a positive Fourier density gives a weight with kernel supported at distances of order the reciprocal trial width. This avoids estimating a far tail and uses positivity twice. All results through §4 are **proved**.

## 1. A local estimate at every starting point

Assume failure of (J44) and use D.1 of DECORRELATION with \(t=w/256\). Thus \(t>A^{998}Y^{120}\delta^2\), \(t\le\delta/64\), \(t>2/R\). Apply (D4) to each translated medium \(V(\cdot+\gamma)\), always comparing with the **same** \(U\), and writing \(F_\gamma=V(\cdot+\gamma)-U\). We get
\[
     10^{-6}t\le A^{100} Y^{82}\delta^2+
                   10^7Y^2\delta^2\,\mathbb E\tau(G F_\gamma G F_\gamma).
                                                                    \tag{J45}
\]
Here \(\tau\) is trace per unit volume as in R.1 of [RAYS.md](RAYS.md). The proof of (D4) uses only the bounds on \(U\), the bound \(\|F_\gamma\|_\infty\le2K\) and spectral exclusion for the translated medium. In particular it needs no extra periods of \(U\).

Use the weight \(G\) defined just before (D4), as an operator on the physical scalar or three-component space. Denote by \(G'\) the same weight with \(s\) uniform on the ball of twice the radius \(l=(10^5/h)^{-12}\). Both are positive, of norm at most \(1/t\), with Fourier support at each end in \(|p|\le2\). For either weight \(B\), (D5) gives
\[
 \left\|\fint_{|z|\le a} e^{-iz\cdot x}B e^{iz\cdot x} dz\right\|
                       \le A^{12}Y/a,\qquad 0<a\le l/10 .           \tag{J46}
\]
In the enlarged case the same proof has \(|s_0|\le3l\), \(|s_0+z|\le4l\) and at most the same factor 8 for enlargement of normalized volume. All the secant and frame estimates of D.2 continue to hold.

We need pointwise and local bounds, with matrix Hilbert–Schmidt norm in the kernel integrals
\[
 \begin{split}
       \operatorname{tr} B(x,x)&\le A^{30}Y,\\
       \int_{|x-y|\le L}|B(x,y)|^2dy&\le A^{60}Y^2 L\qquad(L\ge1).
 \end{split}                                                       \tag{J47}
\]
For a component index \(i\) let \(f_{x,i}\) be the evaluation vector at \(x\) on the Fourier ball of radius 3, extended by zero in Fourier space. Its Fourier transform in unitary convention is \((2\pi)^{-3/2}e^{-ip\cdot x}\mathbf1_{|p|\le3}e_i\), so its norm is less than 1. In particular \(B_{ij}(x,y)=\langle f_{x,i},B f_{y,j}\rangle\) gives a continuous kernel, by testing compactly supported functions. The shifted operators in (J46) have Fourier support inside that ball as well. Their diagonal kernel equals the original diagonal, so take \(a=l/10\) and test (J46) on the evaluation vectors to get the first line.

For a ball \(D\) of radius \(L\ge10/l\) and centre \(x\), one has
\[
             \|\mathbf1_D B\mathbf1_D\|\le4 A^{12}Y L .
\]
Indeed for \(g\) supported in the ball use \(a=1/L\) and \(m(y)=\fint_{|z|\le a} e^{iz\cdot(y-x)}dz\), real and at least \(\cos 1>1/2\) on that ball. Write \(g\) as the average of \(e^{iz\cdot(y-x)}g/m\), extending the quotient by zero. Apply Jensen's inequality to the squared norm after \(B^{1/2}\), then (J46). Now
\[
  \sum_i\|\mathbf1_D B f_{x,i}\|^2
       \le\|\mathbf1_D B\mathbf1_D\|\sum_i\langle f_{x,i},B f_{x,i}\rangle .
\]
The left side is the integral in (J47). Increasing smaller radii to \(10/l\) proves (J47), since \(1/l\le A^{12}\).

## 2. A positive comparison with compact spatial range

Write \(B^z=e^{-iz\cdot x} B e^{iz\cdot x}\). With \(\Pi\) the projection on \(|p|\le3\) in all physical components, we claim the operator inequality
\[
          G\le 10^{12}((G')^z+t\Pi)\qquad (|z|\le t).               \tag{J48}
\]
In the shifted reference use displacement \(s+z\) in place of \(s\) so that the base labels, angular cells and inner shell are unchanged, as in D.2. Every original \(s\) gives an allowed \(s+z\) since \(t<l\). In fixed base coordinates write \(D_0,D_1\) for the two inner Hermitian matrices, and \(J_0,J_1\) for their isometric embeddings at the same physical labels after shifting back. As in D.3 the norms of the two differences are at most \(10|z|,10^4|z|\), respectively, by differentiation of the two rotations and the quadratic kinetic diagonal. Therefore
\[
   D_1^2+t^2I\le 201(D_0^2+t^2I),\qquad
        (|D_0|+t)^{-1}\le30(|D_1|+t)^{-1}.
\]
The first inequality follows by the squared sum bound on vectors. For the second use \((x^2+t^2)^{1/2}\le |x|+t\le\sqrt2(x^2+t^2)^{1/2}\) and order reversal of inverse square roots. The latter follows by integrating \(u^{-1/2}(X+uI)^{-1}/\pi\) on the positive half-line, using the scalar integral by diagonalization and inverse order by congruence.

In the form of the original embedded weight, replace \(J_0^*\) by \(J_1^*+(J_0^*-J_1^*)\). The squared sum bound costs at most 60 times the new embedded form and \(2\cdot10^8 t\Pi\), since both embeddings are supported on \(\Pi\). Average and enlarge the translated ball to the doubled ball by positivity, at a ratio of volumes 8. This proves (J48).

Let \(Q=[0,1/t]^3\) and use the probability density
\[
        d\nu(z)=(2\pi)^{-3}|Q|^{-1}\left|\int_Q e^{-iz\cdot x}dx\right|^2dz .
\]
Its mass on \(|z|\le t\) is at least \(10^{-3}\), by scaling to the unit ball and using \(\operatorname{sinc}(u)\ge .9\) for \(|u|\le1/2\). Its characteristic function is
\[
          m(v)=|Q\cap(Q+v)|/|Q|=\prod_{j=1}^3(1-t|v_j|)_+
\]
by Plancherel. Average (J48) on the small ball, then include all shifts in its positive right side. We obtain
\[
   G\le10^{15}(H+t\Pi),\qquad
   H=\int (G')^z\,d\nu(z),\qquad H(x,y)=m(x-y)G'(x,y).             \tag{J49}
\]
Although \(H\) need no longer be band limited, it is positive with \(\tau H=\tau G'\le A^{30}Y\). Indeed every shift preserves the trace by translation of the quasi-momentum, and the average of traces uses nonnegative diagonal entries in a fibre basis. The diagonal trace identity for \(G'\) also follows by writing \(\tau G'=\tau |(G')^{1/2}|^2\), using (R3) and the band-limited evaluation vectors.

## 3. Applying the two correlation conditions

Write \(W_\gamma=W(\cdot+\gamma)\), \(E_\gamma=U(\cdot+\gamma)-U\). By positivity the expression \(\tau G F G F\) for a real multiplier \(F\) is the squared Hilbert–Schmidt norm per volume of \(G^{1/2}F G^{1/2}\). The squared sum bound separates \(W_\gamma,E_\gamma\) with a factor 2. For the second part (J47) and (J41) give
\[
     \mathbb E\tau G E_\gamma G E_\gamma
       \le t^{-1}\mathbb E\tau G E_\gamma^2
       \le t^{-1} A^{30}Y K^2\delta^2\le A^{32}Y .
\]
The trace of a band-limited positive operator times the squared multiplier uses the integrated diagonal as above. For the first part, increase the two weights successively using (J49). In fact \(F B F\) is positive for every positive \(B\), so the trace is increasing in each weight individually, even for signed \(F\). By \(\|W_\gamma\|_\infty\le2K\), \(\tau\Pi<2\) and the trace bound on \(H\),
\[
   \mathbb E\tau G W_\gamma G W_\gamma
      \le10^{30}\left(A^{34}Y+
                    \mathbb E\tau H W_\gamma H W_\gamma\right).
\]
All trace inequalities may be applied fibre by fibre. The last term inside the parentheses is, by (R3),
\[
              \left\langle\int_{\mathbb R^3}
                   m(x-y)^2 |G'(x,y)|^2 C(x,y)dy\right\rangle_x.    \tag{J50}
\]
Now \(m\) vanishes for \(|x-y|>\sqrt3/t<R\). Under (J42), use (J47) for \(L=1\) with \(|C|\le4K^2\), then on each indicated annulus with upper radius \(2L\). Each annulus costs at most \(2A^{60}Y^2 K\). Only annuli reaching \(\sqrt3/t\) from below need be counted, at most \(5Y\) since \(t>\delta^2\). The result is at most \(A^{65}Y^3\).

For (J43), use a single factor \(m\) as the normalized measure of translates \(a+Q\) containing both points. The remaining kernel
\[
                       m(x-y)|G'(x,y)|^2
\]
is positive semidefinite with diagonal bounded by \(A^{60}Y^2\). Explicitly take the vectors \(v_{x,i}=(G')^{1/2} f_{x,i}\), and use the Gram representation by
\[
      |Q|^{-1/2}\mathbf1_{x-Q}\otimes
                      \sum_i v_{x,i}\otimes\overline{v_{x,i}} .
\]
On any finite cube the integral against the covariance is therefore bounded above by the operator norm of that covariance times the integral of the diagonal. This follows by expanding the Gram vectors in an orthonormal basis, with convergence by square integrability. By periodicity in the joint variables, (J50) is the cell average over \(a\) of these integrals on \(a+Q\) divided by \(|Q|\). For example substitute \(x=a+v,\ y=a+u\) with \(u,v\in Q\), translate the average in \(a\), and integrate in \(u-v\) to recover the removed factor \(m\). Since \(1/t<R\), (J43) bounds the averaged norm by \(K\) by compression. This gives at most \(K A^{60}Y^2\). Either estimate contradicts (J45) and the lower bound on \(t\), proving (J44).

## 4. A translation set which is not a subgroup

Use the example of DECORRELATION D.5 for the scalar or Maxwell profile, first multiplying its \(W\) and the nonconstant-background part (the whole part before the Maxwell offset) by \(1/2\) for slack. Denote \(P=\prod_j d_j\). Keep \(W\) as just scaled. Enlarge the cell side from \(2\pi LP\) to \(2\pi LPN\), \(N=\lceil100/\delta\rceil\). Add to the scaled background
\[
                      \frac1{32}\sum_{i=1}^3\cos(x_i/(LPN)).
\]
The normalized profiles are admissible and \(U\) still has no frequencies near 2. The three added nonzero coefficients force every period of this new background to be in the enlarged lattice. Average over the **old representatives** \(2\pi L j,\ j\in\{0,\ldots,P-1\}^3\) rather than a subgroup of the new torus. Every old background term is invariant, and each of the new cosines moves by at most \(2\pi/N\) in value. This gives (J41) with \(K=10\). The estimate of D.5 gives (J42) through \(R=\delta^{-2}\) with the same constant. The scaled carriers still have squared power at least \(1/2048\) on the sphere itself. This example concerns the hypotheses at a prescribed energy and makes no existence assertion.

## 5. Tests

**Numerical.** The script compact_average.py checks the order inequalities, including the rotated transverse frames, and transfer to a quadratic trace. The maximum embedded weight ratio was below 3 in the tested pencils. A finite cyclic model checks the compression bound, local row integral, exact triangular factor and the two estimates of (J50), using a translation law that is not uniform. The unit cube Fourier mass in the unit ball was about .0161 by sampling. The inequality in the proof uses the explicit lower bound. The rational phase and shifted block tests are those in DECORRELATION D.6.

**Limitation.** A condition on the ordinary full autocorrelation of \(W\) alone need not give (J41)–(J43) for the same averaging measure as the approximate repetitions of \(U\). This argument still requires compatibility between the two profiles.
