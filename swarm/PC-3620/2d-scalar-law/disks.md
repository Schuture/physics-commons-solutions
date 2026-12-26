# Equal disks and two material values

**Proved, using the coupled lower theorem.** For \(0<\delta\le10^{-20}\), there is a medium taking just the two values \(V=\pm1\), with **half of the area of each material**, giving
\[
                w\ge 8\cdot10^{-6}\delta^{4/3}.               \tag{D1}
\]
For \(0<\delta\le e^{-10^8}\) we can take \(.002\delta^{4/3}\). The plus material is a union of disjoint identical disks. Their radii and the minimum separation between their boundaries are bounded below by absolute positive constants in wavelengths, independent of the contrast.

Use the square of the main construction with its parameter chosen at \(\delta_0=\delta/8\), that is, \(N\) as in [NOTES.md](NOTES.md) with \(\delta_0\). Write \(h=\pi/N,\ \gamma=10^{-6}h^2,\ P=2\pi/\gamma,\ m=\lceil 500P\rceil\) and \(a=P/m\), so \(.001<a\le.002\). There are \(m^2\) disks per cell. In wavelengths all lengths below must be multiplied by \(\sqrt{\lambda_{\rm mid}}/(2\pi)\), with the same bounds on \(\sqrt{\lambda_{\rm mid}}\) as in [NOTES.md](NOTES.md). The cell has side \(P\), the disks have radius \(r=a/\sqrt{2\pi}\), and the separation of boundaries is at least \(.007a\) before this conversion. We prescribe the low Fourier coefficients exactly, including their phases, and can ignore the changes in the other coefficients in the weighted norm. No limit in disk size is required.

## 1. Matching Fourier coefficients with disk centers (proved)

Use the periodic square of side \(P\). Suppose that a real function \(\rho\) has spatial mean 1 and \(|\rho-1|\le.126\). We construct centers \(z_j\) for the disks so that for every real trigonometric polynomial \(p\) on this square supported on frequencies of length at most \(2.1\),
\[
                \sum_{j=1}^{m^2} a^2\,\frac1{\pi r^2}\int_{|t|\le r} p(z_j+t)\,dt
                          =\int_{\rm cell}p(x)\rho(x)\,dx .     \tag{D2}
\]
We use the finite-dimensional space of these tests modulo constants, with norm \(\int|\nabla p|\), and the resulting dual norm for functionals vanishing on constants.

### Estimates for the test space

A trigonometric polynomial \(f\) with frequencies of length at most \(B=2.1\) satisfies
\(\|\partial_i f\|_1\le B\|f\|_1\).
This is the triangle-wave derivative bound proved before (P4) of [polygon.md](polygon.md).

Let \(p''\) denote the Hessian with its operator norm. We get
\[
  1.126\int_{\rm cell}\sup_{|t|\le2a}\|p''(x+t)\|\,dx
                 \ \le\ 8\int_{\rm cell}|\nabla p| .           \tag{D3}
\]
Use the sum of the absolute entries. Expand each by the Taylor series, which converges everywhere for the finite Fourier sum. The cost of the translations with \(|t_i|\le 2a\) is at most \(\exp(4Ba)\) in the integrated bound by the iterated derivative estimate. Before translation, the sum of the \(L^1\) norms of the second derivatives is at most \(2B\sum_i\|\partial_i p\|_1\le2\sqrt2 B\int|\nabla p|\). Now \(1.126\cdot2\sqrt2 B\exp(4Ba)<8\).

### Equal masses and starting centers

Make \(m\) horizontal rows. At each height \(ia\), round the cumulative mass below this height to the nearest integer multiple of \(a^2\). Move that row boundary to the height giving exactly this cumulative mass, possible by positivity and continuity of the cumulative integral. Its displacement is at most \(a^2/(2\cdot.874P)\le.0005a\) since \(m>2000\). Thus heights lie in \([.999a,1.001a]\). Divide each row into rectangles of mass \(a^2\) by vertical cuts. The widths are between \(.887a\) and \(1.15a\), from \(.999/1.126>.887\) and \(1/(.999\cdot.874)<1.15\).

For each rectangle \(R_j\) let \(c_j\) be its centroid in the measure \(\rho\,dx\). Its distance to either end in either coordinate is at least the corresponding side length times \(1/2-.126/(4\cdot .874)\). Indeed integrate the deviation of the coordinate from its midpoint against \(\rho-1\), using that the uniform mean absolute deviation is a quarter of the length. Thus all distances to the sides exceed \(.411a\). The radius \(r<.399a\), so keeping centers within \(.008a\) of these starting points suffices for the separation in the statement, including across the periodic boundaries.

Write \(D_j^*\) for the supremum of \(\|p''\|\) on \(R_j\) and within \(.41a\) of \(c_j\), taking the union of the two sets. All these points are within \(2a\) of every point of \(R_j\), since the diameter is at most \(1.53a\). Integrating (D3) on the partition gives
\[
                         \sum_j a^2 D_j^*\le 8\int|\nabla p| .
\]
At \(z=c\), the residual of (D2), meaning left side minus right side, has dual norm at most \(3.1a^2\). In fact Taylor's formula at \(c_j\) cancels constants and linear terms. The mean squared distance to \(c_j\) in the rectangle is at most \((1.15^2+1.001^2)a^2/4<.59a^2\), by comparison to the midpoint. In the disk use \(.16a^2\). The bound follows since \(4(.59+.16)<3.1\).

### Correcting the centers

For \(\max_j|z_j-c_j|\le.008a\), the differential of the residual maps \(v\) to the functional
\[
              p\mapsto\sum_j a^2 v_j\cdot
                        \frac1{\pi r^2}\int_{|t|\le r}\nabla p(z_j+t)\,dt .
\]
Its image of the ball \(\max_j |v_j|\le 1\) contains the dual ball of radius .8. Indeed the largest evaluation of the image at \(p\) is the sum of \(a^2\) times the norms of the averaged gradients. This is at least
\[
        \int\rho|\nabla p|-2a\sum_j a^2 D_j^*
                      \ \ge\ (.874-16a)\int|\nabla p| .
\]
Here the line segment between a point of \(R_j\) and a disk point is in \(R_j\), by the margins above. The evaluation bound gives the claimed inclusion by finite-dimensional convexity. If a point of the dual ball were outside this compact convex image, the direction to it from a closest point in any Euclidean norm would strictly separate it, contradicting the bound at the corresponding test.

If the current residual norm is \(E\), take a step with \(\max_j|v_j|\le1.25E\) canceling the residual to first order. Provided the centers stay in their allowed neighborhoods, Taylor's inequality and (D3) give a new residual of norm at most \(4(1.25E)^2\). Starting at \(c\), each error is thus at most \(.0001\) times the preceding one by \(E\le3.1a^2\). The total movement including the next step stays below
\(1.25\cdot3.1a^2/(1-.0001)<.008a\),
which verifies the provision inductively. In the limit (D2) holds by continuity.

## 2. Preserving the gap (proved)

Take the medium \(V_0\) of the main construction at contrast \(\delta_0\), with mean \(b\). We have
\[
                        \delta_0 |b|/h^2\le2\cdot10^{-8}.
\]
Indeed the polygon polynomial (P3) has mean \(g_N=.30/N\) since no sum from a non-antipodal pair rounds to zero. The minimum nonzero ideal length is at least \(2/N\) by (P6)'s radius formula and the sine bound. If the product is used, its change in mean is at most \(1.3\cdot10^{-8}\) by testing (B3) on the diagonal entry at \(k=0,\ p=v_0\), where \(J(p)<1.3\). In particular \(|b|<.001\) since \(h^2/\delta_0\le\pi^2\delta_0^{1/3}/3.75^{4/3}\).

Apply (D2) to
\[
               \rho=1+(V_0-b)/8,\qquad V=2\mathbf1_{\rm disks}-1 .
\]
Since \(\pi r^2=a^2/2\), exactly half the area is used, and \(F=V-(V_0-b)/8\) has all Fourier coefficients zero on \(|q|\le2.1\). We have \(\|F\|_\infty\le 2\). On any fiber let \(W=J^{-1/2}\) be the weight in [polygon.md](polygon.md) and \(P_*\) the projection onto momenta with \(|p|\le1.05\). The reciprocal convolution by \(F\), written \(\mathcal T_F\), has norm at most \(\|F\|_\infty\) by the cell Fourier transformation, and \(P_*\mathcal T_F P_*=0\). It follows that
\[
       \|W\mathcal T_F W\|
           \le 2\|F\|_\infty\,\|W(I-P_*)\|
           \le 7h\|F\|_\infty ,
\]
since \(2/\sqrt{1.05^2-1}<7\). Multiplication by a bounded periodic function acts fiberwise also in this measurable case. For example approximate by the product of the one-variable kernels used before (P4) on the physical period square, with rescaled periods. These polynomials converge in cell \(L^2\) by Fourier coefficients and preserve the supremum bound. They act by convolution on each fiber and converge strongly there by testing first on finite vectors. They converge strongly in full space by testing first on bounded compactly supported inputs. The uniform bounds permit passage to the limit under fiber integration.

Relative to the weighted matrix for \(V_0\) at contrast \(\delta_0\), the cost of the change to \(V\) at contrast \(\delta\) is therefore at most
\[
       2\cdot10^{-8}+14\delta/h,\qquad
       \delta/h\le (4\cdot1.01/\pi)\,K^{2/3}\delta^{1/3}.
\]
Here \(K\) is taken at \(\ell_0=\log(1/\delta_0)\) in the main theorem, using \(\delta_0=\delta/8\). For \(\ell_0<76\) use \(-.001\le E\le.015\), and for \(\ell_0\ge76\) use \(-.003\le E\le.017\).

* If \(\ell_0<56\) then \(K\le64\). The cost is \(<7\cdot10^{-5}\) by \(\delta\le10^{-20}\), whereas the initial lower norm bound was \(10^{-4}\) by [annulus.md](annulus.md).
* If \(56\le\ell_0<76\), \(K\le70\) and \(\delta\le8e^{-56}\). If \(\ell_0\ge76\), \(K\le234\) and \(\delta\le8e^{-76}\). In both cases the cost is \(<7\cdot10^{-6}\), and the initial lower norm bound was at least \(10^{-5}-10^{-8}\) by (B2)–(B3) of [bounded_product.md](bounded_product.md) or the polygon estimate directly.

Thus the argument at the end of [polygon.md](polygon.md) still applies, now with \(\delta\) in the final scalar comparison. The width is at least \(.01599h^2\) or \(.01999h^2\) respectively. Use the width bounds of the main theorem at \(\delta_0\) and \(\delta_0^{4/3}=\delta^{4/3}/16\) to get (D1) and its improvement.

**Numerical.** [disks.py](scripts/disks.py) tests the derivative and displacement estimates, the moment construction on much coarser examples, the constants and the high-frequency norm bound. It uses Fourier integrals of disks computed by a Bessel function for sampling only. For examples from 225 to 3600 disks the final selected moment errors were below \(10^{-11}\), with disjoint disks. See [output](output/disks.txt). The contrast estimates for the three ranges are also tested in [annulus.py](scripts/annulus.py) with [output](output/annulus.txt).

## 3. Additional range through \(10^{-17}\) (proved)

The bound (D1) also holds for \(10^{-20}<\delta\le 10^{-17}\). Again take \(V_0\) at \(\delta_0=\delta/8\). In this paragraph the square has the same formula for \(P\) but take \(m=\lceil5000P\rceil,\ a=P/m\), so that \(.0001<a\le.0002\). Use the same radius \(a/\sqrt{2\pi}\) and separation bound \(.007a\). In fact apply §1 in the coordinates \(y=10x\), to the density \(1+(V_0(y/10)-b)/8\). Thus in \(x\) coordinates all the differences other than the change of mean occur at frequencies \(>21\) in length. With \(10.5\) in place of \(1.05\), the estimate on the weighted convolution of \(F\) now costs at most \(.4h\), since \(2/\sqrt{10.5^2-1}<.2\) and \(\|F\|_\infty\le2\). For the density assumption on this range, \(|b|\le(.007+.3/N)h^2/\delta_0<.001\) by \(h^2/\delta_0\le\pi^2\delta_0^{1/3}/K^{4/3}\), so the deviation from one is below .126. The weighted estimate holds for either choice \(J=1+|d|\) or \(J=3+|d|\).

In this range only the direct polygon is used. Compare the ordinary operator for the binary medium with \(-\Delta+h^2P_{\rm poly}\), where \(P_{\rm poly}\) is the polynomial (P3) without any added constant shift. Indeed \(V_0-b\) removes the entire constant, so the cost of changing that part of \(P_{\rm poly}\) in the weighted matrix is at most \(g_N=.30/N\). With \(K\le8.5\sqrt{\log(8\cdot10^{20})}<60\) the total cost is bounded by
\[
        2\cdot10^{-8}+.4(4\cdot1.01/\pi)60^{2/3}\delta^{1/3}
                                    <2\cdot10^{-5}.
\]
The weighted lower bound before the change was \(10^{-4}\) by [annulus.md](annulus.md) if \(\delta_0\le10^{-20}\), and \(1/5000\) by [range17.md](range17.md) otherwise. Hence the ordinary spectral hole persists throughout the corresponding energy interval. With \(b_*=1+.007 h^2\) the scalar conversion at \(b_*\) now gives \(w\ge .01599 h^2\) or \(w\ge .00779h^2\), respectively, since for the latter case \(2(.0039-.007\delta)/(b_*(1+\delta))>.00779\). In either case \(w\ge 1.35\cdot10^{-4}\delta_0^{4/3}\), giving (D1). The gap contains \(b_*\). Multiply all lengths by \(\sqrt{\lambda_{\rm mid}}/(2\pi)\) to get wavelengths as before, using \(b_* /(1+\delta)\le\lambda_{\rm mid}\le b_* /(1-\delta)\) on this additional range.

**Numerical.** The extra estimates are included in [range17.py](scripts/range17.py), with [output](output/range17.txt).
