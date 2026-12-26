# A coupled lower bound in the plane

**Proved, computer assisted.** For \(0<\delta\le\exp(-76)\), the construction below gives
\[
          W_2(\delta)\ \ge\ .0127\,
          \frac{\delta^{4/3}}{(\log(1/\delta))^{2/3}} .           \tag{P1}
\]
Thus **every** \(p>4/3\), in particular powers strictly less than 2, works in the power-law lower bound. One may use \(.0127(3e(p-4/3)/2)^{2/3}\) for its constant, by maximizing \(t^{2/3}e^{-(p-4/3)t}\) for \(t>0\). Section 6 gives the larger range \(0<\delta\le e^{-56}\) with coefficient .0098 in (P1). We give a period in §1. The proof does not use any of the seed claims. It uses the spectral conventions in §1.1 of [NOTES.md](NOTES.md), the finite matrix argument in [angle.md](angle.md), and two reproducible integer checks, described there and in [chord_certificate.md](chord_certificate.md).

The construction uses a polygon of momenta. Couplings between nearby vertices and the opposite side are strong, with a slowly decreasing sequence of further couplings. The exact choice gives a matrix whose square is scalar. In angular Fourier coordinates the matrix alternates in sign with just one defect per period, giving a tractable spectral gap. Making the couplings by a *scalar multiplication operator* creates extra couplings. The main work is to prove stability under all of them. The estimates use only coefficient magnitudes on the extra edges, so we can use vertex phases to keep the physical amplitude small.

## 1. Medium, amplitude and period (proved)

Write \(\ell=\log(1/\delta)\). Choose \(N\) the least integer congruent to 1 modulo 4 at least
\[
   N_0=(7.8\sqrt{\ell}/\delta)^{2/3}.
\]
Set \(h=\pi/N,\ L=\log N,\ R=(140 L)^4,\ Q_0=10^3\sqrt R\). Here \(R\) bounds the low energies after division by \(h^2\), and \(Q_0\) will bound the indices to which we apply the chord comparison. We have \(N\le1.00001N_0,\ 53.4\le L\le .71\ell\) and
\[
    R>3\cdot10^{15},\qquad h R<6.4\cdot10^{-8},\qquad
            LR h<3.5\cdot10^{-6},\qquad Q_0<2\cdot10^{-5}R.    \tag{P2}
\]
The bounds for \(L\) follow by inserting \(\ell=76\) in \(\log N_0=\frac23(\ell+\log(7.8\sqrt\ell))\), and using that \(\log(7.8\sqrt\ell)/\ell\) decreases. In (P2) the two middle expressions are \(\pi e^{-L}140^4 L^j\) for \(j=4,5\), decreasing for \(L\ge53.4\). Throughout, the smallness requirements on \(h\) follow from (P2) and \(L\ge53.4\).

Use \(A=.30,\ \kappa=.259,\ r=\sqrt{1+\kappa h^2}\), \(v_j^*=r(\cos(jh),\sin(jh))\), and \(g_l,G\) of [angle.md](angle.md). Round \(v_j^*\), \(0\le j<N\), to the nearest point \(v_j\) of the square reciprocal lattice \(\Gamma=\gamma\mathbb Z^2\), where \(\gamma=10^{-6}h^2\). Set \(v_{j+N}=-v_j\). The rounding error has length at most \(\gamma\). Choose phases \(\eta_j\in\{1,-1,\mathrm i,-\mathrm i\}\) for the first \(N\) vertices and put \(\eta_{j+N}=\overline{\eta_j}\). All indices are modulo \(2N\). Define the trigonometric polynomial
\[
 P(X)=g_N+\sum_{\{j,k\}}
 g_{k-j}\eta_j\eta_k\,\exp\big(i(v_j+v_k)\cdot X\big),             \tag{P3}
\]
where the sum is over **unordered** pairs at odd separation, excluding antipodes. Use \(V(X)=-h^2P(X)/\delta\). Opposite pairs make \(P\) real. We can sum with multiplicities throughout, even if two frequencies coincide.

Here is the amplitude estimate. Take independent uniform choices of the phases on the first \(N\) vertices. Write \(\eta_j=\sigma_j r_j\) there, where \(\sigma_j\) is a uniform sign and \(r_j\) independently takes each of \(1,\mathrm i\) with probability \(1/2\). With \(z_j=\eta_j\exp(i v_j\cdot X)\), one has
\[
               P(X)=\tfrac12 z^*G z-A+g_N.
\]
Indeed \(z_{j+N}=\overline z_j\), so the quadratic form is the sum over ordered pairs with the antipodal terms included. For fixed \(r_j\)'s write \(z=U\sigma\) using the \(N\) independent signs. The entries in column \(j\) at rows \(j,j+N\) are \(r_j e^{\mathrm i v_j\cdot X}\) and its conjugate, with all others zero. Then \(U^*U=2I\) and \(B=\tfrac12\Re U^*G U-g_N I\) is real symmetric with zero diagonal and norm \(\le A+g_N<.301\). This uses \(G_{j,j+N}=0\) and \(G^2=A^2 I\). Thus \(P(X)=\sigma^T B\sigma+g_N\).

We will use two elementary concentration inequalities. For a real symmetric zero-diagonal matrix \(B\) and real \(a\) with \(2|a|\|B\|<1\), we have
\[
  \mathbb E e^{a\sigma^T B\sigma}
     \le \det(I-2aB)^{-1/2}
     \le \exp\left(\frac{a^2\operatorname{tr} B^2}
                                {1-2|a|\|B\|}\right).             \tag{P3a}
\]
Indeed replace one sign at a time by an independent standard real Gaussian. Conditional on the other coordinates the exponent is affine in this coordinate, and \(\cosh t\le e^{t^2/2}\) gives the comparison. At the end diagonalize the quadratic form, using the rotation invariance of the Gaussian density, and integrate in each coordinate to get the determinant. Expand its logarithm, using \(\operatorname{tr} B=0\) and \(\big|\operatorname{tr} B^n\big|\le\|B\|^{n-2}\operatorname{tr} B^2\) for \(n\ge2\), to obtain the last bound.

For a real function of independent variables, if changing just variable \(j\) changes the value by at most \(d_j\), then the probability of exceeding the mean by \(v>0\) is at most
\(\exp(-2v^2/\sum_j d_j^2)\).
To see this, reveal the variables successively and take differences of conditional means. Given the previous variables, each difference is centered and has range of length at most \(d_j\) by averaging over the remaining variables. Its conditional log moment generating function at \(a\) is at most \(a^2d_j^2/8\), since the second derivative is the variance under exponential tilting, bounded by \(d_j^2/4\) by comparison with the midpoint. Iterate and optimize exponential Markov.

We improve the trace bound by using the \(r_j\)'s. Pair opposite terms of (P3) and use \(j=0,\ldots,N-1\) and odd \(l\) with \(1\le l<N\). The term is
\[
  2g_l \sigma_j\sigma_{(j+l)\bmod N} c_{j,l},\qquad
  c_{j,l}=\Re\big(r_j r_{j+l}
                          e^{\mathrm i(v_j+v_{j+l})\cdot X}\big),
\]
where \(r_{j+N}=\overline{r_j}\). Every unordered pair of different sign indices occurs exactly once, as precisely one of the two forward separations modulo \(N\) is odd. Therefore
\[
 \operatorname{tr}B^2=2\sum_{j,l}g_l^2 c_{j,l}^2,\qquad
 \mathbb E_r\operatorname{tr}B^2=
               N\sum_l g_l^2=N(A^2-g_N^2)/2\le .045N .
\]
We used \(\mathbb E_r c_{j,l}^2=1/2\) at every point, and the diagonal entries of \(G^2\) to sum over \(l\). Changing one \(r_j\) costs at most \(4\sum_l g_l^2\le.18\), since each lag has two incident terms. Thus the failure probability for the upper bound \(.04505N\) at a fixed point is at most \(\exp(-2\cdot.00005^2 N/.18^2)<e^{-14L}\) by \(L\ge53.4\). Use a uniform square mesh with \(\lceil 2\pi N^3/\gamma\rceil\) intervals on each side of the cell, giving at most \(N^{12}\) points. Since \(|v_j+v_{j+l}|\le3\), the gradient of the trace has norm at most \(12\sum_{j,l} g_l^2<N\). Thus by the union bound and interpolation there is a phase choice \(r\) with
\(\sup_X\operatorname{tr} B^2\le .0451 N\).

Condition on such a choice and take \(|a|=.916\sqrt{L/N}/(2\cdot .0452)\), so \(2|a|\|B\|<.0001\) since \(L\ge53.4\). In (P3a) the exponent is now at most \(.0452a^2N\). Exponential Markov for the two signs gives
\[
   \Pr\big(|P(X)-g_N|\ge.916\sqrt{NL}\big)
                          \le2\exp(-.916^2 L/(4\cdot.0452)).
\]
To interpolate between samples we use \(\|\nabla P\|_\infty\le3\|P\|_\infty\), since all frequencies have length \(\le3\). Here are details that apply also in \(L^1\) for each directional derivative. For \(-B\le u\le B\),
\[
      u=\frac{8B}{\pi^2}\sum_{k\ge0}
         \frac{(-1)^k}{(2k+1)^2}
              \sin\big((2k+1)\pi u/(2B)\big).
\]
This follows by reflecting \(u\mapsto u\) about \(B\) to obtain a continuous odd triangle wave of period \(4B\), computing the Fourier coefficients by integration, and using absolute convergence and uniqueness. For uniqueness, convolve with the kernels
\(\big|\sum_{j=0}^{n-1}\exp(2\pi i j u/(4B))\big|^2/n\)
in normalized measure, of mass 1 and tending uniformly to zero off any neighborhood of the origin by geometric summation. The absolute sine coefficients sum to \(B\) by evaluation at \(u=B\). Multiplication by \(\mathrm i\) times a sine on the frequency side gives half a difference of two translations. Apply the formula with \(u\) the frequency projected on a unit direction to get the derivative bound for \(B=3\).

Use a uniform mesh on the square of side \(2\pi/\gamma\) with \(\lceil100/\gamma\rceil\) intervals per side. There are at most \((10^8/\pi^2+1)^2N^4\le N^{4.61}\) points. A union bound gives a sign choice meeting the mesh bound since \(.916^2/(4\cdot.0452)>4.64\). A maximum of \(|P|\), if positive, is attained with zero gradient. Take the nearest mesh point at distance at most \(\sqrt2\pi/100\) and apply the derivative estimate twice to bound the second directional derivative by \(9\|P\|_\infty\). Taylor's inequality gives
\[
  \begin{split}
      \|P\|_\infty &\le
      (.916\sqrt{NL}+g_N)/(1-9\pi^2/100^2)
                      \le.926\sqrt{NL},\\
      h^2\|P\|_\infty&\le.926\pi^2\sqrt{.71\ell}/N^{3/2}\le\delta .
  \end{split}    \tag{P4}
\]
For definiteness take the first phase list in lexicographic order (using the displayed order of the four phases) satisfying the finite mesh bound. The spectral estimate to follow is independent of this choice.

The period is a square of side \(2\pi/\gamma\) in coordinates where the gap contains 1. Its side measured in the requested wavelengths equals
\[
   \frac{\sqrt{\lambda_{\rm mid}}}{\gamma}
   \in\left[\frac{10^6}{h^2\sqrt{1+\delta}},
            \frac{10^6}{h^2\sqrt{1-\delta}}\right]
\]
by [NOTES.md](NOTES.md) §1.1. The period need not be primitive. This is a genuinely coupled medium. For example, before rounding the \(2N\) shortest-separation pairs (separation 1 in index) have sums of radius \(2r\cos(h/2)\) spaced by angle \(h\). The gap in radius to separation 3 exceeds \(h^2\) by \(4r\sin h\sin(h/2)>h^2\). These frequencies consequently stay distinct after rounding, with more than two distinct lines of directions and nonzero coefficients. They cannot be supported on two perpendicular lines.

## 2. Weighted Fourier estimates (proved)

We will exclude all real energies \(1+h^2 E\) with \(-.003\le E\le.017\) for \(-\Delta+h^2P\). Fourier transformation splits the problem into translates \(\mathcal P=k+\Gamma\) of the reciprocal lattice. This is just grouping Fourier space by \(k\) in a fundamental square and using Fubini on the squared norms. With the scale factor \(h^2\) removed the fiber has diagonal \(d(p)-E\), where
\[
 d(p)=\frac{|p|^2-1}{h^2},\qquad J(p)=1+|d(p)|.
\]
Its other part \(U\) acts by (P3), with \(\exp(iq\cdot X)\) acting by \(f(p)\mapsto f(p-q)\). Write
\[
          \mathcal A=J^{-1/2}(d-E+U)J^{-1/2}.
\]
Letters for scalar functions on momenta also denote the corresponding diagonal matrices.

We give a row estimate which includes the nonresonant interactions. For **any** momentum \(p\) and \(T\ge1\), the sum of absolute coefficients in (P3) over terms with \(|d(p-q)|\le T\) is at most
\[
                           2 L\sqrt T.                       \tag{P5}
\]
For odd separation \(1\le l<N\) there are \(2N\) pairs, with ideal lengths \(r_l=2r\cos(lh/2)\) and equally spaced directions. Each coefficient is at most \(A/l\) in modulus, by \(\sin(lh/2)\ge l/N\). Use \(\sum_{l<N,\ l\ {\rm odd}}1/l\le1+L/2\) by integral comparison. For the full list we can use the sharper bound
\[
 |g_l|\le \frac{.191}{l}\big(1+.7(l/N)^2\big)
\]
by \(\sin t\ge t(1-t^2/6)\) on the interval \([0,\pi/2]\) and \(\pi^2/(24-\pi^2)<.7\). Thus if \(Th^2\ge .25\), summing the full list gives at most
\(2N\cdot .191(1+L/2+.175)+g_N\le .2 N L\le 2 L\sqrt T\),
since the sum of the odd \(l<N\) is at most \(N^2/4\).
Otherwise a contributing pair requires \(|p|\le4\), and we may replace the shift by its ideal value with \(\big||p-q^*|^2-1\big|\le 1.001Th^2\). For fixed \(l\) the number of directions is at most
\[
            \min(2N,\ 2+4.5\sqrt{T/(|p|r_l)})                  \tag{P6}
\]
with the trivial count at zero. Indeed the cosine lies in an interval of length \(1.001Th^2/(|p|r_l)\). On a monotone half-circle the difference of cosines at angular distance \(a\) is at least \(2\sin^2(a/2)\ge 2a^2/\pi^2\), giving (P6) since \(\pi\sqrt{2\cdot1.001}<4.5\).

If \(|p|\ge1/2\), split the odd sum at \(N/2\). Use \(r_l\ge\sqrt2\) below the split and \(r_l\ge 2(N-l)/N\) above, in the latter sum allowing all indices. This gives
\[
       \sum_{l<N,\ l\ {\rm odd}}\frac{1}{l\sqrt{r_l}}
                  \le 2^{-1/4}(1+L/2)+2\le .48L ,
\]
since \(\sum_{1\le n\le N/2}n^{-1/2}\le2\sqrt{N/2}\). Thus the total is at most
\(g_N+2A(1+L/2)+4.5 A\sqrt{2T}\cdot .48L\le 2 L\sqrt T\).

If \(|p|<1/2\), contributing lengths are in \([.24,1.63]\), since \(\sqrt{1-1.001/4}>.74\) and \(\sqrt{1+1.001/4}<1.13\). They are also within \(|p|+1.001Th^2\) of 1. Here \(l\ge N/3\), the magnitude of the length derivative is \(\ge h/2\), and there are at most \(1+4N(|p|+Th^2)\) indices. Multiply by \(1/N\) for the coefficient bound. For the 1 and \(4NTh^2\) terms use the \(2N\) count in (P6), and for \(4N|p|\) use the square-root count. The result is at most
\(g_N+2+8NTh^2+4+18\sqrt{.5T/.24}\le50\sqrt T\),
which also gives (P5).

By integrating (P5), for \(S\ge1\) we have
\[
 \sum_{J(p-q)\ge S}\frac{|\text{coefficient of }q|}{J(p-q)}
    \le\int_S^\infty 2L\sqrt T\,\frac{dT}{T^2}
    =4L/\sqrt S .                                           \tag{P7}
\]
We may keep multiplicities in this sum. To get a useful threshold, we refine it for rows near the unit circle.

### 2.1 Near the unit circle

If \(.99\le|p|\le1.01\), then for \(T\ge0,\ Th^2\le10^{-4}\) the absolute sum in (P5) is at most
\[
                           L(.21+.23\sqrt T).                 \tag{P7a}
\]
In (P6) we can use \(T+.00002\) in place of \(1.001T\) in the cosine interval length, by the rounding bound. For \(l\le N/2\) the length is then \(<10^{-4}\). The corresponding interval of angles on either monotone half-circle has length \(a<.03\) by the same cosine inequality, so \(2\sin^2(a/2)\ge .499 a^2\). Consequently the count at \(l\) is at most
\[
   2+\sqrt{(T+.00002)/r_l}
              \begin{cases}2.85,&l\le N/2,\\4.6,&l>N/2,\end{cases}
\]
using the original cosine inequality for the second line. The constant part and \(g_N\) cost \(\le .2L\) by the same sum as for the full list above. For the other part we have
\[
 \begin{split}
  \sum_{l\le N/2,\ l\ {\rm odd}}\frac{|g_l|}{\sqrt{r_l}}
     &\le \frac{.191}{\sqrt2}\left(1+L/2+3/16\right),\\
  \sum_{N/2<l<N,\ l\ {\rm odd}}\frac{|g_l|}{\sqrt{r_l}}
     &\le .22 .
 \end{split}
\]
For the first line write \(v=(l/N)^2\le1/4\). Then
\((\cos(lh/2))^{-1/2}\le (1-1.24v)^{-1/2}\le1+1.5v\)
by convexity and the endpoint values. Use \((1+.7v)(1+1.5v)\le1+3v\) and the sum of the odd \(l\)'s here, \(<N^2/16\) since \(N\equiv1\bmod4\). For the second line, \(|g_l|\le.43/N\). Writing \(N-l=2k\) gives \(r_l\ge4k/N\) and \(\sum_{k\le N/4}k^{-1/2}\le\sqrt N\). Thus the coefficient of \(\sqrt{T+.00002}\) is \(\le.23L\) by \(L\ge53.4\). This proves (P7a).

In the integral in (P7) use (P7a) at \(T-1\) up to \(T=10^{-4}/h^2\), and (P5) thereafter. At \(S=1\) the sum is bounded by
\(L(.21+.23\pi/2+400h)\le.58 L\),
using \(\int_1^\infty\sqrt{T-1}\,dT/T^2=\pi/2\) by \(T=1+t^2\). For \(1\le S\le R+1\) it is at most
\[
 L(.21/S+.46/\sqrt S+400h)\le .68L/\sqrt S,
\]
and we can use \(.47L/\sqrt S\) for \(10^4\le S\le R+1\), by (P2).

### 2.2 High input norm

Let \(C=J^{-1/2} U J^{-1/2}\), and let \(F_R\) denote the projection onto \(|d|>R\). We claim
\[
                         \|C F_R\|\le .004.                 \tag{P8}
\]
Indeed put \(a(p)=J(p)^{-1/2}\). With entries replaced by their moduli, \(C\mathbf1_{\{J\ge S\}}\) maps \(a\) pointwise to at most \((4L/\sqrt S)a\) by (P7), and its transpose maps \(a\) to at most \(4L a\), by (P7) at 1 and symmetry. For a nonnegative matrix \(T\) with \(Ta\le b a,\ T^*a\le c a\), Cauchy–Schwarz gives
\(\sum_i|(Tz)_i|^2\le b\sum_{i,j}a_i T_{ij}|z_j|^2/a_j\le bc\|z\|^2\),
first for finite vectors. This gives norm at most \(4L/S^{1/4}\) here. If either input or output is outside the annulus of §2.1, we can apply this with \(S=.01/h^2\) on that side, costing at most \(4L\sqrt{10h}<10^{-7}\) in norm for each of the two restrictions.

Inside the annulus use §2.1 for both sums. With \(J\ge R\) on input the norm costs at most
\(\sqrt{.47\cdot.58}\,L/R^{1/4}\le .525/140\).
This proves (P8). For later use, on the annulus and with \(J\ge t\) on input, \(0<t\le R+1\), the bound is \(.64L/t^{1/4}\) by \(\sqrt{.68\cdot.58}<.64\), using the bound at 1 for \(t<1\). All norm estimates apply to absolute values with multiplicities and to any Hermitian selection obeying the same row bounds.

## 3. Offset labels and geometry (proved)

Call a physical momentum low when \(|d(p)|\le R\). Use the following lifted set of labels
\[
 \mathcal L=\{(\xi,j):\xi\in k+\Gamma,\quad |\xi|\le X_*h,\quad
                    j\in\mathbb Z/(2N)\},\qquad X_*=.500001 .
\]
It is finite. Associate \(p=v_j+\xi\) to a label, write \(x=|\xi|/h\), and use \(d(p),J(p)\) on the labels. With \(D\) the **ideal** diagonal of [angle.md](angle.md),
\[
                |D_{aa}-d(p)|\le 4\cdot10^{-6}                \tag{P9}
\]
on every label \(a\) by the rounding bound. There is no restriction to low energies in the definition of \(\mathcal L\).

Each low \(p\) has a label with \(x\le .5000005\), by taking the nearest ideal direction, since \(\big||p|-r\big|\le(R+1)h^2\). There are at most two labels of \(p\). In fact, for any such label, in axes centered on the direction \(e_j=v_j^*/r\), the angle \(\theta\) of \(p\) has \(|\theta|\le .50001 h\). This follows from \(|p-v_j^*|\le X_* h+\gamma\), the sine bound from the perpendicular component, and \(|p|\ge1-Rh^2\). Thus three directions cannot qualify.

Fix a row \((\xi,j)\). If a pair in (P3) has endpoint \(j\), write its other endpoint as \(k'\). Then
\[
          p-v_j-v_{k'}=v_{k'+N}+\xi .
\]
These terms, together with the constant, give **exactly** the phase conjugate of \(G\) of [angle.md](angle.md) acting at fixed \(\xi\). In particular they retain the entire \(2N\)-dimensional angular matrix. Denote this direct sum of interactions by \(\mathcal G\).

For any other term write the two endpoints as \(j+i,j+l\), with representatives \(i,l\in(-N,N]\setminus\{0\}\) of opposite parity. Put \(q=v_{j+i}+v_{j+l}\), \(p'=p-q\). We now assume that \(p,p'\) are low. There are two possibilities.

* Both \(|i|,|l|\le 1000R\).
* The shorter index separation \(m\) of the endpoints satisfies \(N-m\le600R\) and \(\min(|i|,|l|)\le600R\). For this alternative, all the terms in the fixed row cost at most \(1.3 LR h\) in absolute sum.

To prove it use the ideal shift \(q^*\). Write \(\beta=(i-l)h/2,\ \alpha=(i+l)h/2\). Then
\[
 |p-q^*|^2-|p|^2
   =4r\cos\beta\big[r\cos\beta-|p|\cos(\alpha-\theta)\big].
\]
The left side has magnitude \(\le (2R+1)h^2\). Replace \(|p|\) in the bracket by \(r\) at cost \((R+1)h^2\) there. The cosine difference now has magnitude
\(2|\sin((ih-\theta)/2)\sin((lh-\theta)/2)|\).
The first sine has modulus at least \(.49 |i|h/\pi\), using circular distance, and likewise for the second. Consequently
\[
                         |\cos\beta|\,|il|\le200R.
\]
When \(|\cos\beta|\ge1/4\) we have \(|il|\le800R\), so both indices are at most \(800R\) in modulus. Otherwise \(m>2N/3\), so the larger index modulus is at least \(N/3\). Use \(|\cos\beta|\ge(N-m)/N\) and \(N-m\ge1\). In fact \((N-m)\min(|i|,|l|)\le600R\), giving the second possibility. We sharpen the estimates in both alternatives. Write \(S=\max(J(p),J(p'))\le R+1\). The left side of the ideal identity has modulus at most \(2.001 S h^2\) by the shift rounding, and
\(\big||p|-r\big|\le.501 S h^2\)
by division by \(|p|+r\). In particular
\[
 8r^2|\cos\beta|\,
      |\sin((ih-\theta)/2)\sin((lh-\theta)/2)|
       \le (2.001+4.01\cdot .501|\cos\beta|)S h^2 .
\]
In the first alternative \(|\cos\beta|\ge.999\), and each sine has modulus at least \(.249\) times the absolute index times \(h\), since \(|\theta|\le .50001h\) and \(1000Rh<7\cdot10^{-5}\). Thus \(|il|\le10 S\).

In the second alternative write \(n=\min(|i|,|l|)\). The other modulus is at least \(N-1200R\), so the two sine bounds are now \(.249 n h\) and \(.999\). Also
\(.499(N-m)h\le|\cos\beta|\le300 R h\).
These give \((N-m)n\le 2.1 S\le3R\). At fixed \(n\) there are at most \(4\lfloor3R/n\rfloor\) choices of unordered pair (choose the sign of the small index and a displacement from its antipode). This gives at most \(12R(1+\log(3R))\le 12LR\) choices. Each has \(|g_m|\le A/m\le .1h\). This proves the row estimate.

For the first alternative assign the destination label
\[
       j'=j+N+i+l,\qquad
       \xi'=\xi+v_j+v_{j+i+l}-v_{j+i}-v_{j+l}.                  \tag{P10}
\]
Then \(p'=v_{j'}+\xi'\). We will use (P10) on the whole first alternative, but retain only those pairs with
\[
                           |i|,|l|\le Q_0
\]
in the chord comparison. Define \(B\) by including the edge with its coefficient from (P3) if the indices obey this additional bound and \((\xi',j')\in\mathcal L\). This definition requires both physical momenta low, \(i,l\ne0\), and the first alternative. There are no other terms in \(B\). In reverse the indices are \(-l,-i\), and the two physical frequencies are opposite, so \(B=B^*\). There is at most one entry per physical term in each row. In particular (P5) applies to \(B\).

### 3.1 Displacement and energy comparison

On the first alternative (P10) gives
\[
 \begin{split}
        |\xi'-\xi|&\le11 S h^2,\\
        \big||\xi'|^2/h^2-x^2\big|
                &\le 11 S^2 h^2+5\cdot10^{-6}h.              \tag{P11}
 \end{split}
\]
To see this, use complex coordinates with \(e_j=1\), write \(\xi/h=u\), \(a=\Im u\), and put \(t=i+l\). Here \(|t|\le1+|il|\le11 S\) and \(|\Re u|\le Sh\) by (P9) and \(D_{jj}=\kappa+x^2+(2r/h)\Re u\). With \(\mathrm i\) the imaginary unit, the ideal change of offset divided by \(h\) is
\[
 z_0=\frac r h(1-\exp(\mathrm i i h))(1-\exp(\mathrm i l h))
       =-\frac{4r}h\sin(ih/2)\sin(lh/2)\exp(\mathrm i th/2).
\]
For \(z=(\xi'-\xi)/h\) we have \(|z-z_0|\le 4\gamma/h\) from rounding. Since \(|z_0|\le r|il|h\), we obtain \(|z|\le11Sh\). For the second estimate put \(u'=u+z,\ \Delta=|u'|^2-|u|^2,\ \omega=th/2,\ e=(\cos\omega,\sin\omega)\) in the same coordinates. The two ideal energies at these offsets, denoted by \(D,D'\) just here, satisfy
\[
  \frac h{2r}(D-D'+\Delta)
          = \cos\omega\, e\cdot(u+u')+\sin\omega\,e^\perp\cdot z .
\]
This follows by expanding \(e_j\cdot u+e_{j+t}\cdot u'\). By (P9), which applies unchanged through \(|u'|\le.51\), we have \(|D-D'|\le2 S\). Since \(z_0\) is parallel to \(e\), \(|e^\perp\cdot z|\le4\gamma/h\). Use \(\Delta=z\cdot(u+u')\), \(|u+u'|\le1.001\), and \(\cos\omega\ge.999\) to bound
\[
 |\Delta|\le \frac{10 r S h}{.999}
                \left(\frac h{2r}(2S+|\Delta|)+4\gamma/h\right)
                    +4.004\gamma/h .
\]
Absorb the term containing \(|\Delta|\) by (P2) to obtain (P11).

Every **included** edge satisfies (A4) for the ideal energies with \(x'=|a|\in[x-Sh,x]\) in place of \(x\), after possibly reflecting both indices at once in any row. For the proof, use now \(|i|,|l|\le Q_0,\ |t|\le 2Q_0\). The real projection in direction \(e_{j+t}\) satisfies
\[
  |e_{j+t}\cdot z_0+r i l h|
    \le r |il| h\left(\frac{(i^2+l^2)h^2}{24}
                                 +\frac{t^2 h^2}8\right)
                    \le 6R Q_0^2 h^3
\]
by the sine and cosine remainders and \(|il|\le10(R+1)\). The two ideal energies have sum
\[
 2\kappa+|u|^2+|u+z|^2+
 \frac{2r}{h}\left[(e_j-e_{j+t})\cdot u-e_{j+t}\cdot z\right].
\]
We have
\[
 \left|\frac{2r}h(e_j-e_{j+t})\cdot u+2t a\right|
 \le \frac{2r}{h}\left(\tfrac12 t^2 h^2\cdot Sh+
               \tfrac16 |t|^3 h^3|a|\right)+2|t a|h^2
 \le 7R Q_0^2 h^2,
\]
using \(|r-1|\le h^2\). The change from \(|u|^2+|u+z|^2\) to \(2a^2\) costs at most \(222 S^2 h^2+5\cdot10^{-6}h\) by (P11). Therefore the displayed energy sum differs from \(2\kappa+2(a-i)(a-l)\) by at most
\[
     8.01\cdot10^{-6}+40 R Q_0^2 h^2 <10^{-5}.
\]
The first term includes \(8r\gamma/h^2\) and \(5\cdot10^{-6}h\), the second absorbs also \(2|il|(r^2-1)\), and \(R Q_0^2h^2=10^6(Rh)^2\). This proves the energy comparison with \(x'\), reflecting both indices when \(a<0\). The reflection preserves distinct pairs. For the coefficient use
\[
 |g_{l-i}|\le \frac{2A}{\pi |l-i|}
       \left(1-\frac{(l-i)^2 h^2}{24}\right)^{-1}
        \le \frac{.191}{|l-i|}.
\]
This proves the row description, including its multiplicity condition.

## 4. Stability on the lifted space (proved)

On \(\mathcal L\) set
\[
       \widetilde{\mathcal A}
       =J^{-1/2}(d-E+\mathcal G+B)J^{-1/2}.
\]
We claim for all vectors \(z\) there
\[
                \|\widetilde{\mathcal A} z\|\ge3.9\cdot10^{-5}\|z\|.
                                                               \tag{P12}
\]
First compress to offsets with \(x\) in an intersection of a plus and a minus interval of the chord certificate, shortening each interval by increasing the **square** of its left endpoint by \(10^{-10}\) unless that endpoint is zero. This keeps \(x'\) of §3 in both original intervals since \(0\le x^2-(x')^2=(\Re u)^2\le(R+1)^2 h^2<10^{-10}\) in the coordinates of (P11). All \(2N\) labels of each such offset are retained. Hence (A6) of [angle.md](angle.md) applies to the ideal diagonal plus the interactions of the compression. Dropping edges to other offsets is permitted in (A4). The weighted lower bound for this compression with actual diagonal and weights is at least \(4\cdot10^{-5}\). Indeed at \(-.003\le E\le.017\) first use (A6) with weights \(J_*=1+|D|\). Changing the two outside weights to \(J\) costs a factor no worse than \(1-4\cdot10^{-6}\) by (P9), since each diagonal factor \((J_*/J)^{1/2}\) has minimum at least \((1-4\cdot10^{-6})^{1/2}\). Changing \(D\) to \(d\) in the middle costs at most another \(4\cdot10^{-6}\) in norm.

To pass from compressions to the full set, work in the variable \(x^2\). For each sign the chord certificate gives a covering with overlaps of length at least \(1.05\cdot10^{-7}\) in this variable. After shortening there is still \(>10^{-7}\) of overlap and no triple intersection. On \([0,X_*^2]\) use a partition into squares of cutoffs, one per shortened interval. In the part covered by just one interval its cutoff is 1. On each overlap the successive cutoffs are \(\cos\theta,\sin\theta\), with \(\theta\) going linearly from 0 to \(\pi/2\). All other cutoffs are zero. For each sign the cutoff vector has norm one and derivative of Euclidean length at most \(\pi/(2\cdot10^{-7})\) on each smooth piece. Take the tensor product of the two vectors, writing its entries as \(\chi_\alpha\). Its derivative has squared norm equal to the sum of the two squared derivative norms, since each derivative is perpendicular to its unit vector. This gives a Lipschitz bound of \(2.25\cdot10^7\) in \(x^2\) for the combined unit vector.

Here is a useful weighted estimate, also for §5. Let \(C\) be the symmetric matrix of weighted absolute coefficients in the low-to-low interactions, either for the physical matrix or the part \(J^{-1/2}B J^{-1/2}\) on the lift. Take absolute values before combining coincident entries. Multiplying each entry by the bound on the second line of (P11), using \(S=\max(J,J')\) for that entry, gives a matrix of norm at most
\[
       e_0=11(R+1)^2 h^2\cdot.011+5\cdot10^{-6}h\cdot4L
                                             <6\cdot10^{-16}.
\]
Indeed (P7)–(P8) hold in both cases by the row bound and symmetry. Thus \(\|C\|\le4L\), and for right multiplication by \((J/(R+1))^2\), on these low coordinates,
\[
 \|C(J/(R+1))^2\|
  \le\int_0^1 2u\,\|C\mathbf1_{\{J\ge u(R+1)\}}\|\,du
                   \le (.64/140)\cdot 8/7
\]
by §2.2 on the annulus. Use the transpose bound too since \(S^2\le J^2+(J')^2\), giving at most \(.011\) in total by entrywise domination. Now use (P2).

Multiplication by the vector \((\chi_\alpha)\) is isometric into a direct sum of copies of the lifted space. The cutoffs commute with the entire fixed-offset part of \(\widetilde{\mathcal A}\). The vector of commutators satisfies
\[
        \left(\sum_\alpha\|[\widetilde{\mathcal A},\chi_\alpha]z\|^2
         \right)^{1/2}\le2.25\cdot10^7 e_0\|z\|.
\]
In fact its norm in the cutoff index at each output row is bounded pointwise by applying the weighted absolute matrix just estimated to \(|z|\), times \(2.25\cdot10^7\), using the triangle inequality and (P11).
Apply the local lower bound to each \(\chi_\alpha z\), dropping the output projection to enlarge the norm. The triangle inequality in the direct sum gives
\[
  4\cdot10^{-5}\|z\|\le
       \left(\sum_\alpha\|\widetilde{\mathcal A}\chi_\alpha z\|^2\right)^{1/2}
           \le \|\widetilde{\mathcal A}z\|+2.25\cdot10^7 e_0\|z\|.
\]
This proves (P12) by (P2).

## 5. Returning to the full plane (proved)

Let \(\mathcal A_R\) denote the compression of \(\mathcal A\) to low momenta. For a vector \(f\) on them define an embedding
\[
 (\mathcal E f)(\xi,j)=w(|\xi|/h) f(v_j+\xi)
\]
with \(f=0\) outside the low set. Here \(w=1\) through .5000005, then decreases linearly to 0 at \(X_*\) and stays zero. Section 3 gives
\[
                    \|f\|\le\|\mathcal E f\|\le\sqrt 2\|f\|.     \tag{P13}
\]
No normalization of the possibly repeated entries is required. The key estimate is
\[
 \|\widetilde{\mathcal A}\mathcal E-\mathcal E\mathcal A_R\|
       < 10^{-6}.                        \tag{P14}
\]

For output labels with physical \(|d|>R\), only \(\mathcal G\) can contribute. Its norm \(A\), (P13), and the output weight bound the error by \(A\sqrt2/\sqrt R\). On low output labels the diagonals and all terms with a shared endpoint intertwine exactly, including their weights, because the offset stays fixed. When the other endpoint momentum is high, its input is zero in both expressions. For a low-to-low term as in (P10) with \(|i|,|l|\le Q_0\) the error multiplier besides the physical coefficient and weights is
\[
                       w(|\xi'|/h)-w(|\xi|/h).
\]
This holds even for a destination outside the lifted set, because the first term is then zero. Since \(w\) is \(4\cdot10^6\)-Lipschitz as a function of \(x^2\), these contributions together have norm at most \(4\cdot10^6\sqrt2\,e_0\) by (P11). Here we used entrywise domination by the weighted physical matrix in §4, repeating each low physical row at most twice by the label count.

For terms of the second alternative in §3, we have \(N-m\le 3R\) and the absolute sum per row is at most \(1.3 LR h\). Their absolute column sums are at most \(3 LR h\). Indeed fix any one label of the low input and apply §3 on the reversed shifts. If there is a shared endpoint in reverse, there are at most \(2(3R+1)\) such shifts with coefficient at most \(.1 h\). Otherwise one has the same second alternative as the first would force \(m\le2000R\). Repeat each physical output at most twice as above. For the row sum after weighting use \(n(N-m)\le3 S\) as well as \(n(N-m)\le3R\). Put \(z=N-m\). Including the weights, each coefficient costs at most \(.1 h/\sqrt S\le.18h/\sqrt{nz}\). Thus the weighted row sum is at most
\[
   4\cdot.18 h\sum_{n\le 3R}\frac1{\sqrt n}
                  \sum_{z\le3R/n}\frac1{\sqrt z}
                        \le 2.5 L\sqrt R h .
\]
Combining with the unweighted column estimate gives a norm bound
\(\sqrt{2.5 L\sqrt R h\cdot 3LRh}<10^{-8}\)
by Cauchy–Schwarz and (P2).

### 5.1 The omitted large indices of the first alternative

Here is the estimate for the remaining errors, where one index in (P10) exceeds \(Q_0\) in modulus. These terms are treated without a Taylor estimate for the sum of energies. By \(|il|\le10(R+1)\) we can order the indices with
\[
         1\le n=|i|\le 11R/Q_0,\qquad Q_0<|l|\le1000R .
\]
Hence \(n/|l|\le11\cdot10^{-6}\) and \(|g_{l-i}|\le.2/|l|\) by the sine bound in §3.1, applicable since \(|i-l|h<.001\). Use also auxiliary labels with offset length up to \(.51h\), since (P11) puts the destination label within that radius. For any such label and this range of indices we claim
\[
 \begin{split}
        |d(p')+d(p)|&\ge.8 n |l|,\\
       \sum_{l:Q_0<|l|\le 1000R} J(p')^{-1}
                       &\le 1+3L/n
                 \qquad(\text{at fixed }p,j,i).                \tag{P15}
 \end{split}
\]
We can take all these \(l\)'s even without the low-energy restriction on \(p'\). In fact for the ideal shifts set
\(b(t)=d(p-v_{j+i}^*-r e_{j+t})\)
where \(e_{j+t}\) denotes the unit vector at angle \((j+t)h\). For \(|t|\le1000R\),
\[
      b'(t)=-\frac{2r}h\, e_{j+t}^{\perp}\cdot(p-v_{j+i}^*),
       \qquad |b'(t)|\ge .9 n .
\]
Here \(\perp\) means rotation by \(\pi/2\). The contribution to the dot product of \(v_j^*-v_{j+i}^*\) has modulus at least \(.999 n h\) by integrating the cosine on the short arc. The other part has modulus \(\le .511h\) by the label assumption. Moreover \(|b(0)+d(p)|\le4n\). Indeed with \(\xi_0=p-v_j^*\), the two momenta at 0 are \(v_j^*+\xi_0,-v_{j+i}^*+\xi_0\), so this sum has modulus at most \(2\kappa+2(.511)^2+2r n\cdot.511\). Rounding the shifts in \(b(l)\) costs less than \(.00002\) in energy, since both shift errors are \(\le\gamma\) and the resulting momenta have lengths at most 4. This proves the first bound in (P15). The values \(d(p')\) for different \(l\)'s are separated by at least \(.85 n\). Ordered by increasing modulus, the entry at position \(j_0+1\) has modulus at least \(.85 n j_0/2\). Use \(1+\log(2001R)\le L\) from (P2) to get the sum bound.

For a fixed auxiliary or original output label, the sum of absolute coefficients divided by \(J(p')\) over these terms is consequently at most
\[
       \frac{.4}{Q_0}\sum_{1\le n\le 11R/Q_0}(1+3L/n)
                 \le .2(22 R/Q_0^2+6L^2/Q_0)<4.6\cdot10^{-6}.
\]
For \(J(p')\ge J(p)\), since \(J(p')\ge.4n|l|\), the same sum is at most
\[
               4 L/Q_0 <4\cdot10^{-9},
\]
using \(\sum_{l>Q_0} l^{-2}\le2/Q_0\) for positive indices and summing over both signs of both indices. Both numerical estimates follow by \(Q_0=10^3(140L)^2\).

For the reverse sums, start at a physical low input \(p'\), with the destination label of (P10) as auxiliary label there. At most two auxiliary labels are possible, by the angle calculation in §3 with \(.51\) in place of \(X_*\) and \(.52h\) in place of \(.50001h\). The reversed pair has increments \(-l,-i\) and recovers the original row and term uniquely. Thus both estimates hold for reverse sums, with \(J(p)\) in the denominator, at cost of a factor two. Now split the matrix into \(J(p')\ge J(p)\) and its complement. Applying the weighted Cauchy–Schwarz estimate of (P8) with \(J^{-1/2}\) on both label and physical spaces, the smaller sum bound applies on one side and the unrestricted bound on the other. The total weighted operator norm for the omitted large indices is therefore at most
\[
                2\sqrt{2\cdot 4.6\cdot10^{-6}\cdot4\cdot10^{-9}}
                        <4\cdot10^{-7}.
\]
The embedding factor \(w\) only decreases the absolute entries. Adding all errors gives
\(R^{-1/2}+4\cdot10^6\sqrt2\, e_0+10^{-8}+4\cdot10^{-7}<10^{-6}\)
as claimed in (P14).

### 5.2 High energies and the gap

By (P12)–(P14) we obtain
\[
                     \|\mathcal A_R f\|\ge2.65\cdot10^{-5}\|f\|.
\]
On the complement of the low set, the diagonal \((d-E)/J\) has modulus \(\ge.999\). Write
\[
               \mathcal A=\begin{pmatrix}\mathcal A_R&C_{01}\\
                                     C_{01}^*&\mathcal D\end{pmatrix}.
\]
By (P8) both \(\|C_{01}\|\) and the norm of the interaction part in \(\mathcal D\) are at most \(.004\). Therefore \(\|\mathcal D^{-1}\|\le1.01\), and the Schur complement
\(\mathcal A_R-C_{01}\mathcal D^{-1}C_{01}^*\)
has lower norm bound \(2.65\cdot10^{-5}-1.01\cdot.004^2\). Triangular elimination gives
\[
 \|\mathcal A^{-1}\|\le(1+1.01\cdot.004)^2
       \max\big(1.01,(2.65\cdot10^{-5}-1.01\cdot.004^2)^{-1}\big)<10^5.
\]
Indeed multiply on the left by the upper triangular matrix with identity diagonal and off-diagonal \(-C_{01}\mathcal D^{-1}\), and on the right by its adjoint, to obtain the block diagonal with the Schur complement and \(\mathcal D\). Thus every fiber satisfies
\[
                        \|\mathcal A f\|\ge10^{-5}\|f\|.
\]
This is a lower bound for the unweighted operator too, since \(J\ge1\) and \(d-E+U=J^{1/2}\mathcal A J^{1/2}\) on its domain. Integrating the squared bounds in \(k\) proves that \(1+h^2 E\) has positive spectral distance from \(-\Delta+h^2P\). Equivalently one can start on functions of compact Fourier support and pass to \(H^2\) by graph-norm approximation. Crucially, this holds for **every** \(-.003\le E\le.017\).

For the scalar generalized problem put \(\rho=1+\delta V,\ T=\rho^{-1}(-\Delta)\), where \(-\delta V=h^2P\). Set \(b=1+.007h^2\). The ordinary operator has spectral distance at least \(.010h^2\) from \(b\). In the argument of (2) in [NOTES.md](NOTES.md), now use
\[
 \rho(T-b)=(-\Delta-\delta V-b)-(b-1)\delta V .
\]
Thus the scalar generalized problem has an open spectral hole about \(b\) of radius at least \((.010-.007\delta)h^2/(1+\delta)\). It contains 1 and belongs to a bounded gap with positive lower endpoint by the plane-wave test there. By monotonicity in the endpoint ratio its relative width is at least
\[
           \frac{2(.010-.007\delta)h^2}{(1+\delta)b}
                   \ge .01999h^2,
\]
since \(\delta\le e^{-76}\) and \(h\le10^{-15}\). With \(N\le1.00001N_0\), this gives (P1). For numerical tests of this last conversion and the width coefficients see [pair_bounds.py](scripts/pair_bounds.py) and its [output](output/pair_bounds.txt).

**Numerical checks.** [range76.py](scripts/range76.py) tests (P2), the annular estimates, the displacement identity in (P11), an earlier Lipschitz estimate and the weighted estimates and the short and large index bounds. See [output](output/range76.txt). For an earlier version [range90.py](scripts/range90.py) tests the threshold, the weighted cutoff argument, the sums over omitted indices and the new geometry and error bounds. See [output](output/range90.txt). [projection.py](scripts/projection.py) checks the tighter counts, the earlier normalized cutoffs on the actual interval lists, the error using the transverse coordinate, and earlier choices of the constants, with [output](output/projection.txt). [polygon_geometry.py](scripts/polygon_geometry.py) verifies the physical quadratic form, a small moment bound, energy counts, the assignment and reversal of shifted labels, the Taylor and block estimates, and constants in the tails and scalings. It includes an arbitrary-precision test with the actual rounding prescription. See [output](output/polygon_geometry.txt). The Gaussian comparison (P3a) and improved constants here and in the two product estimates are checked in [power.py](scripts/power.py) with [output](output/power.txt). The mesh interpolation is tested in [third.py](scripts/third.py), with [output](output/third.txt). The fourth-root calculations, the sharper trace bound and the width constants are tested in [parity.py](scripts/parity.py), with [output](output/parity.txt). The separate finite certificate in [chord_certificate.md](chord_certificate.md) is used as proof. These sample tests are not.

## 6. Larger contrast range (proved)

Here is a second choice of parameters for the direct polygon construction. It gives
\[
           W_2(\delta)\ge .0098\,
            \frac{\delta^{4/3}}{(\log(1/\delta))^{2/3}},
                  \qquad 0<\delta\le e^{-56}.                 \tag{P16}
\]
For smaller \(\ell\) the larger weighted margin in (A6) permits a lower energy cutoff \(R\) in (P8). The geometric errors, which grow with \(R\), can then be controlled at a coarser angular spacing. The chord and angular verifications are identical for both parameter choices. We give the changes and bounds explicitly.

**Scale and amplitude.** Use \(N_0=(8\sqrt\ell/\delta)^{2/3}\), keeping the congruence, period and rounding prescription of §1. Now
\[
 \begin{gathered}
   N\le1.00001N_0,\quad 40\le L\le .716\ell,\quad
       R=(17L)^4,\qquad Q_0=70\sqrt R,\\
    R>2\cdot10^{11},\quad hR<2.86\cdot10^{-6},\quad
        LRh<.000115,\qquad Q_0<.00016 R .
 \end{gathered}
\]
These follow as at (P2), starting at \(\ell=56\) for the \(L\) bounds and \(L=40\) for the others. In the proof of (P4), the trace concentration estimate still has exponent at least \(14L\), and the conditioned sign estimate works with .941 in place of .916. Indeed \(2|a|\|B\|<.0001\) at \(L\ge40\), \(.941^2/(4\cdot.0452)>4.89\), and there are at most \(N^{4.81}\) points on the final mesh since \(2\log(10^8/\pi^2+1)<.81\cdot40\). Taylor interpolation as before gives \(\|P\|_\infty\le.951\sqrt{NL}\). Even \(.953\pi^2\sqrt{.716}<8\).

**Energy counts.** Keep (P5)–(P7a). In the full-list bound and the constant part of (P7a) replace .2 by .203, using
\[
           2\cdot .191(1+L/2+.175)+.3/N<.203 L .
\]
Use \(.50L\) in place of \(.48L\) in the first split at \(N/2\). The resulting bound for \(|p|\ge1/2\) is still at most \(2L\sqrt T\) in (P5). In (P7a) the coefficient of \(\sqrt{T+.00002}\) is bounded by
\(2.85\cdot.191(1+L/2+3/16)/\sqrt2+4.6\cdot.22<.23L\)
for \(L\ge40\), and \(.203+.23\sqrt{.00002}<.21\). Thus .58, .68, .47 still apply in §2.1. In (P8) replace .004 by .031, using
\(4L\sqrt{10h}<2\cdot10^{-6}\)
on each outside restriction and \(.525/17\) inside. The \(.64L/t^{1/4}\) bound on the annulus is unchanged.

**Lifting.** Use \(-.001\le E\le.015\) throughout. The bounds of §3 continue to hold. In detail, for the nearest-direction estimate the perpendicular separation divided by \(h\) is at most \(r/2\), the squared radial excess costs at most \((R+1)^2 h^2<10^{-10}\) in the squared distance divided by \(h^2\), and rounding adds at most \(\gamma/h\) to the scaled distance. Equivalently use
\[
       |p-r e_j|^2=(|p|-r)^2+2|p|r(1-\cos\theta),
             \qquad |\theta|\le h/2 .
\]
For the .249 sine bounds and the .999 cosine bounds one now has \(1000Rh<.003\). In the second alternative the large sine is still \(\ge.999\) since \(1200Rh<.004\), and \(.499(N-m)h\le |\cos\beta|\) still holds. In particular
\(2.001+4.01\cdot.501\cdot300Rh<2.1\cdot 8\cdot.499\cdot.249\cdot.999\).
In (P11), \(|u'|\le .500001+11(R+1)h<.51,\ |u+u'|<1.001\), and \(|\omega|\le 11(R+1)h/2<.001\), so the same bounds apply. In (A4) the total error satisfies
\[
    8.01\cdot10^{-6}+40 R Q_0^2 h^2
     =8.01\cdot10^{-6}+40\cdot70^2(Rh)^2<10^{-5}.
\]

**Compressions.** In §4 keep the same cutoffs, since \((R+1)^2 h^2<10^{-10}\). In (A6) use \(\sigma=.00205\) to get a lower bound \(.00204\) after both rounding costs. In the bound defining \(e_0\) replace .011 by .087, since \(2\cdot .64\cdot(8/7)/17<.087\). The new \(e_0\) is \(<7.9\cdot10^{-12}\), so \(2.25\cdot10^7 e_0<.00018\). Thus (P12) holds with lower bound .00186.

**Embedding.** The norm estimate for the second alternative in §5 is now \(<5\cdot10^{-7}\), using \(\sqrt{7.5}LRh/R^{1/4}\) and the scale bounds. In §5.1 we have \(n/|l|\le11/70^2<.0023\) and \(|i-l|h<.004\), still giving \(|g_{l-i}|\le.2/|l|\). In (P15) the cosine on the short arc is still \(\ge .999\), and \(1+\log(2001R)\le L\). The two sums after (P15) have respective bounds
\[
       .2(22 R/Q_0^2+6L^2/Q_0)<.00096,\qquad
                4 L/Q_0<5\cdot10^{-6}
\]
by \(Q_0=70(17L)^2\), so the last norm there is \(<.0002\). The sum of errors in (P14) is at most
\[
       R^{-1/2}+4\cdot10^6\sqrt2\, e_0+5\cdot10^{-7}+.0002
                <.00026 .
\]
Consequently the low compression has lower bound
\((.00186-.00026)/\sqrt2>.00112\). In §5.2 the high inverse costs at most \(1.05\) since \(1.05(.999-.031)>1\). The full inverse has norm at most
\[
       (1+1.05\cdot.031)^2/(.00112-1.05\cdot.031^2)<10^5.
\]
This gives the same final weighted estimate throughout the new energy interval. The conversion at \(b=1+.007h^2\) in §5.2 uses .008 in place of .010 and gives \(w\ge.01599h^2\). Using this \(N_0\) proves (P16).

**Numerical checks.** [range56.py](scripts/range56.py) tests the two sets of constants and the angular partitions on the actual interval lists. See [output](output/range56.txt).
