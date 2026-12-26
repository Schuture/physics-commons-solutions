# An unrestricted upper bound up to logarithms

**Proved.** For the two-dimensional scalar problem, uniformly over all cells,
\[
                W_2(\delta)=O\big(\delta^{4/3}\log^2(2/\delta)\big).
                                                               \tag{U1}
\]
This file gives the shorter upper proof. For a refinement without the logarithms see [sharp.md](sharp.md). The implied constant is absolute and is not optimized or given numerically here. The lower bound in the main theorem has its own explicit constants and is independent of this file.

The difficulty with simply counting overlaps of shifted circles is the term at short shifts. We compare with a collection of auxiliary first-order operators in directions spaced by \(\sigma\). They include the slow potential exactly. An error matrix of small norm plus a part of small rank per unit area is enough. The high longitudinal frequencies in the error can be estimated with squared Hilbert–Schmidt norms. For low longitudinal frequencies but large *free* energy mismatch we use time averaging, then remove a phase common to a whole group of neighboring directions. This gives a trace norm bound by multiplying two different mean square estimates. The use of one-way evolution is motivated by attempt B, §5b, and the use of rank by attempt C, Lemma 1. We prove the estimates and the comparison here.

## 1. Setup and the auxiliary operators (proved)

Argue by contradiction along a sequence of gaps violating (U1). By §1.1 of [NOTES.md](NOTES.md), dilate to midpoint 1 and write
\[
      H=|D|^2-1+V,\quad D=-\mathrm i\nabla,\quad \|V\|_\infty\le\delta .
\]
Here \(V\) includes the contrast and the minus sign. The distance \(g\) of zero to its spectrum satisfies \(g\ge(1-\delta)w/2\), where \(w\) is the relative width. Since \(w\le2\delta\), we can suppose \(\delta\to0\) and choose \(\sigma\downarrow0\) with
\[
        \sigma^2=o(g),\qquad \delta^2 l^3=o(\sigma^3),
                   \qquad l=\log(2/\sigma).                     \tag{U2}
\]
Indeed take \(\sigma^2\) the geometric mean of \(g\) and \(\delta^{4/3}\log^2(2/\delta)\). We work at \(s=a\sigma^2\) where \(a\ge1\) is an arbitrarily large **fixed** constant. All limits are for fixed \(a\), and we specify when the bounds must be independent of \(a\). In particular \(s=o(\sigma)\).

Split \(V=B+C\) by a real even smooth Fourier cutoff, equal to 1 at \(|q|\le\sigma\), supported in \(|q|\le2\sigma\), obtained by rescaling a fixed cutoff on the plane. Thus \(B\) is smooth with \(\|B\|_\infty+\|C\|_\infty\lesssim\delta\), by convolving the periodically extended potential with the rescaled integrable kernel. For periodic scalar functions \(\|\cdot\|_2\) below means cell mean square norm. In particular the sums of squares of the Fourier coefficients of \(B,C\) are \(O(\delta^2)\).

Let \(\mathcal N\) be \(\lceil 2\pi/\sigma\rceil\) equally spaced unit vectors. Use real smooth Fourier multipliers \(P_n,\ n\in\mathcal N\), supported on \(|p-n|\le 4\sigma\) in momentum, \(\ge c>0\) for \(|p-n|\le\sigma/2\), and a multiplier \(P_0\) supported where \(\big||p|-1\big|\ge\sigma\), so that
\[
                 P_0^2+\sum_n P_n^2=I .
\]
One construction starts from translated radial cutoffs equal to 1 on radius \(2\sigma\), zero past \(4\sigma\), and a radial cutoff equal to 0 for \(\big||p|-1\big|\le\sigma\), 1 for \(\big||p|-1\big|\ge1.5\sigma\). Divide by the square root of the sum of squares, bounded below by 1 by the nearest direction. The overlap is absolutely bounded. Derivatives of order \(j\) are \(O_j(\sigma^{-j})\), and the convolution kernels for the \(P_n\) satisfy, for any fixed \(k\),
\[
       |K_n(x)|\le C_k\sigma^2(1+\sigma|x|)^{-k}.                \tag{U3}
\]
This follows by rescaling and integrating by parts. We use the same estimates for fixed enlargements of the cutoffs below.

On the direct sum of one physical space for each label \(0,n\), set
\[
   A_0=|D|^2-1,\quad A_n^0=2n\cdot D-2,\quad A_n=A_n^0+B,\quad
   A=\bigoplus_j A_j,\qquad Tz=\sum_j P_j z_j .
\]
Thus \(TT^*=I,\ F=T^*T\) is an orthogonal projection. The \(A_j\)'s are self-adjoint on the natural Fourier multiplier domains by bounded perturbation. In direction \(n\),
\[
 \begin{split}
 e^{\mathrm i t A_n}
 &=e^{-2\mathrm i t} M_{\exp(\mathrm i\phi_n(t,\cdot))}\,\mathcal S_{2tn}
   =e^{-2\mathrm i t}\mathcal S_{2tn} M_{\beta_n(t,\cdot)},\\
 \phi_n(t,x)&=\int_0^t B(x+2u n)\,du,\qquad
 \beta_n(t,x)=\exp\left(\mathrm i\int_{-t}^0 B(x+2u n)\,du\right).
 \end{split}                                                     \tag{U4}
\]
Here \(M_f\) is multiplication by \(f\), \(\mathcal S_z f(x)=f(x+z)\). This follows by differentiation on smooth data, then density and unitarity. In particular this formula has an exact translation, even for the nonconstant potential.

## 2. Trace conventions and elementary kernel bounds (proved)

All operators used commute with period translations. We explain the conventions so that factors involving the cell do not enter the estimates. Group Fourier space by \(p=k+q\), \(q\) in the reciprocal lattice, \(k\) in a fundamental region \(\mathcal B\). Multiplication by periodic functions acts by the matrix of their Fourier coefficients, initially on finite Fourier sums and with norm bounded by the physical supremum by orthogonality on the cell. This representation extends to bounded measurable multipliers by approximation, for instance by convolution on the cell with positive trigonometric approximate identities. It also applies to (U4) and smooth functions of \(A_j\) by integrating the unitary groups. Bounded interval projections follow by bounded pointwise approximation in the spectral representation. The fiber inverse \(H(k)^{-1}\) exists with norm \(\le1/g\) almost everywhere. Indeed test the global lower bound on finite vectors in Fourier coordinates multiplied by arbitrary restrictions in \(k\), using a countable dense family and then graph-norm approximation by finite vectors. Fiber self-adjointness gives the inverse.

Write \(\tau\) for the integral of fiber traces with measure \(dk/(2\pi)^2\). Use \(\|\cdot\|_{2,\tau}^2=\tau(X^*X)\) for integrated squared Hilbert–Schmidt norm and \(\|\cdot\|_{1,\tau}=\tau(|X|)\) for integrated trace norm, also on block and rectangular matrices. In the notation for norms \(X\) denotes the operator inside the norm. We only use products of two such square-integrable matrices for the trace norm bound \(\|XY\|_{1,\tau}\le\|X\|_{2,\tau}\|Y\|_{2,\tau}\). This is Cauchy–Schwarz in a singular vector expansion, then in \(k\). The triangle inequality for the trace norm follows also by writing it as the supremum of \(|\operatorname{tr}(UX)|\) over finite-rank contractions \(U\) on each fiber. All uses can be made with finite coordinate truncations and limits by the sum of squares for Hilbert–Schmidt operators. The singular value counts below are measurable, for example by approximation with the finite coordinate compressions.

For a translation-covariant kernel \(K(x,y)\) the squared norm is the cell average in \(x\) of \(\int_{\mathbb R^2}|K(x,y)|^2\,dy\). To check, expand \(K(x,x-z)\) in a Fourier series in \(x\), then transform in \(z\). The resulting functions of \(p\) are the matrix coefficients from input \(p\) to output \(p+q\). Sum the squares and integrate \(p\) by Plancherel. Polarization gives the trace of products of two such operators by averaging the diagonal of their kernel product. For a scalar Fourier multiplier the trace of its squared modulus is \((2\pi)^{-2}\) times the integral of its squared modulus in momentum.

Here are kernel estimates we need. Let \(C_n\) be a convolution with a kernel satisfying (U3) with \(k=10\), possibly translated by \(z_0\). Suppose \(\Gamma_n\) is a spectral multiplier of \(A_n\) of modulus bounded by a smooth compactly supported function \(\psi\ge0\) on the real line. In applications we may let \(\psi\) vary with \(s\). Then for periodic \(f\)
\[
       \|M_f C_n\Gamma_n\|_{2,\tau}^2
                \lesssim \sigma\|\psi\|_{L^2(\mathbb R)}^2\|f\|_2^2 .
                                                               \tag{U5}
\]
A useful variant with \(b_1,b_2\) periodic of modulus at most 1 and \(v\) any translation is
\[
 \|\Gamma_n\mathcal S_v(M_{b_1}C_n-C_n M_{b_2})\|_{2,\tau}^2
       \lesssim \sigma\|\psi\|_{L^2(\mathbb R)}^2 D_*^2
 \quad\text{if}\quad
 \|b_1(\cdot)-b_2(\cdot-z)\|_2\le D_*(1+\sigma|z-z_0|)           \tag{U6}
\]
for all \(z\), where \(z_0\) is the center of the translated kernel \(C_n(x,y)=k_n(x-y-z_0)\). One can use the estimate also for an unshifted kernel at \(z_0=0\). The rightmost multiplier \(\Gamma_n\) in (U5) may be preceded by a translation and a multiplier of modulus at most 1 between \(C_n\) and \(\Gamma_n\).

For a proof, by factoring off contractions at the outer ends it suffices to use \(\psi(A_n)\). By (U4) and Fourier inversion this is convolution along lines parallel to \(n\) with an arbitrary modulus-one phase in the kernel, and one-dimensional kernel of absolute value \(|\widehat\psi(t)|/(2\pi)\) in translation time \(t\), translating by \(2tn\). Its squared integral in that time variable is \(\lesssim\|\psi\|_2^2\). Compose with \(C_n\). At fixed perpendicular displacement the combined kernel is a one-dimensional integral in the parallel component of the displacement in \(C_n\). By the triangle inequality in \(L^2\) of the parallel output displacement and the averaged base point, its norm is bounded by a constant times
\(\|\psi\|_2\int |k_n(z-z_0)|\,d z_\parallel\)
times \(\|f\|_2\) in (U5). In (U6) use the same proof with the difference \(b_1(x)-b_2(x-z)\) at a translated base point, costing \(D_*(1+\sigma|z-z_0|)\) inside the integral. Period averages are unchanged by translations. Square and integrate in \(z_\perp\) to get the factor \(\sigma\) by (U3).

For two nonparallel directions, with \(C_n,C_m\) as above, we also have
\[
 \|\Gamma_n C_n M_f C_m \Gamma_m\|_{2,\tau}^2
 \lesssim \frac{\|\psi_n\|_2^2\|\psi_m\|_2^2}{|\det(n,m)|}\|f\|_2^2 .
                                                               \tag{U7}
\]
Replace the two convolution factors by translations and integrate their absolute kernels, of bounded \(L^1\) norm. For fixed translations and the two line kernels the total displacement is a constant plus \(2tn+2um\). The two translation times are determined by it and the Jacobian is \(4|\det(n,m)|\). Applying the kernel norm identity gives one inverse power of this Jacobian. All phases have modulus 1 and the translated \(|f|^2\) has unchanged mean. This proves (U7).

The spectral multipliers \((s+|A_n|)^{-1/2}\) restricted to any part of \([-1,1]\) admit majorants \(\psi\) with \(\|\psi\|_2^2\lesssim l\), by a fixed smooth enlargement of the interval times a constant times \((s^2+\lambda^2)^{-1/4}\). For the interval projection onto \([-s,s]\) we can use \(\|\psi\|_2^2\lesssim s\).

## 3. The phases and a lower count (proved)

For \(n\) in the direction mesh, and also for a continuous angle \(\theta\) with \(n=n(\theta)\), (U4) gives
\[
\begin{split}
 \sigma\sum_n\|\nabla\phi_n(t)\|_2^2
     &\lesssim \delta^2(\sigma |t|+\sigma^3 t^2),\\
 \int_0^{2\pi}\|\partial_\theta\phi_{n(\theta)}(t)\|_2^2\,d\theta
     &\lesssim \delta^2 \sigma |t|^3 .
 \end{split}                                      \tag{U8}
\]
These apply also to the real phases used to define \(\beta_n\). Indeed, the integration multiplier at frequency \(q\) is bounded by \(\min(|t|,1/|n\cdot q|)\), and its angular derivative by a constant times \(|q||t|\min(|t|,1/|n\cdot q|)\), by integration by parts. For \(q\ne0\) the continuous angular integral of the squared minimum is \(\lesssim |t|/|q|\), by splitting at angular distance \(1/(|t||q|)\) from the two perpendicular directions. The mesh sum times \(\sigma\) costs at most an additional \(O(\sigma t^2)\) by monotonicity on quadrants. The zero frequency drops out. Use Parseval and \(|q|\le 2\sigma\) to obtain (U8).

Let \(\Pi\) on the direct sum have components \(\mathbf1_{[-s,s]}(A_n)\) and zero in component 0. Then for absolute \(c_0,C_0>0\) independent of the fixed \(a\), eventually
\[
       \tau(\Pi F\Pi)\le C_0s,\qquad
                    \tau((\Pi F\Pi)^2)\ge c_0 s .                \tag{U9}
\]
The first follows from (U5) with \(f=1\), summing over \(n\). For the second, retain just the diagonal blocks in the squared norm. We may replace each interval projection in \(\tau(P_n^2\Pi_n P_n^2\Pi_n)\) by \(\rho(A_n/s)\) for a smooth \(0\le\rho\le1\) supported in \([-1,1]\), equal to 1 on \([-1/2,1/2]\), by positivity. With \(B=0\), the sum of these latter traces is bounded below by a positive constant times \(s\) by integrating \(P_n^4\rho((2n\cdot p-2)/s)^2\) in momentum on a rectangle of side lengths \(s/4,\sigma/4\) centered at \(n\), aligned with \(n\). This uses \(s=o(\sigma)\).

For the error under \(B\), write \(\rho(A_n/s)\) as the integral of (U4) with weight \(w_s(t)\) bounded by \(C_k s(1+s|t|)^{-k}\). Let \(K_n'\) be the kernel of \(P_n^2\), again satisfying (U3). For fixed times \(t,u\) the diagonal trace kernel contains
\[
 K_n'(z) K_n'(v),\qquad v=2(t+u)n-z ,
\]
integrated in \(z\), and a common free phase times
\[
  \exp\big(\mathrm i\phi_n(t,x-z)+\mathrm i\phi_n(u,x-2un)\big).
\]
This follows by composing the two translations and two convolutions. Its change from the free value, averaged absolutely in \(x\), is at most
\[
                   C\delta |t+u|+|v|\|\nabla\phi_n(t)\|_2 .
\]
Indeed shift the first phase's base point by \(-v\) and then the two line integrals join. These formulas can be integrated absolutely against the time weights, by (U3). The integral in \(z\) of the absolute kernel product is \(\lesssim \sigma^2(1+\sigma |t+u|)^{-5}\), and with a factor \(|v|\) the bound gains \(\sigma^{-1}\). Integrate first in \(u\), bounding \(|w_s(u)|\le C s\). Sum in \(n\) by Cauchy–Schwarz and (U8), and integrate in \(t\) against \(|w_s(t)|\). The total absolute error is bounded by
\[
 C s\left(\delta/\sigma+
         \frac\delta\sigma\big(\sqrt{\sigma/s}+\sigma^{3/2}/s\big)\right)
 =o(s)
\]
by (U2). This proves (U9).

## 4. Error criterion (proved)

Write \(G=s+|A|\), and
\[
        Z=T^*H-A T^*,\qquad K=G^{-1/2}ZT G^{-1/2}.
\]
Here \(Z\) extends to a bounded operator, since the unbounded parts in component 0 cancel and the other components are cut off in momentum. For any sufficiently small fixed \(\epsilon>0\) it is enough to obtain
\[
 \begin{split}
 K=K_0+K_1+K_2,\qquad
 \|K_0\|\le\epsilon,\qquad
 \|K_1\|_{1,\tau}+\|K_2\|_{2,\tau}^2=o(s).
 \end{split}                                      \tag{U10}
\]
For the operator norm here and throughout we use the essential supremum in \(k\). In fact on each fiber remove the right singular subspaces of \(K_1,K_2\) at singular values \(>\epsilon\). Their combined dimensions integrate to \(o(s)\), by the definition of the two trace bounds. These operators are compact almost everywhere since trace or squared Hilbert–Schmidt norm is integrable. On the orthogonal complement \(K\) has norm \(\le3\epsilon\).

On the other hand the eigenvalue count of \(\Pi F\Pi\) above \(\lambda_0=c_0/(2C_0)>0\) integrates to at least \(c_0 s/2\), by (U9) and \(0\le\Pi F\Pi\le I\). This compression is trace class almost everywhere. Thus there is a fiber and a unit vector \(f\) in that eigenvalue subspace such that
\[
                  y=\sqrt s\, G^{1/2} T^* H^{-1} T f
\]
avoids the removed right singular subspaces, by the dimension count. The domain is valid since \(T^*\) maps the domain of \(H\) into the domain of \(A\). We can and do choose a fiber with the inverse bound. Then
\[
 \|\mathbf1_{\{|A|\le s\}}y\|\le \sqrt2\,s/g=o(1),\qquad
           (AG^{-1}+K)y=\sqrt{s}\,G^{-1/2} F f .
\]
The equation follows from \(TT^*=I\). Since \(|AG^{-1}|\ge 1/2\) on \(|A|>s\), it implies \(\|y\|\le4\) for small fixed \(\epsilon\). But after projection by \(\Pi\), the right side has norm at least \(\lambda_0/\sqrt2\) because \(f=\Pi f\), whereas the left has norm at most \(o(1)+12\epsilon\). Choosing \(\epsilon\) in terms of (U9) gives the desired contradiction. The elementary facts on compact operators used in this paragraph also follow by applying the spectral representation in §1.1 of the notes to the absolute value, since each spectral subspace bounded away from zero is finite dimensional by compactness.

## 5. Reduction of the error to angular blocks (proved)

The components of \(Z\) are
\[
          Z_0=P_0 V,\qquad
          Z_n=|D-n|^2P_n+P_n C+[P_n,B].
\]
The first term of \(Z_n\) costs at most \(16\sigma^2/s=16/a\) in \(K\), by \(\sum P_n^2\le1\). Choose \(a\) large enough to make this at most \(\epsilon/2\). All remaining unweighted components together have norm \(O(\delta)\) as a map to the direct sum, again using the sum of squares. The 0 row or column costs \(O(\delta/\sqrt{s\sigma})=o(1)\), since \(G_0^{-1/2}P_0\) has norm \(O(\sigma^{-1/2})\). Discard also the part where either of the two remaining weights is restricted to \(|A_n|>1\), at operator norm cost \(O(\delta/\sqrt s)=o(1)\). These pieces form \(K_0\). It now suffices to estimate the blocks
\[
       \Gamma_n\big(P_n C P_m+[P_n,B]P_m\big)\Gamma_m,\qquad
       \Gamma_n=(s+|A_n|)^{-1/2}\mathbf1_{\{|A_n|\le1\}} .      \tag{U11}
\]
Each central expression only needs finitely many Fourier terms by the two multiplier supports and the band limit on \(B\).

### 5.1 Long shifts

For \(|q|\ge1\), the commutator is absent. Between \(P_n,P_m\) use the polynomial \(C_{nm}\) restricted to those long shifts with \(|q-(n-m)|\le8\sigma\). For a fixed \(q\), eventually \(|n-m|\ge.9\) for every such pair. There are \(O(1)\) pairs with \(|n+m|\le\sigma\), and \(O(1)\) per bin \(j\sigma<|n+m|\le(j+1)\sigma,\ j\ge1\). Indeed the direction of \(n-m\) is determined to \(O(\sigma)\), and relative to this direction the angular deviations of \(n,-m\) have absolute value \(\arcsin(|n+m|/2)\), with bounded derivative in this range. The mesh spacing is comparable to \(\sigma\). Thus the sum over \(j\ge1\) of \(1/|\det(n,m)|\) for these pairs is \(O(l/\sigma)\), using \(|\det(n,m)|=|n-m||n+m|/2\).

For the first \(O(1)\) pairs use \(\|\Gamma_n P_n\|\le s^{-1/2}\) on one side and (U5) on the other. For \(j\ge1\) use (U7). Summing squared norms and applying Parseval with the indicated multiplicities gives
\[
       \sum_{n,m}\|\Gamma_n P_n C_{nm} P_m\Gamma_m\|_{2,\tau}^2
          \lesssim \delta^2(\sigma l/s+l^3/\sigma)=o(s).
                                                               \tag{U12}
\]

### 5.2 Shorter shifts and their free energy differences

Treat each of \(C\) on \(|q|<1\) and \(B\) separately, in dyadic ranges \(Q/2<|q|\le Q,\ Q=1,1/2,\ldots\). The zero mode drops out of the commutator. Write
\[
     r=\max(Q,\sigma),\qquad b_Q=\min(1,Q/\sigma),\qquad
     H_*=10^4\sigma r,\qquad \omega_n(q)=2n\cdot q-|q|^2 .
\]
For \(C\) only \(Q\ge\sigma\) is needed, and for \(B\) only \(Q\le4\sigma\). Keep for a given pair the shifts with \(|q-(n-m)|\le8\sigma\) for \(C\). For \(B\) it suffices to keep pairs with \(|n-m|\le10\sigma\), by the cutoffs in either commutator term. In all cases \(|n-m|\lesssim r\). Subdivide the Fourier list further at each pair, by
\[
       |\omega_n(q)|<H_*,\qquad
       H\le|\omega_n(q)|<2H,\quad H=2^j H_*,\quad j\ge0.
\]
Use \(H=H_*\) also as a size parameter in the first case, called the central list. There are \(O(l)\) nonempty lists per \(Q\), since \(H_*\ge10^4\sigma^2\).

In either type of list a fixed shift occurs for \(\lesssim H/(\sigma Q)\) pairs. Indeed for each \(n\) there are only \(O(1)\) possible \(m\). The angle of \(n\) to \(q\) has cosine within \(O(H/Q)\) of \(|q|/2\le 1/2\), hence the length of the selected arcs is \(O(H/Q)\), also when \(H/Q\) is large. The mesh count gives the bound since \(H/(\sigma Q)\ge1\).

Before inserting the \(\Gamma\)'s, the central matrix for each list takes the form
\[
                         L_n M_{f_{nm}} R_m.                    \tag{U13}
\]
For \(C\), \(L_n=P_n,\ R_m=P_m\) and \(f_{nm}\) is the selected polynomial. For \(B\) this is an integral with respect to \(z\). If \(B_{nm}\) is the selected polynomial, the exact expression is
\[
 \int K_n(z)\, P_n' M_{B_{nm}(\cdot-z)-B_{nm}}\,
                       \mathcal S_{-z} P_m\,dz .
\]
Indeed this is the convolution formula for the commutator, and we can insert the smooth cutoff \(P_n'\) equal to one on \(|p-n|\le 16\sigma\), supported in \(|p-n|\le17\sigma\), since the momentum output from \(P_m\) and \(B_{nm}\) stays in the smaller ball. Here \(L_n=P_n'\), \(R_m=\mathcal S_{-z}P_m\) and \(f_{nm}\) is the indicated difference. We omit the factor \(K_n(z)\) until taking norms. It is a block row scalar bounded by (U3), so all estimates may then be integrated in \(z\). In the \(C\) case set \(z=0\). In either case, with \(d_z=1+\sigma|z|\), we have
\[
               \sum_{n,m}\|f_{nm}\|_2^2
                    \lesssim d_z^2 b_Q^2\delta^2 H/(\sigma Q).    \tag{U14}
\]
This is the multiplicity bound and Parseval. The difference for \(B\) provides the factor \(\min(2,Q|z|)\le2 d_z b_Q\).

For the central list use (U5) on one side and \(s^{-1/2}\) on the other, and sum squares. The squared norm of the corresponding blocked matrix is
\[
  \lesssim d_z^2 b_Q^2\delta^2 \frac{l H_*}{s Q}
                   \ \lesssim\ d_z^2\delta^2 l\,
       \begin{cases}
          1/\sigma,& Q\ge \sigma,\\
          Q/\sigma^2,& Q<\sigma.
       \end{cases}
\]
For \(Q\ge\sigma\) sum the norms over \(O(l)\) such lists. For \(Q<\sigma\) use \(\sum\sqrt Q\lesssim\sqrt\sigma\). In both cases the factor \(d_z\) disappears after integrating against the common upper bound in (U3). The resulting squared norm is \(O(\delta^2 l^3/\sigma)=o(s)\).

For a noncentral list split each \(\Gamma_n\) into restrictions to \(|A_n|\le H/20\) and its complement. If either side uses the latter, repeat the same estimate with operator norm \(\le\sqrt{20/H}\) on that side. By (U5) and (U14) we have squared norm at most
\[
                   C d_z^2 b_Q^2\delta^2 l/Q .
\]
Here and below a bare \(C\) in a numerical estimate denotes a constant. Sum the norms, using \(O(l)\) lists at each \(Q\) and \(\sum_Q b_Q/\sqrt Q\lesssim1/\sqrt\sigma\). These terms again contribute a squared norm \(O(\delta^2 l^3/\sigma)=o(s)\). Together with (U12) and the central lists they supply \(K_2\).

## 6. Low actual energies on a noncentral list (proved)

Put \(\Gamma_n'=\Gamma_n\mathbf1_{\{|A_n|\le H/20\}}\). For \(F_{nm}'=L_n M_{f_{nm}} R_m\) in (U13), each nonzero momentum entry between \(p'\) and \(p=p'+q\) has
\[
  |(2n\cdot p-2)-(2m\cdot p'-2)|\ge H/2 .                       \tag{U15}
\]
Indeed the signed difference differs from \(\omega_n(q)\) by
\[
        |q|^2-|n-m|^2+2(n-m)\cdot(p'-m).
\]
Use \(|p'-m|\le 4\sigma\), and either \(|q-(n-m)|\le 8\sigma\) or \(|q|\le2\sigma,\ |n-m|\le10\sigma\). Both give an error \(<500\sigma r\).

Choose a Schwartz function \(v\) such that \(\int v(t)\exp(\mathrm i t\omega)\,dt\) equals 1 on \([-1/10,1/10]\) and 0 outside \((-1/2,1/2)\), by a smooth cutoff. Between the \(\Gamma_n',\Gamma_m'\) we can replace \(F_{nm}'\) by
\[
 \int H v(Ht)
 \left(e^{\mathrm i t A_n} F_{nm}' e^{-\mathrm i t A_m}
      -e^{\mathrm i t A_n^0} F_{nm}' e^{-\mathrm i t A_m^0}\right) dt .
                                                               \tag{U16}
\]
The first average acts as the identity between the two indicated spectral intervals and the second is zero by (U15). For example on a fiber this follows for the first term by taking the two spectral representations on the left and right of the finite-rank \(F_{nm}'\) and multiplying its kernel by the transform evaluated at the spectral difference divided by \(H\). No approximation by plane waves of the actual fibers is involved.

Group the directions into consecutive arcs of lengths comparable to \(r\). Retain the pairs of arcs which contain any contributing pair \((n,m)\). Each arc has only \(O(1)\) partners since \(|n-m|\lesssim r\). For each arc pair \(I\) take a containing arc of length \(O(r)\), possibly the whole circle, so that these enlarged arcs have bounded overlap. At time \(t\) let \(\beta_I\) be the unit phase obtained by averaging the **real arguments** from the formula (U4) for \(\beta_n\) over the containing arc, then exponentiating. We have
\[
 \sigma\sum_{I,n}\|\beta_n-\beta_I\|_2^2
                 \lesssim \delta^2 r^2 \sigma |t|^3,             \tag{U17}
\]
where \(n\) is in the first arc of each pair. The same bound applies for \(m\) in the second. In fact Cauchy–Schwarz along the arc bounds each squared difference by the length times the integral of the squared angular derivative of the real phase along the containing arc. Multiply by its mesh count \(O(r/\sigma)\) and use the second bound of (U8). No fixed distinguished direction in a block needs to have a small phase.

For a row in block \(I\), define
\[
 X_n=\Gamma_n'\mathcal S_{2tn} M_{\beta_n} L_n,\qquad
 X_n'=\Gamma_n'\mathcal S_{2tn} L_n M_{\beta_I}.
\]
For the columns define \(Y_m,Y_m'\) by the same formulas with \(m\) and \(R_m^*\) in place of \(n,L_n\). Using (U4), the difference in (U16) including the outside weights now has entries
\[
            (X_n-X_n')M_{f_{nm}}Y_m^*
                    +X_n'M_{f_{nm}}(Y_m-Y_m')^*.                \tag{U18}
\]
Indeed the common multipliers \(\beta_I,\overline{\beta_I}\) cancel on the two sides of \(M_{f_{nm}}\), and the free scalar factors cancel as well. This cancellation is why the slowly varying part can be treated in a whole group of directions.

We give the estimates for the two factors in trace norm. First (U6), (U8) and (U17) give
\[
 \sum_{I,n}\|X_n-X_n'\|_{2,\tau}^2
      +\sum_{I,m}\|Y_m-Y_m'\|_{2,\tau}^2
 \ \lesssim\ l\,d_z^2\delta^2
            \left(|t|/\sigma+\sigma t^2+r^2 \sigma |t|^3\right). \tag{U19}
\]
In (U6), one may take
\(D_*=\|\beta_n-\beta_I\|_2+
             (\sigma^{-1}+|z|)\|\nabla\phi_n(-t)\|_2\),
since the gradient length of the real phase for \(\beta_n\) equals that for \(\phi_n(-t)\). This follows by translating \(\beta_n\) first and then comparing at the same point. For the column factor the kernel is centered at \(-z\), so the identical estimate holds. Second, by (U5) and (U14),
\[
     \sum_{n,m}\big(\|M_{f_{nm}}Y_m^*\|_{2,\tau}^2+
                    \|X_n'M_{f_{nm}}\|_{2,\tau}^2\big)
                 \lesssim l\, d_z^2 b_Q^2\delta^2 H/Q .          \tag{U20}
\]
For the first term the line translation and unit phase are allowed on the right in (U5). For the second take the adjoint and combine the two scalar multipliers.

For the first summand in (U18), on each pair of arcs factor out the block diagonal matrix \(X_n-X_n'\) and use the product bound for trace norm. Sum over arc pairs by Cauchy–Schwarz. For the second summand factor out the diagonal on the right. The total trace norm is bounded by a constant times the square root of the product of the right sides of (U19)–(U20). Integrating against \(H|v(Ht)|\) replaces the time parenthesis in (U19) by \(O(1/(\sigma H))\) under that square root. This uses \(H\ge \sigma r\ge\sigma^2\) and the finite moments of \(|v|\). Thus for each noncentral list the trace norm is
\[
                         \lesssim l\, d_z^2 b_Q\delta^2/\sqrt{\sigma Q}.
\]
Integrating in \(z\) where necessary, and summing over the \(O(l)\) lists per \(Q\), gives \(O(\delta^2 l^2/\sigma)=o(s)\). This supplies \(K_1\) and proves (U10). The contradiction of §4 proves (U1).

**Numerical tests.** [sector_upper.py](scripts/sector_upper.py) checks angular and multiplicity estimates, the phase variation scales, the matrix comparison with an exceptional rank, and the common-phase identity. See [output](output/sector_upper.txt). The constants sampled there are illustrative. The proof uses no numerical estimate.

**Limit of this estimate.** The upper bound loses logarithms in the two spectral weights, in counting near antipodes, and in summing free energy mismatches. The proof in [sharp.md](sharp.md) avoids these losses by modifying the test operators and using a second angular mesh.
