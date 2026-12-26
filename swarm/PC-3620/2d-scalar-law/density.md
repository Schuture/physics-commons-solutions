# Counting states on shrinking intervals

**Proved.** The analytic estimates in the upper proof imply an asymptotic count for states in windows wider than the gap scale. In particular the same upper bound on gap widths holds even without periodicity. Neither the explicit lower bound nor the periodic upper bound requires this supplement.

## 1. Statements (proved)

In this file let \(\delta\to0\), \(g\to0\), \(g/\delta^{4/3}\to\infty\). On a periodic fiber let the state count mean the dimension of a spectral projection, counted with multiplicity. We integrate the dimension over one reciprocal cell with measure \(dk/(2\pi)^2\), denoting this operation by \(\tau\) on projections, as in [universal.md](universal.md). Thus this gives the number of states per unit physical area. For **any** choice of real periodic \(V\) with \(\|V\|_\infty\le\delta\), with signs and amplitudes already included, there holds
\[
 \mathscr H=|D_x|^2-1+V,\qquad
          \tau\big(\mathbf1_{[-g,g]}(\mathscr H)\big)
                       = (1+o(1))\frac{g}{2\pi}.                 \tag{D1}
\]
This is uniform over period lattices. The same formula holds replacing \(\mathscr H\) by \(T_{\rm sc}-1\), where \(T_{\rm sc}\) is the scalar generalized operator of [NOTES.md](NOTES.md) with density \(1-V\). Also, for bounded measurable \(V\) as above **without periodicity**, we have
\[
      \operatorname{dist}(0,\sigma(\mathscr H))=O(\delta^{4/3}).
                                                               \tag{D2}
\]
By dilation and (2) of [NOTES.md](NOTES.md), which do not require periodicity, this gives \(O(\delta^{4/3})\) for relative scalar gaps also in that enlarged class. These are asymptotic statements with no numerical threshold.

## 2. A low compression with almost full eigenvalues (proved)

For a fixed large \(M\) set \(s=g/M,\ \sigma=\sqrt s\). Use the notation of [sharp.md](sharp.md). Thus \(\epsilon=\delta/\sigma^{3/2}\to0\). We will use estimates (5)–(8) there. They require only \(\sigma,\epsilon\to0\), as is explicit in their proofs in that file and in [gauge.md](gauge.md) and [interaction.md](interaction.md). The assumption \(s/g\to0\) for the gap distance in [sharp.md](sharp.md) is used in its final contradiction. We will instead use bounded solution norms here. In particular, the symbol \(g\) in this file is the **window radius** and does not assume any gap.

Let \(A=\bigoplus_m A_m^\sigma\) on the directional components of the fine mesh. For fixed \(a>20\), let \(Q_a\) be the projection onto \(|A|\le as\) with zero on component 0. With the synthesis \(T\) of [sharp.md](sharp.md), set
\[
                       K_a=T Q_a T^* .
\]
It is a positive contraction. We claim
\[
  \frac{(a-17)s}{2\pi}-o(s)\le \tau(K_a^2)
           \le \tau(K_a)\le \frac{(a+17)s}{2\pi}+o(s).           \tag{D3}
\]
All \(o\) terms here may depend on the fixed parameters. Compare to two smooth cutoffs in \(A_m/s\), using smooth functions \(\chi_-,\chi_+\) in \([0,1]\) bounding the indicator of \([-a,a]\) below and above, respectively. Take \(\chi_-=1\) on \([-a+1,a-1]\), \(\chi_+=0\) outside \([-a-1,a+1]\). It suffices to estimate the trace with \(\chi_+\), and the squared trace, meaning the trace of the square, with \(\chi_-\). Indeed we have positive order and \(\tau(Y^2)\ge\tau(X^2)\) when \(0\le X\le Y\) have finite trace, by \(\tau((Y-X)(Y+X))\ge0\). All these traces are finite by (U5).

With the free directional operators, the compression on physical space is the multiplier
\[
               \sum_m P_m(p)^2\,\chi_\pm((2m\cdot p-2)/s).
\]
It is at most 1, equals 1 for \(\big||p|^2-1\big|\le(a-17)s\), and vanishes for \(\big||p|^2-1\big|>(a+17)s\), by the curvature error \(|p-m|^2\le16s\) on the supports and \(P_0=0\) in the inner region for small \(\sigma\). Use the area \(2\pi r\) of \(\{p:\big||p|^2-1\big|\le r\}\), \(0<r<1\). This proves the free estimates.

We check that the changes of these two smooth traces are \(o(s)\). For the single trace use (U4) with time weight \(w_s(t)\) bounded by \(C_{a,k}s(1+s|t|)^{-k}\) for any \(k\). In a diagonal Fourier entry of the transport only the mean of its phase factor remains. The difference of that mean from 1 is \(O(\delta|t|)\), since \(\|B\|_\infty\lesssim\delta\). The free factor in the trace with cutoff \(P_m^2\) has modulus \(\le C\sigma^2(1+\sigma|t|)^{-5}\), from its kernel evaluated at displacement \(2tm\) as in (U3). These traces can be integrated directly since the two momentum cutoffs have finite integrated squared Hilbert–Schmidt norm. Integrating the product with the time weight and summing \(O(1/\sigma)\) directions costs \(O_a(s\delta/\sigma)=o(s)\).

For the second trace keep **all** ordered pairs \(n,m\) with \(P_n P_m\ne0\), so \(|n-m|\le8\sigma\) and each direction has bounded multiplicity. The calculation in (U9) for two times \(t,u\) now has kernel product
\[
   K_{nm}(z)K_{nm}(v),\qquad
          v=2tn+2um-z,
\]
where \(K_{nm}\) is the kernel of \(P_n P_m\), satisfying (U3) by the same derivative bounds. The phase change from the free integrand is given by replacing 1 by
\[
        \exp\big(\mathrm i\phi_n(t,x-z)+\mathrm i\phi_m(u,x-2um)\big).
\]
Here we composed the two translations in the trace of \(P_n P_m\chi_-(A_n/s)P_n P_m\chi_-(A_m/s)\). All integrated kernel products are absolutely bounded by the time and kernel decay. Replace \(x-z\) in the first phase by \(x-z-v\), costing at most \(|v|\|\nabla\phi_n(t)\|_2\) in averaged absolute error. This first phase is now the real argument of \(\beta_n(t,x-2um)\) of (U4). Change \(n\) to \(m\) in that argument at the same base point. Averaged over the pairs with weight \(\sigma\), the absolute mean error is at most \(C\delta\sigma^{3/2}|t|^{3/2}\) by the continuous derivative estimate in (U8) and Cauchy–Schwarz on arcs of length \(O(\sigma)\) with bounded overlap. The two phases then join into a line integral of length in time \(|t+u|\), costing \(C\delta |t+u|\).

Since \(|tn+um|\ge |t+u|/2\) for these directions, the kernel integral in \(z\) is bounded by \(C\sigma^2(1+\sigma|t+u|)^{-5}\) in absolute values, with another factor \(C/\sigma\) when including \(|v|\). Integrate in \(u\) first as in (U9), bounding \(|w_s(u)|\le C_a s\). By (U8) the result summed over pairs and integrated in \(t\) is at most
\[
 C_a s\left(\delta/\sigma+
       \frac{\delta}{\sigma}(\sqrt{\sigma/s}+\sigma^{3/2}/s)
                      +\delta\sigma^{3/2}/s^{3/2}\right)=o(s).
\]
This proves (D3).

In particular for \(0<\mu<1\),
\[
 \begin{split}
    \tau(\mathbf1_{[1-\mu,1]}(K_a))
        &\ge \tau(K_a)-\mu^{-1}\tau(K_a-K_a^2),\\
    \tau(\mathbf1_{[\mu,1]}(K_a))
        &\le \tau(K_a)+\mu^{-1}\tau(K_a-K_a^2).
 \end{split}                                                     \tag{D4}
\]
These follow pointwise on each eigenvalue in \([0,1]\). The counts are the same for \(Q_a T^*T Q_a\) by applying \(T Q_a\) and its adjoint between positive eigenspaces. The operators are compact on almost every fiber as in (U9).


## 3. Transfer of the count (proved)

We state explicitly the consequence of the residual estimates we need. Suppose \(v\) is a prescribed linear image of an input vector \(f\) in each fiber, with \(v\) in the physical domain, and
\[
        \|v\|+\|\mathscr H v\|/s\le C_M\|f\|.
\]
The input may come from any of the spectral subspaces below. Up to removing input subspaces of integrated dimension \(o(s)\), for every remaining \(f\) and for any fixed \(D>1\) specified in advance, we have
\[
 \begin{split}
         \|\mathcal W T^*v\|&\le C'_M\|f\|,\\
  \|Q_D(A T^*v-T^*\mathscr H v)\|
          &\le16s\|v\|+o(s)\|f\|.
 \end{split}                                                     \tag{D5}
\]
We use \(Q_D\) with the same definition as \(Q_a\), and can take \(A\) zero on component 0. The constant \(C'_M\) is independent of \(D\).

Indeed put \(y=\mathcal W T^*v,\ z=\mathscr H v/s\). In (9) of [sharp.md](sharp.md) replace \(T f\) by \(z\). Apply the dimension argument of (4) to the same products on inputs \(y,z\), pulling back through the given maps. The high terms of (8) tend to zero on unit inputs as in §4 there, since
\[
     \|\Pi_U^w T_w^*v\|\lesssim
         (s\|z\|+(\delta+w^2)\|v\|)/\sigma
\]
and the sum of their coefficients is \(O(\sqrt U)\). For \(H\le R,\ R>1\), use (9) with the factor \(H^{\theta_c}/(sR)\). The source term without corrections now costs \(H^{\theta_c}\|z\|/R\), still summable. The curvature terms cost \(O(\|v\|)\) in sum, and all negligible errors together are \(o(1)(\|y\|+\|z\|)\). Thus (8) gives the first bound.

Use (9) again at \(H=1\), where \(w=\sigma\), for the finitely many \(R\le 2D\), including \(R=1\). Its errors after multiplication by any fixed \(R\)-dependent factors are still negligible, so by the first bound they cost \(o(s)\|f\|\) together in the unscaled identity. The only retained residual term for all these \(R\) is the projection of a single operator applied to \(v\), with entries \(|D_x-m|^2P_m v\). This is the unmodified curvature term identified directly after (I3) of [interaction.md](interaction.md). Its norm before projection is at most \(16s\|v\|\) by the sum of squared cutoffs. Thus projecting to \(Q_D\) gives the second bound. This argument uses the same negligible families as the first bound, so in particular \(C'_M\) is chosen before \(D\).

Write \(L_g=\mathbf1_{[-g,g]}(\mathscr H)\) on the physical space. Its rank on each fiber is finite. For example on its range the free quadratic form \(|D_x|^2\) is bounded by \(1+g+\delta\), so projection onto free momenta of squared length at most 3 is injective. All the counts used here are measurable, using bounded pointwise approximation of interval projections and the trace convention of [universal.md](universal.md). For \(\mathscr H\), measurability also follows from the resolvent series at sufficiently large imaginary parameter and the spectral multiplication representation, or from the resolvent argument in §4 below.

Fix \(0<\mu<1/4\) and take \(M>200/\mu\).

**Lower count.** Take \(a=(1-\mu)M\). In the spectral subspace of \(Q_a T^* T Q_a\) for \([1-\mu/2,1]\), impose \(L_g T f=0\), losing at most the rank of \(L_g\). Set \(v=s\mathscr H^{-1}(1-L_g)T f\), where the inverse means inversion on the complementary spectral set. Thus \(\mathscr H v=sT f\) and \(\|v\|\le\|f\|/M\). If there were a remaining unit vector after the further exclusions in (D5) with \(D=a\), then
\[
  1-\mu/2\le\|Q_a T^*T f\|
          \le (a+16)\|v\|+o(1)
          \le 1-\mu+16/M+o(1),
\]
which is impossible. This argument is fiberwise with integrated upper bounds for all excluded dimensions. Hence by (D3)–(D4)
\[
       \tau(L_g)\ \ge\ \frac{(1-\mu)g}{2\pi}
                                -O(s/\mu)-o(s).                 \tag{D6}
\]

**Upper count.** Apply (D5) with \(f=v\) in the range of \(L_g\), \(C_M=1+M\). For unit vectors outside the exclusions,
\[
 \|(I-Q_D)T^*v\|\lesssim C'_M D^{-\theta}
\]
for any fixed large \(D\) and sufficiently small \(\sigma\), by the first bound in (D5) and the weights (3) of [sharp.md](sharp.md), including component 0. Take \(a=(1+\mu)M\) and \(D>a\). By the second bound in (D5),
\[
        \|(Q_D-Q_a)T^*v\|
                    \le\frac{M+16+o(1)}{(1+\mu)M}.
\]
Since \(\|T^*v\|=1\) and \(1-((1+16/M)/(1+\mu))^2>\mu/2\), choosing \(D\) sufficiently large now gives
\(\langle v,K_a v\rangle\ge\mu/3\).
By dimension the remaining space has rank at most that of \(\mathbf1_{[\mu/3,1]}(K_a)\). Thus (D3)–(D4) give
\[
       \tau(L_g)\ \le\ \frac{(1+\mu)g}{2\pi}
                                +O(s/\mu)+o(s).                 \tag{D7}
\]
In (D6)–(D7) the \(O\) constants are absolute from (D3)–(D4). Divide by \(g\), take the original limit at fixed \(\mu,M,D\), then let \(M\) tend to infinity and \(\mu\) to zero. This proves (D1).


## 4. Density change and a nonperiodic consequence (proved)

For completeness, in the periodic fibers use Fourier coordinates \(k+q\) and the domain of the multiplier \(|k+q|^2\). The scalar operator \(T_{\rm sc}\) is self-adjoint for the weighted inner product with weight \(\rho=1-V\) by the adjoint argument of [NOTES.md](NOTES.md) §1.1 with Fourier series. The inverses of \(\mathscr H+2=|D_x|^2+1+V\) and \(T_{\rm sc}+1\) are compact and measurable in \(k\). Indeed the latter is \((|D_x|^2+1-V)^{-1}\rho\), and both follow by the convergent geometric series with free inverse \((|D_x|^2+1)^{-1}\) and multiplication by \(\pm V\). The free inverse is compact by truncation to finitely many \(q\)'s. For either operator, interval projections on bounded energies are interval projections of the corresponding bounded inverse. They are measurable by bounded pointwise approximation with polynomials on a compact interval, first approximating the indicator by bounded continuous functions. For the latter functions one can after rescaling use averages of the function at \(j/n\) with binomial probabilities of parameters \(n,x\), converging uniformly by uniform continuity and variance at most \(1/(4n)\). These projections are finite rank by compactness since the corresponding inverse eigenvalues stay away from zero. These arguments use the spectral representation in §1.1.

The number of eigenvalues at most \(b\) for either a bounded below fiber operator or its shift is the largest dimension of a subspace of the domain on which its quadratic form minus \(b\) times the squared norm is nonpositive. This follows by intersecting with the complementary spectral subspace, and the same argument uses strict negativity for counts strictly below \(b\). The form for \(T_{\rm sc}-1\) in its own inner product is exactly that of \(\mathscr H\) in the ordinary inner product. Hence the number for \(T_{\rm sc}-1\) in \([-g,g]\) lies between the counts for \(\mathscr H\) in the two windows with radii \(g(1-\delta),g(1+\delta)\). Apply the preceding dimension argument at \(b=g\) and \(b=-g\), subtracting the count strictly below the latter endpoint, and use \(1-\delta\le\rho\le1+\delta\). This proves the scalar version of (D1).

Finally, if (D2) fails along a sequence, take \(g=\operatorname{dist}(0,\sigma(\mathscr H))\) with \(g/\delta^{4/3}\to\infty\). We have \(g\le\delta\) by the cutoff plane wave at unit momentum. Repeat \(V\) from a square of side \(L\) periodically, with \(L\to\infty\) so fast that \(g\sqrt L\to\infty\). By (D1) for the periodic operator and radius \(g/2\), some fiber has at least \(c g L^2\) orthonormal states in this window, for absolute \(c>0\), because the reciprocal square has measure \(1/L^2\) in the trace convention.

Use ordinary physical \(L^2\) norms on the square for these quasiperiodic functions. On this spectral subspace \(\|\Delta u\|\le(1+\delta+g/2)\|u\|\), so
\[
      \|u\|_\infty\lesssim\|u\|.
\]
Indeed use Fourier Cauchy–Schwarz with normalized waves \(L^{-1}e^{\mathrm i p\cdot x}\) and \(L^{-2}\sum_{p\in k+(2\pi/L)\mathbb Z^2}(1+|p|^2)^{-2}=O(1)\). This sum bound follows by comparing to the integral over the squares about each \(p\), on which the summands vary by bounded factors. Thus at every point the sum of squared moduli of an orthonormal basis of the subspace is bounded by an absolute constant, by taking the supremum over unit coefficient vectors. The sum of their masses in a boundary strip of width \(\sqrt L\) is \(O(L^{3/2})\). One unit vector has strip mass \(O(1/(g\sqrt L))=o(1)\).

Multiply this function by a smooth cutoff in \([0,1]\) supported inside the square, equal to one outside the strip within the square, with derivatives through second order bounded by \(C_j L^{-j/2}\). For instance multiply fixed one-variable cutoffs in the four scaled distances to the edges. Extend by zero. Its norm is \(1-o(1)\), and for the original nonperiodic \(\mathscr H\) the norm of the residual at zero is at most
\[
          g/2+O(L^{-1/2})=g/2+o(g),
\]
by the product rule and \(\|\nabla u\|^2\le\|u\|\|\Delta u\|\). This contradicts spectral distance \(g\), proving (D2).

**Numerical.** [density.py](scripts/density.py) with [output](output/density.txt) checks the free first and second traces, the joining of the two different phases and angular error scales, the dimension comparisons, the density change and the square cutoff estimates on small cases. The tests for the analytic bounds imported from the sharp upper proof are listed in the corresponding files.
