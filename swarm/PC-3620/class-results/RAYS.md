# A slowly varying background with unrestricted backscattering

**Theorem 14 (proved).** Use the 3D conventions of [NOTES.md](NOTES.md) for either problem. Let \(0<\delta\le1/2,\ K\ge1,\ a=\delta^{3/2},\ Y=\log(2/\delta)\). Decompose the normalized profile as \(V=U+W\), periodic for the same lattice, with \(U\) real of class \(C^{120}\) and
\[
      \|\partial^\lambda U\|_\infty\le K a^{|\lambda|}
                     \qquad(0\le|\lambda|\le120).
\]
There is **no** directional hypothesis. With the value at zero taken by continuity put
\[
  Z^2=\sum_q\left[\min(\delta^{-2}, |q|^{-1})
                     +\delta^{-2}\min(1,(a/|q|)^8)\right]|\widehat W(q)|^2 .
\]
Then
\[
                      w\le C(K)\delta^2Y^6(1+Z^2).                    \tag{R1}
\]
One explicit, very conservative choice is \(C(K)=M_{1000}\) where \(M_0=10^{10000}(1+K)\), \(M_{j+1}=M_j^{100000}\).

Thus one can superimpose arbitrary bounded fast structure at \(|q|\ge h\) for **any** fixed \(h>0\), since its contribution to \(Z^2\) is at most \((h^{-1}+h^{-8})\|W\|_2^2\). More generally at lengths \(\ge\delta^{10/7}\) the displayed weight is at most \(2/|q|\). In particular it allows order-one power spread over the entire annulus about length 2. The slow term can have order-one power in a ball of radius \(a\) or \(K_1 a\) for any fixed \(K_1\), provided it has a uniform supremum bound. Indeed applying a rescaled smooth Fourier cutoff equal to 1 on that ball gives the derivative hypothesis with enlarged \(K\), by the kernel estimate in F.2 of [CONES.md](CONES.md) applied to the differentiated symbol. For each derivative the finite constant can be taken as \(10^8\) times the maximum of derivatives through order 4 of \((i\xi)^\lambda\) times a cutoff equal to 1 on the unit ball and zero outside twice that ball, with the scaling factor \((K_1 a)^{|\lambda|}\) and the supremum norm of \(U\).

**Idea.** Put \(H=-\Delta-1-\delta U\) and use a time representation of its spectral weights on a time interval of length comparable with the reciprocal gap. Up to this time the smallness of the force derivative allows construction of the kernel by a single action between two points. In the product of two kernels at spatial distance \(r\), the terms with *opposite* oscillations have an amplitude varying slowly in space. The other terms oscillate with twice the action at energy zero. Two transverse spatial coordinates give a factor \(1/r\) for their operator norm, exactly what the volume estimate lacks. This permits strong power near backscattering. We supply the short-time construction, including the operator norm and time integration estimates. All claims in R.1–R.7 are **proved**.

## R.1. Conventions and an oscillatory integral estimate

Argue under failure of (R1) and put
\[
 t=w/256,\qquad R=10^6/t.
\]
The elementary estimate \(w\le4\delta\) gives \(\delta<4/M_{1000}\), \(Y>100\), and \(t\ge M_{990}\delta^2\). In particular
\[
   R\le M_{980}^{-1}\delta^{-2},\quad
   \delta a^2(10^4 R)^2\le M_{970}^{-1},\quad
   a^2R\le\delta,\quad a\sqrt{10^4 R}<1.                            \tag{R2}
\]
Constants \(M_j\) used below are bounds on fixed finite differentiations and integrations. To explain the slack, if functions and their normalized derivatives through order 120 are bounded by \(M_j\), a product of up to 200 factors, a composition with maps in up to 20 coordinates, or a reciprocal where the modulus is at least \(M_j^{-1}\) costs at most \(M_{j+1}\) through these orders. This follows by the product rule or multiplying Taylor polynomials, with at most \(10^{5000}\) terms counted with multiplicity per such operation (for the reciprocal use the finite geometric expansion). Only derivatives of the inner map of positive order are needed for composition. Square roots and fixed powers of positive quantities in the same range obey the same bounds for powers of modulus at most 200. Below we allocate whole ranges of indices for iterative estimates and use lower derivative orders as needed. Fixed plateau cutoffs can be made with derivatives below \(M_0\) on unit scales by integrating a normalized \(z^{200}(1-z)^{200}\) on \([0,1]\). All norms on physical space in the proof use ordinary Lebesgue measure, except that a periodic spatial average divides by the cell volume.

We use a trace per volume \(\tau B=(2\pi)^{-3}\int_{\mathcal B}{\rm tr}\,B(k)\,dk\), with \(\mathcal B\) any reciprocal cell and operators in the quasi-periodic cell spaces indexed by \(k\). It gives the integral of a Fourier multiplier over momentum divided by \((2\pi)^3\). For clarity, the decomposition is ordinary Fourier series in translates by the physical lattice. For \(x\) in a cell, transform \(f(x+\gamma)\) in \(\gamma\) by \(\sum_\gamma e^{-ik\cdot\gamma}f(x+\gamma)\), with probability measure on \(\mathcal B\). Parseval gives unitarity and the extension in \(x\) is quasi-periodic. Fourier expansion in that cell gives exactly the ordinary Fourier transform sampled at \(k+\Gamma^*\), up to normalization. This proves the decomposition for \(-\Delta\) with its graph domain and for bounded periodic multiplication. Self-adjointness for \(H\) follows by bounded perturbation, and its bounded spectral functions decompose the same way. For instance this follows first for the inverse off the real axis by solving in the fibres and then by the spectral theorem. Spectral projections onto bounded intervals in each fibre have finite rank by the finite count for the free kinetic energy and the variational principle, or by compactness of its resolvent and the resolvent identity.

The squared Hilbert–Schmidt norm per volume is \(\tau B^* B\). For an integral kernel invariant under joint lattice translations this equals
\[
                 |\Omega|^{-1}\int_\Omega dx\int_{\mathbb R^3}
                                                |B(x,y)|^2\,dy       \tag{R3}
\]
for cell \(\Omega\), using the matrix norm squared in the integrand where appropriate. Indeed the fibre kernel is the Fourier series in translates of the second variable, and Parseval gives the identity. One may first truncate the translating sum and use \(L^2\) convergence. The bilinear version follows by polarization. We use ordinary trace Cauchy–Schwarz on the fibres and then the same inequality for the \(k\) integral. A bounded invariant operator has the same essential fibre norm bound as its space norm. This follows from the decomposition for kernels or multipliers by testing a countable dense family times arbitrary bounded functions of \(k\). Bounded limits preserve the decomposed action. The kernels used below at fixed nonzero time may be interpreted by acting on compactly supported inputs, and the time-integrated kernels will satisfy (R3). Thus the trace arguments can also be done using only the decomposition of the latter and of the exact spectral functions.

Here is an elementary norm estimate used twice. In dimension \(n=2,3\) consider a kernel \(\exp(iS(x,y))A(x,y)\). Suppose the amplitude and derivatives through order 8 are bounded by \(G\). Suppose the derivatives of the real phase of orders 2 through 9 are bounded by \(M\ge2\). Assume also the following separation at unit box centres on the support and its 10-neighborhood
\[
 \begin{split}
 |\nabla_x S(x,y)-\nabla_x S(x,y')|&\ge M^{-1}|y-y'|,\\
 |\nabla_y S(x,y)-\nabla_y S(x',y)|&\ge M^{-1}|x-x'| .
 \end{split}                                                       \tag{R4}
\]
Only pairs in the indicated domain are tested. Then the norm on \(L^2\) is at most \(M_1 M^{100}G\).

To see this, take translates of a real bump supported in \([-1,1]^n\), normalized by the square root of the sum of squared integer translates so that this sum becomes 1. Start with a plateau on \([-.6,.6]^n\). Localize on both sides and take the normalized Fourier bases on cubes of side 4. Localization followed by expansion is an isometry. At centres \(i,j\) and frequency indices \(m,l\), the matrix element is bounded by
\[
  M_0^{100} M^{16}G
  (1+|\nabla_x S(i,j)-\pi m/2|+|\nabla_y S(i,j)+\pi l/2|)^{-8}.
\]
In fact remove the linear part at the centres and integrate by parts in a largest remaining frequency coordinate eight times. The first derivative of the remaining phase is bounded by \(10M\) on the two bumps. The same estimate for small frequencies follows by taking absolute values. For fixed \(i,m\) the first mismatch ranges over a separated set as \(j\) varies by (R4), and for each \(j\) the second ranges over a translate of a fixed lattice. Within distance \(D\ge1\) there are at most \(10^{10} M^3 D^{2n}\) such pairs by packing. Sum dyadically, and reverse roles for the column estimate. The two absolute sum bounds imply the norm bound by Cauchy–Schwarz. This argument uses no global control of first derivatives of \(S\).

## R.2. The classical path and action

We construct a propagator for \(H\). Let \(0<s\le 10^4R\), with endpoints \(y,x\) and time \(s\). Write \(u\in[0,1]\) for time divided by \(s\). The path \(X(u)\) solves
\[
 X=(1-u)y+u x+2\delta s^2\,\mathcal G\nabla U(X),\qquad
 (\mathcal G f)(u)=\int_0^1-\min(u,v)(1-\max(u,v)) f(v)\,dv.          \tag{R5}
\]
Here \(\partial_u^2\mathcal G f=f\) and both endpoint values are zero. The Hamiltonian is \(|p|^2-1-\delta U(x)\), so the physical velocity is \(2p\) and the force is \(\delta\nabla U\). Equation (R5) is a contraction on continuous paths since the Lipschitz constant is at most \(10 K\delta a^2s^2\). In particular the same path up to a time fraction \(u\) is the unique path for that pair of endpoints and elapsed time.

The action is
\[
 S(s,x,y)=\int_0^1\left(\frac{|X'(u)|^2}{4s}
                         +s(1+\delta U(X(u)))\right)du
       =\frac{|x-y|^2}{4s}+s+\delta s\,F(s,x,y).                     \tag{R6}
\]
For all total orders \(m+j\le100\) we have
\[
     \big|\partial_{x,y}^{\,m}(s\partial_s)^j F\big|\le M_{250}a^m.   \tag{R7}
\]
We give the derivative argument since uniformity also at large \(|x-y|/s\) is useful. Work in scaled coordinates \(a x,a y,\log s\) and subtract the linear path from \(a X\), calling the difference \(Z\) temporarily. Then (R5) for \(Z\) has prefactor \(2\delta a^2s^2\) and potential \(U(\cdot/a)\) with derivatives bounded by \(K\). Both \(\mathcal G,\partial_u\mathcal G\) have supremum norm at most 1. Thus
\[
   \left|\partial^{\,m+j} (Z,\partial_u Z)\right|
                    \le M_{2(m+j)+2}\delta a^2 s^2
                              \qquad (m+j\le105)
\]
in those scaled coordinates. Indeed after each differentiation the top derivative of \(Z\) enters the right side linearly with a coefficient operator of norm below \(1/2\). Invert by the geometric series. All other terms are products of lower derivatives, derivatives of the scaled linear path of positive order (bounded by 1), and scaled potential derivatives, with the prefactor or its log derivatives. The product bounds in R.1 give the indicated induction, including differentiation of \(\mathcal G\) in \(u\) after solving for the derivative of \(Z\). Existence of the derivatives follows by difference quotients using the same inverse at each step, starting with the Lipschitz bound from the contraction. The cross term in the kinetic integral in (R6) vanishes by the endpoints. Hence \(F\) consists of the average of \(U(X)\) and the integral of \(|\partial_u Z|^2/(4\delta a^2s^2)\). This proves (R7).

The action is symmetric in \(x,y\) by reversal of the path. Variation in endpoints and time gives
\[
 \nabla_x S=X'(1)/(2s),\qquad \nabla_y S=-X'(0)/(2s),\qquad
               S_s+|\nabla_x S|^2-1-\delta U(x)=0.                   \tag{R8}
\]
In fact integration by parts kills the interior path variation by (R5). Differentiating the explicit \(s\) dependence leaves the negative of the energy averaged along the path, which is constant by the equation of motion. The subscript \(s\) in \(S_s\) is an ordinary time derivative.

## R.3. Propagator and its error

For \(s>0\) use the kernel
\[
  K_s(x,y)=(4\pi i s)^{-3/2} e^{iS(s,x,y)}
                      \sum_{j=0}^{5} A_j(s,x,y),
 \qquad A_0=\det(-2s\,\partial_x\partial_y S)^{1/2},                 \tag{R9}
\]
with the free branch \(i^{-3/2}=e^{-3\pi i/4}\) and positive square root for \(A_0\). The matrix in the determinant differs from \(I\) by at most \(10M_{250}\delta a^2s^2\) in norm. Set
\[
  A_{j+1}(s,x,y)=i s A_0(s,x,y)
                \int_0^1 \frac{\Delta_x A_j}{A_0}(us,X(u),y)\,du
                      \quad(0\le j<5).
\]
For \(m+l\le 70\) the following bounds suffice
\[
 \begin{split}
  |\partial_{x,y}^{\,m}(s\partial_s)^l(A_0-1)|&\le
                          M_{300}\delta a^2s^2\, a^m,\\
  |\partial_{x,y}^{\,m}(s\partial_s)^l A_j|&\le
                          M_{400}(s a^2)^j a^m,\qquad 1\le j\le5 .
 \end{split}                                                       \tag{R10}
\]
The first follows through order 90 from (R7). For the others, each recursion loses two derivatives and gains \(s a^2\). Composition with the scaled path has bounded positive-order derivatives as in R.2, and \(\log(us)\) has derivative 1 in \(\log s\) for \(u>0\). Apply the product and composition bounds of R.1 under the integral, allowing 10 indices beyond \(300\) for each recursion. This also justifies differentiation at the integrable endpoint by domination.

The transport operator for the amplitude is
\[
      L=\partial_s+2\nabla_x S\cdot\nabla_x+
                                    \Delta_x S-\frac{3}{2s}.
\]
Differentiating (R8) in \(y\) shows that \(\partial_y S\) is constant along the characteristics, which are the paths (R5) by (R8) and uniqueness for prefixes. Its derivative in \(x\) has material derivative given by multiplication by \(-2\partial_x^2 S\) on the spatial index. Differentiating the determinant, \(L A_0=0\). Differentiating the time integral along these same paths gives \(L A_{j+1}=i\Delta_x A_j\). Consequently \((i\partial_s-H)K_s\) has exactly the kernel (R9) with sum replaced by \(\Delta_x A_5\), by the product rule.

For negative times take the pointwise complex conjugate at positive \(|s|\). This uses real \(U\). For both signs and \(0<|s|\le R\),
\[
 \begin{split}
       \|K_s\| &\le M_{410},\\
       \|(i\partial_s-H)K_s\| &\le M_{410} a^2(|s|a^2)^5,\\
       \|K_s-e^{-isH}\|&\le M_{411}(|s|a^2)^6 .                      \tag{R11}
 \end{split}
\]
For the first two bounds dilate \(x,y\) by \(\sqrt{|s|}\), conjugating isometrically on both spaces. The prefactor becomes constant. The scaled phase has derivatives of orders 2 through 9 bounded by \(M_{260}\), by (R6)–(R7) and \(a\sqrt{|s|}<1\). Its mixed Hessian is within .01 of \(\mp I/2\) in norm, giving (R4) by integration along line segments. The amplitude bounds follow from (R10). Apply R.1.

For the last bound one can use the equation in weak form. First \(K_s\to I\) weakly at 0. The free kernel has this property by Fourier transform (the Gaussian integral with positive damping followed by its limit gives the above free branch). In the difference the extra factor \(e^{i\delta s F}\sum A_j-1\) has derivatives through order 8 bounded in the scaled coordinates by \(M_{405}(\delta|s|+\delta a^2s^2+|s|a^2)\) for \(|s|\le1\), by (R7),(R10). Use the free phase and R.1. Against compactly supported smooth tests, the kernel equation and differentiation away from zero are literal. The bounds already shown extend the integrated identity to input in \(L^2\) and test vectors in the free graph domain by density. This density follows by smoothing and cutting off, using the product rule through two derivatives. Now test against a freely evolving test for the full operator \(H\), namely a vector of the form \(e^{-isH}g\) with \(g\) in its graph domain. It is graph-continuous and differentiable in \(L^2\) by the spectral theorem. The product rule for the pairing follows by integrating first against piecewise linear interpolants in time and passing to the limit. This gives the integral of the defect with unitary factors and proves the last bound. No convergence of an asymptotic series is needed.

## R.4. Spectral weights

Write \({\rm sinc}(z)=\sin z/z\) with value 1 at zero. Use
\[
 b(z)=2\,{\rm sinc}^{64}(z/16),\qquad
 g(z)=(1-z^2){\rm sinc}^{64}(2z).
\]
Thus \(b\ge{\bf1}_{[-1,1]}\) by \({\rm sinc}(z)\ge1-z^2/6\) near zero, and \(g\le{\bf1}_{(-1,1)}\). Each has a representation \(f(z)=\int e^{-i\sigma z}\rho_f(\sigma)d\sigma\) with \(\rho_f\) supported in \([-128,128]\) and bounded through 55 derivatives by \(M_0\). Indeed take 64 convolutions of the normalized constant densities on \([-1/16,1/16]\) or \([-2,2]\), multiplying by 2 or adding the second derivative, respectively. A derivative on a single box gives a signed pair of point masses of total variation at most 16, and at least two undifferentiated boxes suffice for continuity.

For \(t/8\le L\le 1\) define
\[
       B_L=f(H/L),\qquad \widetilde B_L=L\int\rho_f(Ls)K_s\,ds .
\]
We specify \(f\) when needed. Since \(128/L\le R\), (R11) and time integration by parts give
\[
   \|(1-\Delta)(\widetilde B_L-B_L)\|\le M_{420}\delta^6,\qquad
   \tau|\widetilde B_L-B_L|^2\le M_{430}\delta^{12}.                  \tag{R12}
\]
In detail, the undifferentiated difference costs \(M_{415}\delta^6\) by \(Ra^2\le\delta\). For \(H\) times the difference, integrate \(i\partial_s\) onto the time cutoff at a cost \(M_{416} L\delta^6\) and include the integrated defect at cost at most \(M_{416}a^2\delta^5\). The calculation on the graph tests in R.3 gives the domain assertion by self-adjointness. Now \(1-\Delta=H+2+\delta U\), and \(\tau(1-\Delta)^{-2}<1\) by radial integration, proving both estimates. Also \(\tau|B_L|^2\le M_2\) by the bound on \((1-\Delta)B_L\) from the same identity and the explicit functions. Here \(|B|^2=B^*B\). In particular replacing both factors in \(\tau B_L W B_J W\) by the tilded operators costs at most \(M_{440}\delta^6\), by trace Cauchy–Schwarz and \(\|W\|_\infty\le 1+K\).

Let \(\chi=\chi(D)\), \(D=-i\nabla\), be a smooth real radial multiplier between 0 and 1, equal to 1 for \(||p|^2-1|\le .1\) and zero beyond .25. Use the cutoffs of R.1. The following estimate provides the lower count
\[
        \tau\big(\chi^2\,{\bf1}_{|H|<L}\big)\ge10^{-5} L ,
                   \qquad L=t/8.                                   \tag{R13}
\]
Indeed use \(g\) as a minorant. By (R12) replacing \(B_L\) by its approximation after the \(\chi^2\) costs at most \(M_{440}\delta^6\) in this trace. The difference between the approximating kernel and its free version is bounded pointwise by
\[
              M_{450} L\int_0^R s^{-3/2}\min(1,\delta s)\,ds
                                       \le 4M_{450} L\sqrt\delta .
\]
For \(\delta s\le1\) use (R6),(R7),(R10), with \(\delta a^2s^2+sa^2\le 2\delta s\). At larger times use the absolute amplitude bound. This argument for the difference is absolutely integrable at zero. Pair with the inverse Fourier kernel of \(\chi^2\), whose \(L^1\) norm is at most \(M_2\) by four integrations by parts. The trace identity follows from (R3), or first pairing at times bounded away from zero and then using the integrable bound on the difference. For the free trace in question one has
\[
 (2\pi)^{-3}\int\chi(p)^2 g((|p|^2-1)/L)\,dp\ge 10^{-4}L .
\]
Change to \(z=(|p|^2-1)/L\), giving density \(2\pi L\sqrt{1+Lz}\) before the factor \((2\pi)^{-3}\). On \(|z|\le1/16\) the integrand \(g\) exceeds \(1/2\) by the elementary sinc bound. The negative tail for \(|z|\ge1\) has modulus at most \(2^{-64}|z|^{-62}\), and the radial factor on the cutoff is below 2. This proves the free bound and then (R13) by (R2) and the smallness of \(\delta\).

## R.5. Kernel of a time-integrated weight

Here and in the next section use \(f=b\), and abbreviate \(d=|x-y|\). The assertions are for the kernel \(K_L(x,y)\) of \(\widetilde B_L\). For \(0<d\le1\) there is the bound
\[
                         |K_L(x,y)|\le M_{500} L/d .                \tag{R14}
\]
For \(d\ge 1\) on an annulus \(r/2\le d\le 2r\), \(r\) a power of two, the kernel is a sum
\[
 K_L(x,y)=\frac Lr\left(e^{i\phi(x,y)}c_{+,L}(x,y)
                          +e^{-i\phi(x,y)}c_{-,L}(x,y)\right)
                          +E_L(x,y),                               \tag{R15}
\]
where
\[
 \begin{split}
 |E_L|&\le M_{600} L d^{-6},\\
 |\partial_{x,y}^{\,m}c_{\pm,L}|&\le M_{600}(a+1/r)^m
                                         \qquad(0\le m\le 10).
 \end{split}
\]
The amplitudes may be taken zero if \(r>10^4/L\) (and zero whenever \(r>10R\)). The phase is independent of \(L\), is symmetric in \(x,y\), and on the needed annuli satisfies
\[
 \begin{split}
   \left\|\partial_x\partial_y\phi+
         (I-nn^{\mathsf T})/d\right\|&\le 10^{-5}/d,\qquad
                                n=(x-y)/d,\\
   |\partial_{x,y}^{\,m}\phi|&\le M_{550} r^{-m/2}\qquad(2\le m\le10).
 \end{split}                                                       \tag{R16}
\]
One may enlarge the annuli by a factor 2 in the estimates for \(\phi\). The first term of (R15) always uses the same phase even for different cutoffs or different \(r\)'s.

**Time intervals away from the critical time.** Consider positive times first. Split by a smooth function of \(s/d\) equal to 1 on \([.35,.7]\) and supported in \([1/4,1]\). In the remaining part on each dyadic time interval \(s\asymp u\) the phase satisfies
\[
    |s S_s|\ge .05(s+d^2/s),\qquad
    |(s\partial_s)^j S|\le M_{260}(s+d^2/s)\quad(1\le j\le 12).
\]
Indeed differentiate (R6), using (R7) and \(\delta M_{250}\ll1\). Split into intervals \([u/2,2u]\) by consecutive differences of a plateau cutoff. All log derivatives of the time amplitudes through order 10 after removal of \(s^{-3/2}\) cost at most \(M_{410}\), by (R10) and the support \(Ls\le128\). Integrating by parts eight times in \(\log s\), or taking absolute values, bounds each contribution by
\[
              M_{470} L u^{-1/2}\min(1,(u+d^2/u)^{-8}).
\]
For \(d\le1\), sum by separating at \(u=d^2\), giving (R14) for this part. For \(d\ge1\) split at \(u=d\) and sum two geometric progressions to get \(M_{480} L d^{-8-1/2}\). At \(d\le1\) the part with \(s\asymp d\) costs at most \(M_{470} L d^{-1/2}\) by absolute values. These estimates justify the kernel identities at nonzero distance. They also identify the operator kernel across \(x=y\) because the sum of the bounds on the individual smooth time pieces is locally integrable there, and the omitted time interval near zero tends to zero in operator norm by (R11).

**The critical time and its phase.** The part with \(s\asymp d\) for \(d\ge1\) is needed only when \(d/4\le128/L\). In that case \(r\le1024/L\) and \(r\le 10R\). On the enlarged annuli set \(s=r v\), let \(h_r=a+1/r\), and write
\[
 P(v,x,y)=S(rv,x,y)/r
         =v+d^2/(4r^2v)+\delta v F(rv,x,y).
\]
Use \(v\in[1/32,8]\). Whenever the cutoff is relevant we have \(d/r\in[1/4,4]\) on the enlarged set. The equation \(P_v=0\) has a unique solution \(v_0\) near \(d/(2r)\) in this interval, since the free second derivative is \((d/r)^2/(2v^3)\ge 1/16384\) there and the endpoint derivatives have strict opposite signs. The perturbed second derivative remains at least \(1/40000\). The time \(s_0=r v_0\) is independent of \(r\), as \(S_s\) is strictly increasing on the whole interval \(d/4\le s\le d\) by the same calculation and this is where the zero lies. Define \(\phi=S(s_0,x,y)\).

Here are derivative details. By (R7), \(P\) and its displayed free part have derivatives bounded by \(M_{270}h_r^m\) when there are \(m\) spatial derivatives and the total order in space and \(v\) is at most 60. For their difference include the extra factor \(\delta\). Thus \(v_0-d/(2r)\) is \(O(M_{510}\delta)\) with \(m\) spatial derivatives bounded by \(M_{510}\delta h_r^m\) for \(m\le 12\). To check this insert a coefficient \(b_0\in[0,\delta]\) in place of \(\delta\) in the last term of \(P\), keeping \(F\) fixed. Differentiate the zero equation in \(x,y,b_0\) through order 13, each time isolating the top derivative times \(P_{vv}\). Normalizing each spatial derivative by \(h_r\), the lower-order terms are bounded by the product bounds in R.1, using at most five indices per iteration starting at 280. Integrate the \(b_0\) derivative. The same composition argument applied to \(rP(v_0)\) gives
\[
       |\partial_{x,y}^{\,m}(\phi-d)|\le M_{530}\delta r h_r^m
                                                    \quad(m\le 10).
\]
Since \(\delta r^2 h_r^2\le2\delta(1+a^2r^2)\) is small by (R2) and \(h_r\le 2/\sqrt r\), this proves (R16), using the explicit derivatives of \(d\).

**Amplitude.** In the time integral with the cutoff in \(s/d\), put \(\sigma=\sqrt r\,(v-v_0)\). After removing \(L e^{i\phi}/r\) the amplitude is an integral in \(\sigma\) with real phase
\[
          G=r[P(v_0+\sigma/\sqrt r)-P(v_0)].
\]
All nonexponential factors and their derivatives through 40 total orders in \(\sigma,x,y\) are bounded by \(M_{540}h_r^m\) for \(m\le10\) spatial derivatives, taking spatial derivatives at fixed \(\sigma\). This follows from the time support, \(Lr\le1024\), (R10), and the bounds for \(v_0\). The factor \(s^{-3/2} ds\) here gives \(v^{-3/2}d\sigma/r\). Functions with the time cutoff are extended by zero. On this support \(|G_\sigma|\ge|\sigma|/40000\), and for \(j+m\le40,\ m\le10\),
\[
            |\partial_\sigma^j\partial_{x,y}^m G|
               \le M_{550}h_r^m(1+|\sigma|)^{\max(2-j,0)} .
\]
For \(j=0,1\) use Taylor's formula in \(v\) about \(v_0\) and the identity \(P_v(v_0)=0\) before taking spatial derivatives, and for larger \(j\) differentiate directly. The segment of \(v\)'s involved stays in the stated interval.

After at most ten spatial derivatives, strip off \(e^{iG}\). The remaining amplitude with its first 24 \(\sigma\) derivatives is bounded by \(M_{560}h_r^m(1+|\sigma|)^{20}\). Outside \(|\sigma|\le1\) integrate 24 times by parts with a smooth transition by \(|\sigma|=2\). Each factor \(1/G_\sigma\) with its required derivatives on the support is bounded by \(M_{565}/|\sigma|\), by the derivative bounds just proved. The resulting tail is integrable with bound \(M_{590}h_r^m\). A direct bound applies within \(|\sigma|\le2\). This proves (R15) for positive time. Negative time supplies the opposite phase by conjugation. In particular using (R14),(R15) in (R3) gives
\[
        \tau|\widetilde B_L|^2\le M_{610}L,\qquad
                           \tau{\bf1}_{|H|\le L}\le M_{620} L,       \tag{R17}
\]
since the integral of \(L^2/d^2\) up to distance \(2\cdot10^4/L\) costs \(O(L)\), and \(B_L^2\) majorizes the projection, with (R12) for the error.

## R.6. The paired estimate

For \(L,J\in[t/8,1]\) use \(b\) for both. We claim
\[
     0\le \tau B_L W B_J W\le M_{700} L J Y^2(1+Z^2).               \tag{R18}
\]
Positivity follows by writing the trace as a squared norm, since the \(B\)'s are positive. Replacing the \(B\)'s by \(\widetilde B\)'s costs at most \(M_{440}\delta^6\le LJ\). By (R3) we need the periodic average in \(x\) of
\[
       \int_{\mathbb R^3} W(x)K_L(x,y) W(y) K_J(y,x)\,dy .
\]
For \(d\le2\) use (R14)–(R15) and integrate absolutely. Away from this range any term involving \(E_L\) or \(E_J\) also costs at most \(M_{620} LJ\) after integration, since \(W\) is bounded. Use a smooth dyadic partition for \(d\ge1\), at radii \(r=2^j,\ j\ge0\), with a smooth transition to the small-distance part. Use differences of plateau cutoffs supported where \(r/2\le d\le2r\) and derivative costs \(M_0 r^{-m}\). The remaining nonzero terms have \(r\le10R\). There are at most \(10Y\) annuli. Dividing out \(LJ\) we have on each one kernels of the form
\[
           r^{-2}\exp(i\ell\phi(x,y))\,A(x,y),\qquad
  \ell=-2,0,2,\qquad |\partial_{x,y}^{\,m} A|\le M_{625} h_r^m
                                      \quad (m\le10),                \tag{R19}
\]
by symmetry of \(\phi\).

**Oscillating terms.** For \(\ell=\pm2\) the operator norm on the full space is at most \(M_{650}\). For \(r\le10^{16}\) this follows even from absolute row and column integrals, bounded by \(M_{630} r\). Otherwise split space into full cubes of side \(10^{-4}r\). Each cube has at most \(10^{16}\) contributing partners, by the support. For each pair use the unit vector between their centres as the longitudinal direction. At fixed longitudinal coordinates, the two-dimensional transverse mixed Hessian of \(\ell\phi\), multiplied by \(r\), differs by at most .1 from the scalar matrix \(-\ell r I/d_0\), with \(d_0\) the distance of the centres. Indeed all displacements on the two cubes and their \(20\sqrt r\) neighborhoods are within \(10^{-3}r\) of the centre displacement, and (R16) applies. The entire transverse segments in the corresponding enlarged boxes obey this estimate. With transverse coordinates dilated by \(\sqrt r\), the phase thus satisfies (R4) and the higher derivative bounds of R.1 with \(M=M_{560}\). The amplitude without \(r^{-2}\) has the required bounds since \(\sqrt r\, h_r\le 2\). To use the smooth amplitude on the cubes, first include smooth cutoffs equal to 1 on them and vanishing within an extra \(10^{-5}r\) in each coordinate, and restrict the output and input afterwards. The same Hessian estimate holds there with room to spare. The transverse operator therefore costs at most \(M_{640}/r\), accounting for the two-dimensional Jacobian \(r\) and the \(r^{-2}\). The two remaining longitudinal intervals have lengths at most \(r\). Cauchy–Schwarz in each gives the bound \(M_{640}\) per cube pair. Sum by the row and column counts on cubes.

This norm estimate bounds the periodic pairing by \(M_{650}\|W\|_2^2\) with normalized cell norm. Indeed truncate both factors \(W\) on growing unions of translated cells, taking integer boxes in lattice coordinates. For fixed lattice and fixed \(r\) the proportion lost near the boundary tends to zero, by the finite distance support and the absolute kernel bounds. Dividing the pairing by the volume and taking the limit gives the stated estimate.

**Nonoscillating term.** For \(\ell=0\) write \(N_r\) for the integral operator of (R19) acting on periodic functions. It has norm at most \(M_{630}r\) by absolute row and column integration, which also applies to the periodized kernel. Differentiating four times in either variable costs an additional factor \(M_{630}h_r^4\), and we may do this in both variables simultaneously. Split \(W\) into dyadic Fourier groups with outer radii \(u=\delta^2,2\delta^2,\ldots\) stopping with a group containing all \(|q|>1\). More precisely one may use the first outer radius \(\ge1\) for the whole last group, with its lower bound \(u/2\). The lowest group includes zero. There are at most \(10Y\) groups. On a group other than the first write \(W_u=\Delta^2 F_u\) with \(\|F_u\|_2\le(2/u)^4\|W_u\|_2\). Integrating by parts where favorable, on either or both sides, gives
\[
  |\langle W,N_r W\rangle|
   \le M_{640}Y\sum_u r\min(1,(h_r/u)^8)\|W_u\|_2^2 .
\]
Here we used Cauchy–Schwarz on the sum of group norms with factors \(\min(1,(h_r/u)^4)\). The first factor is 1 since \(a\ge\delta^2\). These identities hold by approximation by finite Fourier sums. The last unbounded group may instead be split into all further dyadic groups. For clarity we keep the single last group and bound its coefficient by a constant, since \(r(a+1/r)^8\le 2^8(1+10Ra^8)\). For the other groups
\[
       r\min(1,(h_r/u)^8)
          \le 2^8\left[\min(\delta^{-2},1/u)
                            +\delta^{-2}\min(1,(a/u)^8)\right],
\]
by \(r\le10R\le\delta^{-2}\) and \(r\min(1,(ru)^{-8})\le1/u\). The weight on the right at \(u\) is at most that at the actual Fourier length in the group. This proves (R18), adding the \(O(Y)\) annuli and absorbing the bounded \(L^2\) norm by the constant.

We record the consequence for the scalar operator on all momenta
\[
  R_H=(|H|+t)^{-1/2},\qquad
               \tau | R_H W R_H |^2\le M_{710}Y^4(1+Z^2).            \tag{R20}
\]
Indeed split energies of modulus at most 1 into dyadic pieces with outer labels \(t,2t,\ldots,1\), cutting the final label to 1. Include \([0,t]\) first. Squared weights cost at most \(2/L\) in each. In the squared norm add the blocks and majorize each of the two projections by \(B_L,B_J\) from (R18). Monotonicity in each follows by taking the trace against a positive matrix. There are at most \((4Y)^2\) pairs. For cross terms with \(|H|>1\) on one side use \(R_H\le1\) there, \(\|W\|_\infty\le 1+K\), and (R17) on the other. With both ends above 1 the fourth power of the high weight has trace at most \(M_4\), using the norm of \((1-\Delta){\bf1}_{|H|>1}R_H^2\) and \(\tau(1-\Delta)^{-2}<1\). The needed bound follows by trace Cauchy–Schwarz applied to \(R_{\rm high}^2 W R_{\rm high}^2 W\), where \(R_{\rm high}={\bf1}_{|H|>1}R_H\). This establishes (R20). Tensoring with the three-dimensional identity only multiplies the squared norm by 3.

## R.7. Spectral count and assembly

Keep the shell \(||p|^2-1|\le1/2\) in each fibre. Denote its isometric embedding by \(J_0\), keeping all scalar modes there or the two transverse components at each momentum in the vector case. Put
\[
    H_s=J_0^* H J_0,\qquad R_s=(|H_s|+t)^{-1/2},\qquad T=\chi J_0 .
\]
Here the subscript on \(H_s,R_s\) designates the slow part on the shell. Time no longer occurs. In the vector case \(H\) acts componentwise. Write \(P(p)=I\) for scalar or \(I-\hat p\hat p^{\mathsf T}\) for vector, so \(TT^*=\chi^2 P(D)\) (the value at zero momentum is immaterial).

We have
\[
    \|H T-T H_s\|\le M_{20}\delta a=:\epsilon,\qquad
          \|(|H|+t)^{1/2} T R_s\|\le 10\sqrt{Y}.                      \tag{R21}
\]
Indeed the first difference is \(-\delta[U,\chi P(D)]J_0\), bounded by multiplying \(\|\nabla U\|_\infty\) by the integral of the kernel modulus times the displacement. That integral is bounded by \(M_{10}\) by six integrations by parts in the smooth compactly supported multiplier, and the same estimate holds on the fibres by periodization. In particular \(\epsilon<t\). For \(|H_s|\le u,\ t\le u\le 1\) on a vector \(f\), the first bound gives \(\|(|H|+t)Tf\|\le3u\|f\|\). Thus \(\|(|H|+t)^{1/2}Tf\|\le\sqrt{3u}\|f\|\) by Cauchy–Schwarz. Apply this to \(R_s f\) on each of the at most \(4Y\) pieces in the dyadic grouping of R.6, since \(\|H_s\|<1\). Summing by Cauchy–Schwarz gives (R21).

With \(Q={\bf1}_{|H|<t/8}\), \(Q_s={\bf1}_{|H_s|<t}\), we claim
\[
                          \tau Q_s\ge10^{-7}t.                      \tag{R22}
\]
Indeed \(\tau|T^* Q|^2=\nu\tau(\chi^2 Q_{\rm sc})\), where \(\nu=1,2\) for scalar, vector, and \(Q_{\rm sc}\) is the scalar projection. For vector this follows by taking the trace over components on each diagonal momentum entry, since \(Q\) acts componentwise and \({\rm tr}\,P(p)=2\). Apply (R13). The part landing outside \(Q_s\) costs
\[
  \tau|(I-Q_s)T^*Q|^2
    \le t^{-2}\tau|H_s T^*Q|^2
    \le \tfrac1{32}\,\tau|T^*Q|^2+2(\epsilon/t)^2\tau Q.
\]
The last inequality uses the adjoint of (R21) and the energy restriction on the right. By (R17), \(\tau Q\le 3M_{620}t\), and the second error is below \(10^{-8}t\) by (R2) and the bound on \(\delta\). The part landing in \(Q_s\) has squared norm per volume at most \(\tau Q_s\), proving (R22).

The full shell compression is \(H_f=H_s-\delta J_0^* W J_0\). To see that it has no eigenvalues in \((-4t,4t)\), take a unit shell eigenvector with embedding \(u\) and add
\[
                  \delta (L_0-1)_{\rm out}^{-1}(I-J_0J_0^*) V u,
\]
where \(L_0=-\Delta\) or \({\rm curl}^2\) and the subscript denotes restriction to the orthogonal complement. The inverse norm is at most 2 by the shell and the longitudinal eigenvalue \(-1\) for \(L_0-1\). This correction cancels the exterior residual up to \(2\delta^2\), and increases the norm weakly. Thus a full residual below \(4t+2\delta^2\) would contradict (4) of NOTES.md, which requires at least \(w/4=64t\). The cell test applies by first truncating the correction in the free graph norm and then using the cutoff argument of §2 there.

For the perturbation weighted by \(R_s\), replacing \(J_0\) by \(T\) on both sides costs less than \(1/4\) in operator norm including \(\delta\). In fact, writing \(F_p=|p|^2-1\), one has \(\|F R_s\|\le 1+\delta K/\sqrt t\le2\). Hence \(\|(1-\chi)J_0 R_s\|\le20\). The error bound is \(40\delta(1+K)/\sqrt t<1/4\). For the remaining
\[
         X=\delta R_s T^* W T R_s,\qquad
          \tau |X|^2\le M_{730} \delta^2Y^6(1+Z^2)                   \tag{R23}
\]
use (R21) and (R20), factoring \(X\) through \(R_H W R_H\). All these matrices on the shell are finite in each fibre.

Finally perform the congruence by \(R_s\) on \(H_f\mp 4t\). The rank of the spectral part of \(X\) of modulus above \(1/2\) is at most \(4\,{\rm tr}|X|^2\) on each fibre. After its removal the remaining weighted perturbation has norm below \(3/4\). On \(H_s\) eigenvalues \(d<t\) the multiplier \((d-4t)/(|d|+t)\le -1\). On \(d>-t\) the multiplier \((d+4t)/(|d|+t)\ge1\). The strict negative count for the minus shift before removing rank therefore bounds the count \(d<t\) from below up to this rank, and the nonpositive count for the plus shift bounds the count \(d\le-t\) from above up to this rank. This follows by intersecting sign subspaces with the kernel of the removed term, and congruence preserves the dimensions of sign subspaces. The two original counts agree by the full exclusion. Subtracting and integrating gives
\[
                   10^{-7}t\le \tau Q_s\le 8\tau |X|^2.
\]
This contradicts failure of (R1) by (R23). The proof does not require any smoothness of \(W\).

## R.8. Tests and limitations

**Numerical.** Scripts and text output with the corresponding names are included. These are small tests of intermediate estimates with moderate parameters, outside the very conservative smallness range used in the proof.

* ray_action.py solves the endpoint problem numerically for a genuinely three-dimensional trigonometric \(U\) with \(a=\delta^{3/2}\) and \(s\) up to \(.85/\delta^2\). It tests the action, derivatives, time reversal, transport, mixed Hessian and the quadratic oscillator solution. The largest sampled scaled transport error was below \(8\cdot10^{-9}\), and the change in the mixed Hessian after multiplying by distance was below .095.
* ray_kernel.py tests the packet overlaps, time integral and spatial derivatives after removing the critical value for a quadratic oscillator. It also tests the transverse norm on two-dimensional grids, periodic integration by parts and the dyadic weights. A single Gaussian rule lost accuracy on a far ray at radius 256. Composite quadrature resolves this, giving absolute tails below \(10^{-12}\) at radii 256 through 1024. The transverse norm times the radius was below 3.17 in these tests.
* ray_fibres.py tests the actual filters in R.4, the integrated defect identity, spectral projection bounds, weighted products and the Maxwell transfer in finite plane-wave matrices. The filters are tested on the real axis and by integration. The smallest sampled signed count divided by the window radius after averaging quasi-momenta in the three examples was above 1.45, using \(dk\) without the \((2\pi)^{-3}\) factor. The inertia and cutoff estimates are also tested in cone_assembly.py.

**Limitation (proved about the estimate).** The contraction bound in (R5) uses the factor \(\delta a^2 R^2\). With the stipulated time comparable to \(1/t\), taking a larger bandwidth than \(\delta^{3/2}\) by a power of \(1/\delta\) leaves that bound uncontrolled at \(t\) of order \(\delta^2\) times any fixed power of the logarithm. This leaves open the width at such intermediate scales. The obstruction is to this argument, with no implication that larger gaps actually occur there.
