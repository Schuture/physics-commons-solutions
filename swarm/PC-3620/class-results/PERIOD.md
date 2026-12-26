# How large must a period be for any gap to exist?

**Theorem 27 (proved).** For either three-dimensional problem, put \(Y=\log(2/\delta)\), \(0<\delta\le1/2\). Use \(0<h\le1/4\) and \(B_0,Z_0\) from Theorem 26. In particular one may take \(B_0=0\) and \(Z_0^2\) the sum of squared Fourier coefficients in \(\big||q|-2\big|<h\). Set
\[
 \begin{split}
    h'&=\min(h,10^{-36}),\quad A=10^5/h',\qquad
    M_0=A^{10^{10}},\quad M_{j+1}=M_j^{10^6},\\
    E_*&=\delta^2(1+B_0)+\delta^{13/8}Z_0 .
 \end{split}
\]
If there is a gap then **every nonzero period in the period lattice**, of length \(L\) in mid-gap wavelengths, satisfies
\[
                   L^{-2}\le M_{10001}\,Y^{180} E_* .                \tag{K1}
\]
Thus even allowing an arbitrarily narrow gap, the shortest period must grow at least as \(c\,\delta^{-13/16}Y^{-90}\), with \(c=(2M_{10001})^{-1/2}\) at \(h=1/4\). For bounded \(B_0\) and \(Z_0^2=O(\delta^{3/4})\) the required growth is at least \(c'\delta^{-1}Y^{-90}\). In particular, this rules out any gaps for small contrast in cells having even one shorter period than the bound, with no restriction on the other two dimensions. The lattice is the physical lattice of periods, and the statement includes arbitrary integer combinations of its basis vectors. A ball of radius half the shortest length embeds up to its boundary in the period torus, giving also a volume lower bound of \(\pi/6\) times the cube of that length in the same units.

**Idea.** In a gap an integer count is constant as the quasi-momentum varies. For the homogeneous medium of the same mean the corresponding count has a Fourier coefficient of order \(L^{-2}\), using a suitable multiple of the given period. Most of the proof estimates the difference. Deleting interactions across angular cells costs a count of the kind already estimated in [FILTER.md](FILTER.md). The remaining interactions *within* angular cells can include arbitrarily slow modes. Their absolute count error can cost a first power of contrast. We estimate the signed error by varying momentum perpendicular to the period. On a fixed angular block with nonzero transverse velocity, a shift into the upper half-plane permits a second-order estimate. Near zero transverse velocity we use the prisms of [PRISMS.md](PRISMS.md), with a loss precisely compensated by the transverse area. All statements through K.6 are **proved**.

## K.1. An integer independent of momentum

Use the normalization of [NOTES.md](NOTES.md). Write \(\Gamma\) for the lattice in the rescaled spatial coordinates, so that \(R\in\Gamma\setminus\{0\}\) has length \(2\pi L\), and \(\mathcal B\) for a reciprocal cell. Use \(m=1\) in scalar and \(m=2\) in Maxwell, and \(j=0,1\), respectively. For labels \(p\in k+\Gamma^*\) use the free matrix
\[
        A_p=(|p|^2-1)\quad\text{or}\quad
        A_p=(|p|^2-1)I_3-pp^{\mathsf T}
\]
and the perturbation \(-\delta V\) (in physical components). This is the electric formulation for Maxwell. Let \(n_-\) count strictly negative eigenvalues with multiplicity.

On any finite label set \(S\) containing all labels \(|p|\le2\), take the Schur complement \(H_S(k)\) eliminating the entire exterior from \(A-\delta V\). Its exterior compression is invertible. Indeed the free inverse there has norm at most 1, including the longitudinal eigenvalue \(-1\), and the perturbation norm is at most \(\delta\). Thus the inverse is obtained by a norm-convergent geometric series with a free inverse on the output side. It takes values in the free domain. Since we have a gap, \(H_S(k)\) is invertible for each \(k\). A null vector would give a nonzero quasi-periodic solution by adding the exterior solution. Truncate its Fourier series in the free graph norm and use (4) of NOTES.md with a spatial cutoff on each finite sum. This contradicts the gap.

Consider the integer
\[
                         N(k)=n_-(H_S(k))-j |S| .                  \tag{K2}
\]
It is independent of \(S\). Indeed for nested sets eliminate the exterior of the larger set first, then the difference of the sets. The compression on the difference after the first elimination is invertible even if the perturbation is multiplied by any \(\theta\in[0,1]\), by invertibility of both exterior problems. Its negative count is therefore \(j\) times the number of labels there, by continuation from zero perturbation. The negative counts add by the invertible triangular elimination in a Hermitian quadratic form. The two-stage complement equals the one-stage complement by solving the same linear equations. For nonnested sets use their union.

Locally choose fixed reciprocal indices for \(S\), keeping all exterior momenta of length \(>2\). Then the finite complement varies continuously, since the free exterior inverse is norm-continuous in \(k\) by the explicit symbols and uniformly bounded first derivatives there. This also gives continuity of its perturbed inverse by the series. Thus \(N(k)\) is locally constant, hence constant on \(\mathbb R^3\). This argument uses no regularity of \(V\).

In particular \(|R|>\pi/2\). For if \(|R|\le\pi/2\), at a \(k\) with \(k\cdot R=\pi\) all momenta have length at least 2, so continuation in the perturbation gives \(N(k)=0\) by the free inverse bound. At \(k=0\) we have \(N(0)>0\). In scalar take the zero mode, whose form is at most \(-1/2\), and the exterior inverse is positive. In Maxwell take the longitudinal direction at every nonzero retained label and all three components at zero. The compressed form is at most \(-1\) on unit vectors in that subspace since \(V\ge0\), and the extra Schur term has norm at most \(\delta^2/(1-\delta)\le1/2\). The dimension is \(|S|+2\). This proves the assertion in both cases.

## K.2. The angular count

Let \(\kappa=(1+\delta v_0)^{1/2}\) with \(v_0\) the mean, and
\[
             N_f(k)=m\sum_{p\in k+\Gamma^*}\mathbf 1_{|p|<\kappa}.
\]
For \(R\ne0\) in \(\Gamma\) we will prove in the small-parameter range below that
\[
 \left|\int_{\mathcal B} e^{i k\cdot R}(N(k)-N_f(k))\,dk\right|
                     \le M_{9900}Y^{170} E_* .                     \tag{K3}
\]
The measure here is Lebesgue, with no division by reciprocal-cell volume. Set \(t=M_{9001}E_*\). We may suppose
\[
                  \delta<M_{10000}^{-1},\qquad t<\delta/16.
\]
Indeed if the bound on \(\delta\) fails then (K1) follows from \(L>1/4\) and \(E_*\ge\delta^2\). We may choose the splitting with \(B_0=0,Z_0\le1\) if it gives a smaller \(E_*\). This can only strengthen (K1). Thus take \(E_*\le 2\delta^{13/8}\) throughout, so the bound on \(t\) follows from the one on \(\delta\).

Use C.1 of [CURVED.md](CURVED.md) at \(h'\) with \(b=(h')^2/1000,\ l=A^{-12},\ r=10\delta\). Restrict the annular groups to this smaller annulus, which can only decrease their costs. Use the angular partition of C.2 with its rotation average. The shell has unshifted labels \(\big||p|^2-1\big|\le b\). The full matrix \(H\) on this shell, the angular block diagonal \(D_0\), and the weights \(R_0=(|D_0|+t)^{-1/2}\) are those denoted by \(H,D,R\) in C.1 with this \(t\). There is **no assumption that \(t\) is smaller than the gap**. In particular the physical momenta are \(p+s+y\), \(|s|\le l,\ |y|\le r\), and on the shell
\[
         H=F-\delta\mathcal V(s),\qquad
               F_p=|p+s|^2+2(p+s)\cdot y-1 .
\]
The matrix \(\mathcal V(s)\) uses the frames at \(p+s\) of M.1 in [MULTISCALE.md](MULTISCALE.md).

Evaluate \(N\) at \(k+s+y\). Within the finite set in K.1 (chosen large enough) now eliminate everything except the scalar or transverse components of the shell, using physical transverse frames at \(p+s+y\). All eliminated entries of the free matrix have absolute eigenvalue at least \(b/2\), including all longitudinal entries. Thus the same continuation and elimination argument works, using the full complementary inverse of norm \(\le4/b\). The eliminated count after the subtraction in (K2) is exactly the free count of the \(m\) branches strictly inside the sphere on labels outside the shell. It is unchanged on replacing radius 1 by \(\kappa\). For example at a zero momentum outside the shell this counts three negative directions minus one in Maxwell. The remaining complement on the shell differs from \(H\) by operator norm at most
\[
                       4\delta^2/b+|y|^2+6\delta r < t/2
\]
by the Schur bound and rotation in M.1. The mean-only comparison for \(N_f\) uses \(D_f=F-\delta v_0\) and an error of at most \(|y|^2\) on the shell.

For a Hermitian \(D\), if a matrix being counted has the form \(D+U+E\) with \(U,E\) Hermitian and \(\|E\|\le t/2\), then
\[
 |n_-(D+U+E)-n_-(D)|
       \le \operatorname{tr}\mathbf1_{|D|\le4t}
                +16 n(R_D U R_D),\qquad R_D=(|D|+t)^{-1/2},         \tag{K4}
\]
where \(n(X)=\sum\min(1,\sigma_j(X)^2)\). Indeed remove the eigenvectors of \(R_D U R_D\) of absolute eigenvalue \(>1/4\), at rank cost bounded by the second term. On the strictly negative and strictly positive spaces beyond \(4t\), the retained perturbation has absolute quadratic form bounded by \((|D|+t)/4+t/2\) in form notation. It preserves the respective signs. Intersect each of these spaces with the kernel of the removed perturbation in the original coordinates to obtain (K4).

We refine \(D_0\) to \(D_1\) by P.2 of PRISMS.md in direction \(e=R/|R|\), taking \(h_0=10^{35}h'\) there, \(K=1\), and one axis. Thus all the parameters match. This refinement is used regardless of the high-frequency Fourier support. Only the slow estimate (P7) on the deletion \(D_0-D_1\) is needed. Write \(R_1=(|D_1|+t)^{-1/2}\).

Use the averages in \(k,s,y\), rotation and offsets of P.1–P.3, with the following smooth densities for \(s\) and the offsets \(\beta_i\). For a coordinate with scale \(u\) use the probability density proportional to \((1-x^2/u^2)_+^4\). Use three coordinates of scale \(l/2\) for \(s\), and the two coordinates of each \(\beta_i\) of scale \(\epsilon d_i,\ \epsilon=10^{-4}\). Use independent variables in fixed axes including \(e\) as the third. For \(y\) use uniform probability on its ball. Denote this integration including \(dk\) by \(\mathcal J\). These densities for \(s\) and each individual offset are dominated by \(10^4\) times the original uniform densities. For (P7), although there are many offsets, all estimates leading to (P7) with averages of nonnegative quantities use at most **four** offsets at a time. In detail (P9)–(P11) involve only the two ring pairs of indices in (P6), (P12) uses the one pair for (P5), and (P13) works uniformly in offsets. The transfer of weights by (C17) there takes place pointwise. Thus an extra factor \(10^{25}\) suffices.

## K.3. Errors up to the last block diagonal

The estimates we use are
\[
 \begin{split}
 \mathcal J n(R_0(H-D_0)R_0)&\le M_{8500}Y^{120}E_*,\\
 \mathcal J n(R_1(D_0-D_1)R_1)&\le A^{200}Y^{100}\delta^2,\\
 \mathcal J\operatorname{tr}\mathbf1_{|D|\le4t}&\le A^{20}t
                       \qquad(D=D_0,D_1,D_f).
 \end{split}                                                        \tag{K5}
\]
For the first line use the bounds preceding the final contradiction in FILTER.md. More explicitly, the slow and ordinary fast terms cost at most \(10^6 A^{60}Y^{80}\delta^2(1+B_0)\) by C.7 and (C3) with \(Z\) left out of the ordinary fast estimate. For the exceptional transfers use §§2–6 of FILTER.md with the present \(t\), including the optimization at the start of §6 before the term proportional to \(1/t\) is absorbed. Their cost is at most
\[
       10^6 M_{7000}Y^{110}\delta^2
           \left[4(1+Z_0/\sqrt a)+\rho Z_0^2/t\right],
                 \quad a=\delta^{3/4},\quad \rho=M_{4000}\delta^{5/4}.
\]
Here \(Z_0\) can be the cost restricted to the smaller annulus. Only the range \(M_{9000}\delta^2<t\le\delta/16\), small \(\delta\) and \(Y>100\) are needed in these estimates. The spectral crossing lower bound there is not used. Since \(t\ge M_{9001}\delta^{13/8}Z_0\), the last cost including the bracket is bounded by \(M_{8000}Y^{110}E_*\). Apply (M8). For the second line use just (P7), with the density observation in K.2. In (P7) too no absence of spectrum is needed and all its estimates hold in our range of \(t\).

For the third line vary \(s\) along a fixed central direction in each unrefined block, and along \(e\) or \(-e\) in each selected block of the refinement. For the latter the offsets and transverse coordinates keep the block fixed. In either case the derivative of the block in form order exceeds the identity on the support, by the velocity bounds of C.1 and P.5. The same estimate holds on their containing \(s\)-ball. Each ordered eigenvalue spends at most \(8t\) of line length in the interval. The \(s\) density is bounded by \(10^4 l^{-3}\). For selected blocks one can sum the dimensions over all these blocks at fixed transverse displacement and offsets, hence use the original dimension. For unselected blocks each dimension is independent of the shifts. The total dimension integrates to at most 100 by unfolding in \(k\). This proves (K5).

Averaging (K4) first for \(D_0\) with the Schur and rotation error, then for \(D_1\) without that error, and also for \(D_f\), therefore replaces the integrand of (K3) by
\[
                e^{i(k+s+y)\cdot R}\,[n_-(D_1)-n_-(D_f)]           \tag{K6}
\]
at integrated cost at most \(M_{9200}Y^{120}E_*\). Indeed the original integral is unchanged by translating \(k\) by \(s+y\), since its integrand is reciprocal-periodic. The homogeneous count on the omitted labels cancels exactly.

## K.4. A bound on one signed count

We give a transverse integration estimate to apply to (K6). We use \(z=x+i\tau\), where \(x\) is a component of \(s\) along a unit vector perpendicular to \(e\). With all other displacements fixed, let
\[
                  H_\theta(z)=H_0(z)+\theta E(z),\quad 0\le\theta\le1
\]
denote the analytic continuation of \(D_f+\theta(D_1-D_f)\) on a **fixed** block of dimension \(n\). Thus \(H_0\) is diagonal and \(E\) has zero diagonal, including after analytic continuation, because every frame has orthonormal columns for real parameters. Transposes or adjoints are continued from the real variables, as in M.2. Below \(\tau\in(0,d]\) and \(d\) is a positive spatial scale \(\le A^{-1}\). In the applications we have, everywhere in the real intervals used and on this complex strip,
\[
 \begin{split}
     \|E(z)\|&\le 10^5\delta,\\
     d\tau/100\ \le\ \operatorname{Im}H_\theta(z)&\le100\tau\,I,\\
     \partial_u\operatorname{Re}H_\theta(z)&\ge I .
 \end{split}                                                        \tag{K7}
\]
Matrix real and imaginary parts are Hermitian parts, with a scalar inequality understood times the identity. The coordinate \(u\) is independent of \(x\) and will be radial within an error of small angle, with the block also fixed along \(u\). Only the **lower** imaginary inequality will be needed. We also have \(\partial_x H_\theta(x)\ge d I/100\) by the limit at \(\tau=0\). Use orthogonal coordinates \((x,u,v)\) for \(s\) and fix \(v\).

For an inverse \(T=H_\theta(z)^{-1}\) put \(C=\operatorname{Re}H_\theta(z),\ J=\operatorname{Im}H_\theta(z)\). In our applications either \(J\le100 d\tau I\), or the coordinate \(d=A^{-1}\) is fixed and we allow \(J\le100 A d\tau I\). In both cases
\[
     \int \|T\|_{\rm HS}^2\,du
                   \le 10^{12} A^2 n/(d\tau).                       \tag{K8}
\]
In fact \(\|T\|\le100/(d\tau)\) by the imaginary part. With \(b_1=d\tau\),
\[
       T=(I+i T(b_1 I-J))(C+i b_1 I)^{-1} .
\]
The left factor has norm \(\le 2\cdot10^4 A\). Each ordered eigenvalue of \(C\) has secant slopes at least one in \(u\). The integral of the squared Hilbert–Schmidt norm of the last factor is at most \(n\pi/b_1\). This proves (K8).

Define \(\mathcal L_\theta(z)\) as the sum of the scalar complex logarithms of the eigenvalues of \(H_\theta(z)\), with arguments in \((0,\pi)\). This sum is continuous by continuity of the roots as a multiset, since the eigenvalues lie in the open upper half-plane by (K7). It is analytic in \(z\), being a continuous logarithm of the analytic nonzero determinant. At almost every real \(x\) in the interval,
\[
              \lim_{\tau\downarrow0}\operatorname{Im}\mathcal L_\theta(x+i\tau)
                           =\pi n_-(H_\theta(x)).
\]
Indeed a real zero occurs at no more than \(n\) points by the positive slopes. The imaginary part is bounded by \(n\pi\) on the strip. For \(G=\mathcal L_1-\mathcal L_0\), differentiation of the determinant in \(\theta\) gives
\[
      G(z)=-\int_0^1(1-\theta)\operatorname{tr}
                        (H_\theta(z)^{-1}E(z))^2\,d\theta .          \tag{K9}
\]
Here the trace encloses the square of the product. The first derivative at zero vanishes by diagonality and the zero diagonal of \(E\). This gives by Cauchy–Schwarz and (K8)
\[
               \int |G(x+i\tau)|\,du
                 \le 10^{22} A^2 n\delta^2/(d\tau).                 \tag{K10}
\]

For a real \(C^2\) density \(f=f(x,u)\) compactly supported in the \(x\)-interval with \(|f|,d|f_x|,d^2|f_{xx}|\le P\), use the extension \(f+i\tau f_x\). On integrating \(G\) times this extension around the rectangle of height \(d\), the upper side and the interior term in the formula for the bottom integral are
\[
        \int (f+i d f_x)G(x+i d)\,dx
               -\int_0^d\int \tau f_{xx}G(x+i\tau)\,dx\,d\tau .     \tag{K11}
\]
This follows directly by differentiating the horizontal integral in \(\tau\) and using integration by parts in \(x\), or by the Cauchy–Green formula. Start at positive height and let it tend to zero. For the imaginary part of the lower side use the boundary limit and bounded imaginary part above. The term with \(\tau f_x\) there goes to zero because at fixed finite dimension the eigenvalue moduli are between \(d\tau/100\) and a fixed upper bound, so the logarithms grow at most as a constant times \(1+|\log\tau|\). Absolute convergence after \(u\)-integration on the right follows from (K10). It suffices for (K7) to hold on an open enlargement of the real coordinates used by the support of the density, with (K8) integrated over an interval covering the relevant \(u\)'s at each \(x\).

Consequently, if the projecting interval in \(x\) has length \(\le10d\), then
\[
 \left|\int\!\!\int f(x,u)\,[n_-(H_1(x))-n_-(H_0(x))]\,dx\,du\right|
                \le 10^{26} A^2 P\,n\delta^2/d .                    \tag{K12}
\]
This is also true with an arbitrary factor of modulus at most one depending on \(u\) inside the integral. Indeed take the imaginary part of (K11) first at fixed \(u\), then multiply and use the integral of absolute values on the right. The Fourier factor in (K6) has just this property.

## K.5. Summing over the blocks

Recall P.1–P.3 of PRISMS.md. Put \(d_0=A^{-1}\). The selected coarse cells meet \(|\theta^\flat|\le d_0/10\), the superscript denoting projection perpendicular to \(e\). Each coarse cell has diameter \(\le2 A^{-2}\). In all uses of (K7) the complex displacement has coordinates bounded by \(10d_0\). Thus (M.2)'s frame series gives the first bound, including subtraction of the mean, and its first derivatives cost \(\le10^{10}\delta\). In the imaginary part the perturbation therefore costs \(\le10^{10}\delta\tau\), since the real-axis matrix is Hermitian. For the kinetic part the imaginary term is exactly \(2\tau(p+s+y)\cdot e_x\), with \(e_x\) the direction of the \(x\)-coordinate, and the real part changes by \(-\tau^2\).

**Unselected cells.** Choose a representative direction \(\theta\) and choose \(e_x\perp e\) making angle \(\pi/4\) with \(\theta^\flat\). Take \(e_u\) along the component of \(\theta\) perpendicular to \(e_x\), and complete orthogonally. Then
\[
                \theta\cdot e_x\ge d_0/(10\sqrt2),\qquad
                \theta\cdot e_u\ge 1/\sqrt2 .
\]
Thus (K7) holds with \(d=d_0\) on the cube \([-2l,2l]^3\) in these coordinates. For the density of \(s\) we can take \(P\le A^{100}\) in (K12). Indeed its derivatives of orders \(0,1,2\) are bounded by \(10^{10}l^{-3-i}\) at order \(i\) in any unit direction, from the defining polynomial. The remaining \(v\)-interval has length at most \(4l\). Sum the dimensions of these blocks and integrate in \(k\), costing at most 100 by unfolding. This part of (K6) costs at most \(A^{120}\delta^2\).

**Selected good blocks.** Take ring \(i\) with \(d=d_i\) in P.2. At fixed \(s\), change the two offsets to centres
\[
                   b_i=\beta_i-s^\flat,\qquad
                   b_{i+1}=\beta_{i+1}-s^\flat .
\]
This gives Jacobian 1, and the geometry for these blocks is now fixed. No other offsets affect them, so their densities integrate to one. For the real variables \(s^\flat\) contributing at these centres,
\[
   |s^\flat+b_i|_\infty\le\epsilon d,\qquad
   |s^\flat+b_{i+1}|_\infty\le\epsilon d/2 .
\]
On the block the unshifted transverse projection \(p^\flat\) lies within the outer square of half-side \(d\) and outside the inner square of half-side \(d/2\). Since \(|b_i-b_{i+1}|_\infty\le2\epsilon d\) and the good cell has diameter \(\le .001d\), one can choose a signed transverse coordinate \(e_x\) with
\[
                 .48d\le(p+s+y)\cdot e_x\le 2d
\]
for the whole block and every shift in the support. Indeed use the largest absolute coordinate of \(p^\flat-b_i\) at any one point of the planar cell and its sign. Take \(e_u=e\) or \(-e\) according to the fixed axial sign, so \((p+s+y)\cdot e_u\ge .95\). These choices work on slightly enlarged intervals as well. The last ring has \(d\ge10^5\sqrt\delta\), and \(10^{10}\delta\ll d\) here by the assumed contrast range. This verifies (K7) with \(J\le100d\tau I\).

The product of the three densities in \(s,\beta_i,\beta_{i+1}\), now in the new coordinates, satisfies the hypotheses of (K12) with
\[
                           P=A^{100} d^{-4}.
\]
Indeed the two offsets give a factor at most \(10^{10}\epsilon^{-4} d^{-4}\) before differentiation. Up to two derivatives cost an additional factor at most \(10^{10}(1/l+1/(\epsilon d))^j\) at order \(j\), using also the \(s\)-density bound just given. The interval lengths in \(x,v\) are each at most \(4d\). The function is supported inside the intersection of the two offset boxes with the \(s\)-box. We can enlarge the intersection slightly in \(x\) for (K11) and use \([-2l,2l]\) in the axial coordinate. For centres with no such support the integrand is zero.

After applying (K12) and integrating in \(v\), the cost is at most \(A^{110}\delta^2 d^{-4}n\). At fixed centres sum the dimensions over blocks in the ring and integrate in \(k\). This gives at most \(100 d^2\) because of the transverse square and the bounded axial range. Finally the centre volume is at most \(100d^2\), since \(|b_i|_\infty\le1\), \(|b_{i+1}-b_i|_\infty\le2\epsilon d\). This gives cost \(\le A^{120}\delta^2\) per ring. The number of rings is at most \(2Y\).

**Exceptional blocks.** These include the last central square. At fixed \(s^\flat\) and offsets their total dimension integrated in \(k\) is at most \(A^{20}Y^{71}\cdot4\delta\), by the area bound (P4) and \(d_I^2\le(4\cdot10^5)^2\delta\) as in (P13). Here one can use the absolute difference of counts. It is at most the number of diagonal entries of \(D_f\) in \([-2\delta,2\delta]\) since \(\|D_1-D_f\|\le2\delta\). At fixed transverse displacement, varying \(s\cdot e\) leaves the selected blocks fixed, and each such entry has axial speed at least one in modulus. Thus the corresponding density integral costs at most \(100\delta/l\) per entry. This part costs at most \(A^{40}Y^{71}\delta^2\).

Combining these bounds on (K6) with K.3 proves (K3).

## K.6. Fourier test

The integral of \(e^{ik\cdot R}N(k)\) is zero by K.1 and orthogonality. For \(N_f\) unfold the reciprocal translates. With \(x=\kappa|R|\),
\[
  \int_{\mathcal B} e^{ik\cdot R}N_f(k)\,dk
          =\frac{4\pi m\kappa}{|R|^2}\left(\frac{\sin x}{x}-\cos x\right)
                                                                  \tag{K13}
\]
by integrating the cross-section \(\pi(\kappa^2-z^2)\) of the ball. Since \(|R|>\pi/2,\ \kappa\ge1/\sqrt2\), take \(j_0=\lceil10/x\rceil\le10\), so \(j_0x\ge10\). Either \(|\cos(j_0x)|\ge1/2\) or \(|\cos(2j_0x)|\ge1/2\) by double angle. Thus at one of the periods \(j_0R,2j_0R\), the modulus of (K13) is at least \(.005/|R|^2\). Use (K3) for this multiple. Since \(|R|=2\pi L\), this proves (K1).

## K.7. Checks and limits

**Numerical.** In period_inertia.py the two Schur eliminations agree to below \(2\cdot10^{-17}\) in the test samples, with one count change in scalar trials upon dropping the correction. The tests include (K4), the filtered power balance, (K13) both directly and by integrating cubic cell sections, and the choice of multiple. In period_contour.py the log derivative identity, the inverse estimates integrated in a second variable, the signed count and (K11) were checked for three block scales. The discrepancy in the signed count divided by integration half-length was below \(3\cdot10^{-8}\). The displaced ring test checks the signed transverse coordinate over all admissible shifts by sampling. The remaining ingredients are tested with Theorems 11, 15 and 26.

**Limitations.** Absolute perturbation of the homogeneous count alone costs order \(\delta\) in this comparison. The contour argument saves a power on each monotone block after averaging. The cost of interactions between blocks, especially near backscattering, remains. No assumption that the gap is wide occurs in this proof. It gives a necessary cell size, with no converse.
