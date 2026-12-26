# A shrinking exceptional belt for a layered modulation

**Theorem 20 (proved).** Use either three-dimensional problem, with the normalization of [NOTES.md](NOTES.md). Take
\[
 0<\delta\le1/2,\quad K\ge1,\quad 0<\alpha\le10^{-3},\quad
 h=10^{-12}\alpha^2,\quad A=10^5/h,\quad B=A^{100000},\quad
 Y=\log(2/\delta),\quad d_0=10^{60}K\sqrt\delta\,Y .
\]
Fix an axis parallel to a reciprocal vector and write \(q=(\mathbf Q,q_z)\), \(Q=|\mathbf Q|\), with \(q_z\) along this axis. Make the following two assumptions.

1. All occupied modes with \(|q|<2h\) are axial and have \(|q_z|\le K\sqrt\delta\).
2. The Fourier power satisfies
\[
                \sum_{|4-Q^2|\le d_0^2,\ |q_z|\le4d_0}|v_q|^2
                                  \le K d_0 .                    \tag{A1}
\]
Then
\[
              w\le [B(1+K)]^{1200}Y^{110}\delta^2.                \tag{A2}
\]
In particular on the sphere of radius 2 one can use power distributed over all directions, subject only to the belt estimate. The power on that sphere need not be small. Other frequencies above the fixed cutoff outside (A1) are unrestricted, including those that would allow large steps in Theorem 17. A smooth layered modulation up to the stated frequency can have unlimited Fourier complexity, with the number of modes and the cell size unbounded. 

**Idea.** We treat two scalar axial energies simultaneously after integrating the two transverse variables. The possible singularity in the resulting measure is at tangency of two circles. When the axial energies are very unequal, one more integration in a common axial shift resolves it. When they are comparable, we construct distorted waves to high order on the scale of the axial momentum. The sum of the two optical wave numbers at backscattering is even in the difference of the two free axial wave numbers. This gives uniform control of the phase integral on the curves of fixed transverse discriminant. At the small scales covered by (A1) we use the cruder integrated estimate of Theorem 4.

Statements in A.1–A.7 are **proved**. References to F, L, M and R below refer respectively to [CONES.md](CONES.md), [LAYERED.md](LAYERED.md), [MULTISCALE.md](MULTISCALE.md) and [RAYS.md](RAYS.md).

## A.1. Reducing the estimate to two scalar strings

Argue under failure of (A2). Put \(D_*=B(1+K)\). Thus \(\delta<4D_*^{-1200},\ Y>100,\ d_0<h/100\). Use F.1 with exactly \(h,A,B,\alpha\) above, \(t=w/256\), so \(D_*^{1199}Y^{110}\delta^2<t\le\delta/64\). The slow profile \(U\) there consists of the axial modes below \(2h\). In particular \(\|U\|_\infty\le3\). Indeed take the axial average as explained before (L4), i.e. retain just axial harmonics. In the series indexed by multiples of the primitive axial vector \(b_z e_z\) use the cutoff \(2(1-|m|/(2n))_+-(1-|m|/n)_+\) with \(n=\lfloor K\sqrt\delta/b_z\rfloor\). The two triangular cutoffs separately have norm one, since their kernels are the squared moduli of sums of the first \(2n,n\) exponentials, divided by the respective lengths. The combined cutoff gives exactly \(U\) by the separation of scales. For \(n=0\) just take the mean.

Use the conclusions of F.1 through (F4), which involve no angle condition. For each angular piece in F.1 with centre \(e_\nu\) having \(|e_\nu\cdot e_z|\ge .01\), (F5) applies by F.2–F.7. Indeed all its occupied directions have absolute height at least \(.01-\alpha/10^5>\alpha\). Collect all remaining pieces in \(W\). Thus \(\|W\|_\infty\le A^2B\), its coefficients have moduli bounded by \(|v_q|\), and
\[
                   |q_z|\le .03,\qquad |4-Q^2|<.002,\qquad Q>1.99
                         \quad\text{on its support}.              \tag{A3}
\]
We show that (F5) holds also for this single \(W\), with \(D_*^{500}\) in place of \(B^{500}\). This suffices by the inertia comparison of F.7 and its final summation, using at most \(2A^2\) pieces. Specifically the additional term costs at most \(10^3 A^4 D_*^{500}Y^{20}\delta^2\), impossible under the lower bound on \(t\).

### The shell and the cylinder

Use the physical labels \(P=p+s+y\) of F.1. They lie in the cylinder \(\mathcal D=\{|\mathbf u|\le2,\ |z|\le2\}\), with \(\mathbf u\) transverse and \(z\) axial. In this paragraph \(J\) is the unnormalized frame of (L4) on the cylinder, the identity for scalar waves. Thus in Maxwell the columns are \(e_s\) and \(e_t z-e_z |\mathbf u|\) with \(e_t\) the unit transverse momentum, \(e_s\) perpendicular to \(e_t,e_z\). At \(\mathbf u=0\) take a fixed such pair. Put
\[
  A_c=\operatorname{diag}(|P|^2-1)-\delta U_{\mathcal D},
  \qquad R_c=(|A_c|+t)^{-1/2}
\]
in one scalar copy on the cylinder or two identical copies. Here and below compress multiplication to the specified modes. We claim
\[
 \int_{\mathcal B}\|R_c J^*W_{\mathcal D}J R_c\|_{\rm HS}^2\,dk
                           \le D_*^{100}Y^{12}.                    \tag{A4}
\]
We first show the use of (A4).

Let \(I\) include the retained shell of F.1 in the cylinder. In Maxwell use a unitary change in the two coordinates on each retained mode so that the rotation of the frame to \(P\), as in F.4, gives the unit frame \(J_{\rm unit}\), obtained from \(J\) by dividing the second column by \(|P|\). Use \(I\) in these new coordinates and transform \(H_s,R_s\) of F.1 accordingly. Then
\[
                \|H_s-I^* A_c I\|\le D_*^2\delta^2 .
\]
In fact rotation to \(P\) costs \(\le 6r\delta\|U\|_\infty\), \(r=10\delta\), and the kinetic difference is \(|y|^2\). On an axial string the transverse directions are fixed, the first column is fixed, and the second-column inner product differs from 1 by minus one half the squared difference of unit columns. This last change in multiplication by \(U\) costs \(10^6 K^2\delta\) or less. To verify the operator bound, write the square as a sum of double commutators \([g(D_z),[g(D_z),U]]\) for the scalar entries of the column. On the shell use smooth extensions of \(z/\sqrt{u^2+z^2}\), \(u/\sqrt{u^2+z^2}\), \(u=|\mathbf u|\), by cutting off for \(u^2+z^2\le.5\) and \(|z|\ge3\), equal to the required functions on \(.9<|P|<1.1\). Alternatively for a direct bound without cutoff constants, on the retained space set \(L=u^2+D_z^2\), use the power series \(L^{-1/2}=\sum_{j\ge0}c_j(L-1)^j,\ |c_j|\le1\), with \(\|L-1\|\le .1\). Each divided difference \((g(z)-g(z'))/(z-z')\) on a pair of retained labels is a sum of products of a row and a column function with total product-of-suprema bound at most 100. Indeed the divided difference of \(L\) is \(z+z'\), and that of its \(j\)-th shifted power costs \(4j(.1)^{j-1}\) by telescoping. Use the product rule with \(u\) or \(z\) in the numerator. Thus each squared difference costs at most \(10^4\) times the norm of multiplication by \(-U''\) compressed there. This is bounded by \(6eK^2\delta\) before that factor, by Cauchy's estimate at radius \((K\sqrt\delta)^{-1}\) and the bound \(3e^{K\sqrt\delta|\operatorname{Im}x|}\) on the trigonometric polynomial. The latter follows by multiplying by an extremal exponential and using the maximum principle on the disk in each orientation. This proves the claim, including strings with momenta of different axial signs.

Let \(F_o\) be the cylinder kinetic detuning on the complementary modes. It has inverse norm \(\le 2/b,\ b=h^2/1000\). Use the corrected inclusion
\[
                   L_+=I+\delta F_o^{-1}(1-II^*)U_{\mathcal D}I .
\]
Then \(\|L_+-I\|\le6\delta/b\) and \(\|A_c L_+-I H_s\|\le D_*^3\delta^2\), by cancellation of the outside terms. It follows that
\[
 \|R_c^{-1} L_+ R_s\|\le D_*^4\sqrt Y,\quad
 \|(J_{\rm unit} I-J L_+) R_s\|\le D_*^4,\quad
                       \|J L_+ R_s\|\le 5/\sqrt t .               \tag{A5}
\]
For the first estimate apply the Cauchy–Schwarz and dyadic argument of (F11) to \(\|A_c L_+ f\|\le\|H_s f\|+D_*^3\delta^2\|f\|\). For the second, the difference of normalized and linear frames is at most \(\big||P|^2-1\big|\), whose multiplication on \(I R_s\) has norm at most \(1+(3\delta+D_*^2\delta^2)/\sqrt t\). Add the outside correction and use \(\|J\|\le3\).

As in (F22) replacing the frames by the physical unit frames costs \(\le6r\delta A^2B/t\) in the weighted perturbation with \(\delta W\). By (A5) the replacement by \(J L_+\) costs another \(6D_*^4 A^2 B\delta/\sqrt t\). The total is below \(A^{-4}\). For the remaining matrix insert \(R_c^{-1}R_c\) on each side of \(J^* W_{\mathcal D}J\), applying the first inequality of (A5) twice. The integral of the middle squared norm is (A4) at each fixed \(s,y\), since the physical quasi-momentum can be translated modulo \(\Gamma^*\). The extra integration costs \(4\pi/3\) as in C.1. This proves the required version of (F5) from (A4).

## A.2. What remains after transverse integration

To prove (A4), use (L7)–(L8) and the unfolding in L.2, with **both** species given by \(H_z=D_z^2-\delta U_R\), where \(D_z\) is the diagonal axial momentum in \([-2,2]\) on a string \(\kappa+b_z\mathbb Z\). A transverse displacement \(\mathbf Q\) specifies the output string as in L.2. Let \(m=(m_\ell)\) be the coefficients of \(W\) at its axial lifts \(\ell\), extended by zero, and set \(\|m\|_2^2=\sum |m_\ell|^2\). The matrix to estimate is
\[
                 M_{z',z}=(z')^i z^j m_{z'-z},\qquad i,j=0,1 .
\]
Use the Hilbert space of these matrices and the commuting operators \(X,Z\) of right and left multiplication by the appropriate \(H_z\). Write
\[
               \Psi=Q^2(1-Q^2/4)-Q^2(X+Z)/2-(X-Z)^2/4 .
\]
Thus \(E,F\) below denote axial eigenvalues of \(X,Z\). We need the sum over \(\mathbf Q\) of
\[
    \int_0^{b_z}\langle M,(|\Psi|+t)^{-1/2} M\rangle_{\rm HS}\,d\kappa. \tag{A6}
\]
In (L8) we used \(R_t\ge t\) here. The cost of (L7)–(L8) including all matrix and species choices is below \(10^{10}Y^3\) times the maximum over \(i,j\) of that sum.

For \(|\Psi|>4\delta\) the proof of (L12) bounds (A6) on this part by \(10^{14}Y^2\|m\|_2^2\). Indeed on \(s/2<|\Psi|\le s,\ s\ge4\delta\), (L12) uses \(s/\sqrt{s+|a_q|}\le\sqrt s\). The estimate applies also with \(\|U\|_\infty\le3\) since (L5)'s perturbation bound remains true. For all lifts in (A1) we can also use (L13) on the *entire* integral (use \(\sqrt t\ge8\delta>\delta(Q+\delta)\) on its innermost piece) at a cost \(10^{12}Y^2\|m\|_2^2/\sqrt\delta\) by (A3). This contributes at most \(10^{72}K^2Y^3\) in the sum. We separate such lifts from the others by the squared sum inequality when needed.

Here is a useful localization observation. Projections of \(H_z\) on energies in a bounded interval \(I_0\) have very small norm in momentum regions where the kinetic energy is separated to one side by \(\ge c d^2,\ c\ge10^{-4},\ d\ge d_0\), provided this separation persists in the next \(N=\lceil200Y\rceil\) steps of length \(K\sqrt\delta\). The bound is \(\delta^{100}\). Indeed if \(G P-P H\) is known with the spectra of \(G,H\) ordered and separated by \(a>0\), one has \(\|P\|\le \|G P-P H\|/a\). Integrate \(e^{-vG}(G P-P H)e^{vH}\) from 0 to infinity for \(G\) higher, and reverse signs otherwise. Apply this with \(P\) the product of the momentum restriction and the spectral projection, using the free kinetic energy and the restriction of \(H_z\) on the two sides. Each step costs \(3\delta/(c d^2)<10^{-10}\) times the bound with the region enlarged by \(K\sqrt\delta\). Iterate. The total distance used is below \(10^{-50}d\). Unions on opposite sides may be estimated separately.

If \(4-Q^2<-d_0^2\), \(|\Psi|\le4\delta\) is impossible since \(E,F\ge-3\delta\). If \(|4-Q^2|\le d_0^2\), then \(|\Psi|\le4\delta\) implies \(E,F\le d_0^2\). By the observation, restrict both momenta to \(|z|\le1.5d_0\) with errors \(\le\delta^{100}\) in each projection. For the remaining lifts \(|q_z|>4d_0\) the resulting matrix vanishes. The errors are harmless even with weight \(1/\sqrt t\), since \(\int_0^{b_z}\|M\|_{\rm HS}^2\,d\kappa\le64\|m\|_2^2\) by unfolding.

Thus suppose from now on
\[
                d=\sqrt{4-Q^2}>d_0,\qquad d<.05 .
\]
For \(t\le s\le8\delta\), on \(|\Psi|\le s\) one has
\[
                    .48d^2<E+F<.52d^2,\qquad E,F\ge -3\delta .    \tag{A7}
\]
The upper bound follows by dropping the square term, then \(|E-F|\le .53 d^2\) gives the lower one by substitution. We will prove
\[
 \int_0^{b_z}\|\mathbf1_{|\Psi|\le s} M\|_{\rm HS}^2\,d\kappa
                      \le 10^{800}\sqrt s\,\|m\|_2^2 .             \tag{A8}
\]
This suffices by dyadic summation from \(t\) to \(4\delta\), costing a factor at most \(10Y\) after cancellation of \(\sqrt s\). Since \(\sum_{\mathbf Q}\|m\|_2^2\le1\), all these bounds together give (A4).

## A.3. One small axial energy

Consider the part of (A8) with \(E<.01d^2\). By (A7) then \(.46d^2<F<.54d^2\). Denote the joint projection by \(P\). Introduce a common shift \(x\in[-.001d,.001d]\) of both strings. The integral in \(\kappa\) is unchanged since \(\kappa+x\) is taken modulo \(b_z\). Cylinder endpoints here use the shifted momenta. Compress the shifted matrices to the following regions in **unshifted** momenta,
\[
                   |z|\le .15d,\qquad .5d\le |z'|\le .95d
\]
respectively. They stay in the shifted cylinders. The output compression splits into two signs because \(K\sqrt\delta<d\). Let \(J_b\) include the resulting matrix space by zero, and \(\Psi_b\) be the same polynomial in the compressed axial matrices. We have
\[
 \|(1-J_b J_b^*)P\|
      +\|(\Psi_b J_b^*-J_b^*\Psi)P\|\le\delta^{90}.
\]
Indeed the part outside the regions and in a \(2K\sqrt\delta\) inside collar is bounded by \(10\delta^{100}\) on the joint projection by the observation in A.2 applied to each factor. Every term of the polynomial has at most two steps and agrees after compression elsewhere. Its total operator bound even after expansion is \(\le10^5\) using the kinetic cutoff. Applying the ordered-spectra inequality of A.2 above and below \([-2s,2s]\) gives
\[
           \|P M\|_{\rm HS}
            \le \|\mathbf1_{|\Psi_b|\le2s} J_b^* M\|_{\rm HS}
                          +\delta^{80}\|M\|_{\rm HS} .
\]
Here \(M\) also uses shifted momenta. The estimate with small \(F\) instead follows by transposing the roles and taking adjoints.

For fixed unshifted strings and one output sign \(\omega\), use the one-variable average of M.2 on \(-\omega\Psi_b/d^2\) in \(v=x/d\). Write \(X_b/d^2=L(v), Z_b/d^2=L'(v)\), using the prime for the second factor. These have the form \((p+v)^2+C\), with \(|p|\le .15\) on one side, \(.5\le\omega p'\le.95\) on the other, and \(\|C\|\le3\delta/d^2\). The formula for the pencil is
\[
 -\omega\big[Q^2/4-Q^2(L+L')/2-d^2(L-L')^2/4\big].
\]
Its secant has constant principal part \(\omega Q^2(p+p')\ge1.3\) and error of separated bound below .1. In fact the velocity change from the scalar squares costs \(2 Q^2(.001)\). \(L-L'\) is affine with constant term of norm \(\le2\) and slope of norm \(\le3\). The secant of its square costs at most \(2(2+.003)3\) before multiplication by \(d^2/4\). Thus the norm of the averaged projection on \(|\Psi_b|\le2s\) is at most \(10^4 s/d^2\). This is (M4) in one variable, by continuous majorization of the indicator if necessary.

The compressed entries of \(M\) are polynomials of degree at most two in \(v\), with common coefficients in \(v\) multiplying fixed matrices. Expand them before averaging and use the squared sum inequality, at a cost below 100, with the matrix of entries \(m_{z'-z}\) for the squared norm bound. Its integral in \(\kappa\) is at most \(d\|m\|_2^2\) by the length of the input region. Adding both signs and the earlier errors proves (A8) on this part with \(10^9 s/d\) in place of \(10^{800}\sqrt s\), hence with the latter as well.

## A.4. Axial distorted waves

It remains to consider \(E,F\in[.01d^2,.54d^2]\). On the whole axial line write \(D_x=-i\partial_x\), \(J_2=\mathbf1_{|D_x|\le2}\),
\[
      H=J_2(D_x^2-\delta U)J_2 \quad \text{on }\operatorname{ran}J_2 .
\]
In this section \(x\) is a physical axial coordinate. We construct a map \(T\) from \(L^2(da)\) with two signs, on \(.06d<a<.9d\), into \(L^2(dx)\). Use \(r=a/d,\ \epsilon=\delta/d^2\le10^{-120}/Y^2\), and denote \(T_c=J_2 T\). Choose a smooth real cutoff \(\chi(r)\) supported on \([.065,.88]\), equal to 1 on \([.08,.8]\), between 0 and 1, with derivatives through order 6 bounded by \(10^{30}\). For example use the normalized integral of \(v^{10}(1-v)^{10}\) rescaled on each transition (with constant extensions). The map has kernels
\[
 T_\pm(x,a)=(2\pi)^{-1/2}\chi(r)\,b(x,r)
        \exp\!\left(\pm i d\int_0^x k(u,r)\,du\right),             \tag{A9}
\]
with real \(k>0,\ b=\sqrt{r/k}\). We will have
\[
 \begin{split}
 &\|T\|+\|D_x T\|\le 10^{50},\\
 &\|T T^*-\chi(|D_x|/d)^2\|<.01,\\
 &\|H T_c-T_c a^2\|+\sum_{j=0}^1\|(1-J_2)D_x^j T\|
                                                  \le\delta^{50}.   \tag{A10}
 \end{split}
\]
In particular for \(P\) any spectral projection of \(H\) on energies in \([.01d^2,.54d^2]\) we have \(P T_c T_c^* P\ge .9P\). Indeed the projection has norm \(\le 2\delta^{100}\) outside \(.08d\le |D_x|\le .8d\) by the localization observation. This also follows directly on the line by the same proof, with \(U\) a finite Fourier polynomial shifting frequencies by at most \(K\sqrt\delta\).

### Construction and error

In the scaled derivative \(D_x/d\), solve the Riccati equation for the positive sign through \(N=\lceil200Y\rceil\) orders. Set \(P_N=r+\sum_{j=1}^N p_j\), where
\[
  (2r+D_x/d)p_1=\epsilon U,\qquad
  (2r+D_x/d)p_j=-\sum_{m=1}^{j-1}p_m p_{j-m}\quad(j\ge2).
\]
All \(p_j\) have frequency support \(\le jK\sqrt\delta\) in modulus. On the complex .01-neighborhood of \([.06,.9]\) the inverses on these polynomials cost at most 20 in sup norm. Indeed \(\|D_x f\|_\infty\le e R\|f\|_\infty\) at bandwidth \(R\) by the Cauchy estimate used in A.1, and \(eNK\sqrt\delta/d<10^{-48}\). Sum the geometric inverse series there. The sup norms of \(p_j\) are bounded by \((10^4\epsilon)^j\). For example expand the recursion as binary trees with \(j\) leaves, at most \(4^j\) by encoding the traversal by leaf or internal node, using \(60\epsilon\) per leaf and 20 per internal node. Hence \(P_N^2+(D_x/d)P_N-r^2-\epsilon U\) is bounded by \(\delta^{200}\), including one more scaled spatial derivative, by the tail of the product and the same derivative estimate.

For real \(r\) write \(P_N=k+i n\). Both parts extend holomorphically to that same neighborhood by taking the half sum and the difference divided by \(2i\) with the reflected conjugate. The imaginary residual gives \(2kn-k_x/d=O(\delta^{200})\) in this extension, with bound \(2\delta^{200}\), also after one scaled derivative. Since \(|k-r|\le 2\cdot10^4\epsilon\), the corrected value
\[
                          p=k+i\,k_x/(2dk)
\]
satisfies the Riccati equation with error \(\le10^6\delta^{200}\) there. In fact applying \(D_x/d\) to the positive wave of (A9) gives that wave times \(p\). Consequently \((D_x^2-\delta U-a^2)T_\pm(x,a)\) equals the kernel times a multiplier of modulus at most \(10^6\delta^{200}\) on the real range. Before the cutoff that multiplier is holomorphic with this bound in the indicated neighborhood (use the reflected conjugate for the negative wave). Likewise \(b-1\) and \(k-r\) there are bounded by \(10^7\epsilon\), and \(p\) by 2.

### Operator estimates

We spell out a one-dimensional kernel estimate that will also be used in A.6. Use a compact parameter interval of length at most 10, coordinate \(r\), measure \(d\,dr\) with \(d>0\), phase \(d\int_0^x k(u,r)\,du\), and an amplitude supported in the interior with derivatives through order 4 of size at most \(C\ge1\). If \(|k_r-1|\le1/2\), \(|\partial_r^j k|\le10\) for \(2\le j\le5\), the kernel of the transform times its adjoint has bound
\[
                 10^{18} C^2 d(1+d|x-y|)^{-4}.                   \tag{A11}
\]
Indeed divide the phase difference by \(d(x-y)\) to obtain the mean of \(k\) over the segment. The derivative \(v\) of that mean has \(|v|\ge .5\) and \(\|(1/v)^{(j)}\|_\infty\le 2j!40^j\) for \(j\le4\) by differentiating \(v(1/v)=1\). Integrate by parts four times using \(f\mapsto(f/v)'\), or use the trivial bound for \(d|x-y|\le1\). To see the margin, a derivative of order \(j\) of the amplitude product is bounded by \(2^j C^2\). Along the four iterations a bound \(S j! 40^j\) for all remaining derivatives up to order \(m\le4\) gives \(2(m+1)m\cdot40 S j!40^j\) after an iteration through order \(m-1\), by the product rule. This gives (A11) with the length and the factor 16 for changing to \(1+d|x-y|\). Negating the phase is immaterial. Absolute integration on each side gives an operator bound by Cauchy–Schwarz, so the transform has norm \(\le 10^{10} C\). These estimates can first be used on bounded \(x\)-intervals.

Apply (A11) and the Cauchy derivative bounds on radius .005 to (A9), its first spatial derivative, and its residual. Through order four in \(r\) the cut-off amplitudes cost at most \(10^{36}\), with an extra factor \(10^{20}\delta^{200}\) for the residual. The latter gives \(\|(D_x^2-\delta U)T-T a^2\|\le\delta^{150}\). For the middle estimate in (A10), interpolate \(k,b\) linearly to \(r,1\) in the product kernel. The differentiated amplitude product now has an extra factor bounded through four derivatives by \(10^{23}\epsilon(1+d|x-y|)\) besides the cutoff bounds, by the holomorphic estimates. Thus (A11)'s proof gives a kernel difference \(\le 10^{110}\epsilon d(1+d|x-y|)^{-3}\) after adding signs. The free product is the Fourier multiplier in (A10) by Plancherel, proving the estimate.

For the last estimate in (A10) iterate the exterior projection bound on \(|D_x|>s'\) for \(s'\) decreasing from 2 in steps of \(K\sqrt\delta\), for \(N\) steps. From the graph residual,
\[
  \|\mathbf1_{|D_x|>s'}T\|
     \le [ (s')^2-d^2]^{-1}
       (3\delta\|\mathbf1_{|D_x|>s'-K\sqrt\delta}T\|+\delta^{150}) .
\]
All these \(s'\) exceed 1.9, so this gives \(\le\delta^{100}\) also at the next cutoff below 2 by starting there. The same residual bounds \(\|(1-J_2)D_x^2 T\|\) by \(10\delta^{100}\), hence also the term of order one. Compressing the graph residual gives the last estimate of (A10).

## A.5. Localizing the matrix elements

The line operator \(\mathcal M=J_2 D_x^i m(x) D_x^j J_2\), \(m(x)=\sum m_\ell e^{i\ell x}\), acts in the axial strings by \(M\). In fact \(m\) is periodic up to a single exponential, which shifts the phase of the string. Let \(g=m\,\mathbf1_{[-L,L]}\), with \(L\to\infty\), and denote the same expression with \(g\) by \(\mathcal M_L\). For spectral projections \(P_I,P_J\) of \(H\) on bounded intervals, including interval endpoints by any fixed convention,
\[
  \lim_{L\to\infty}\frac{\|P_I\mathcal M_L P_J\|_{\rm HS}^2}{2L}
       =\frac1{2\pi}\int_0^{b_z}
            \|(P_I)_{\kappa'} M (P_J)_\kappa\|_{\rm HS}^2\,d\kappa ,
                                                                    \tag{A12}
\]
where \(\kappa'\) is the shifted string. This is the one-dimensional version of (R3). To justify the placement of the spatial cutoff, the periodic operator \(P_I J_2 D_x^i\) has finite squared Hilbert–Schmidt norm per unit length by the frequency cutoff and (R3). Its commutator with \(\mathbf1_{[-L,L]}\) has squared Hilbert–Schmidt norm \(o(L)\). Indeed for \(|x-y|\le R\) only strips of fixed length near the endpoints contribute, using the local squared integral in either variable. The tail \(|x-y|>R\) has arbitrarily small integral per length for large \(R\), using whichever variable is in \([-L,L]\) and covering the interval by whole periods. Therefore we can move the cutoff to the left in (A12), since \(m\) is bounded for each fixed lattice. Then (R3) applies by removing the fixed phase exponential on the output side. Also \(\|g\|_{L^2(dx)}^2/(2L)\to\|m\|_2^2\).

Partition \([.01d^2,.54d^2]\) into intervals of length \(s/100\) except possibly the last. For the part of (A8) under consideration sum the estimates on rectangles \(I\times J\) meeting \(|\Psi|\le s\), using \(I\) for the output. Enlarge each interval by \(s/100\) on each side and denote by \(Q_I,Q_J\) the projections on the \(a\)-variable for \(a^2\) in those enlarged intervals. By (A10) and the ordered-spectra estimate of A.2 on the two exterior intervals,
\[
      \|(1-Q_I) T_c^* P_I\|\le 200\delta^{50}/s\le\delta^{45}.
\]
Consequently
\[
 \|P_I\mathcal M_L P_J\|_{\rm HS}
 \le 10^{110}\|Q_I T^* D_x^i g D_x^j T Q_J\|_{\rm HS}
                                      +\delta^{35}\|g\|_{L^2(dx)} . \tag{A13}
\]

Here are details of the reconstruction needed for (A13). Inverting the compression of \(T_c T_c^*\) on the target interval alone would leave a projection next to \(\mathcal M_L\). Instead put \(Z_c=1-T_c T_c^*\) on \(\operatorname{ran}J_2\). This is a contraction by (A10), and \(\|Z_c P\|\le .02\) for every spectral projection in \([.009d^2,.55d^2]\) by the same kinetic localization as in A.4. Also \(\|[H,Z_c]\|\le\delta^{49}\), by (A10). Enlarge \(I\) in \(N\) steps of \(s/(200N)\) per end, writing \(P_m\) for the intermediate projections with \(P_0=P_I\). The ordered-spectra estimate gives
\[
  \|(1-P_{m+1})Z_c P_m\|\le400N\delta^{49}/s,\qquad
               \|(1-Q_I)T_c^* P_m\|\le400\delta^{50}/s .
\]
All intermediate windows are in the enlarged energy range used for the .02 bound. Thus \(\|(1-P_m)Z_c^m P_I\|\le400N^2\delta^{49}/s\) by induction using contraction, and
\(\|Z_c^m P_I\|\le(.02)^m+800N^3\delta^{49}/s\) by the .02 estimate and summation. Use
\[
              P_I=\sum_{m=0}^{N-1}P_I Z_c^m T_c T_c^*
                                    +P_I Z_c^N .
\]
In the sum insert \(Q_I\) immediately after \(P_I Z_c^m T_c\). By the two window bounds and (A10) this gives \(P_I=L_I Q_I T_c^*+E_I\), where
\(\|L_I\|\le 10^{51},\ \|E_I\|\le\delta^{40}\). Indeed the sum of the norms of \(Z_c^mP_I\) here is below 2, the error besides the last power is at most \(10^{102}N(400N^2\delta^{49}/s+400\delta^{50}/s)\), and \(N\le201Y,\ s\ge\delta^2\). Use the adjoint of this reconstruction for \(P_J\). Also \(\|\mathcal M_L\|_{\rm HS}\le 10\|g\|_{L^2(dx)}\) by the free Fourier cutoff.

In the middle matrix we can replace both \(T_c\)'s by \(T\) with an error at most \(10^{52}\delta^{50}\|g\|_{L^2(dx)}\) in Hilbert–Schmidt norm. For the first replacement use the last bound of (A10) on the left and \(\|g D_x^j T_c\|_{\rm HS}\le 10^{51}\|g\|_{L^2(dx)}\) by the cutoff. For the other replacement use the explicit bounded amplitude of \(D_x^i T\) in (A9) to bound \(\|\bar g D_x^i T\|_{\rm HS}\le10\|g\|_{L^2(dx)}\). This proves (A13).

After squaring and summing (A13), the accumulated squared error, using the squared sum inequality and at most \(10^5/s^2\) rectangles, is below \(\delta^{60}\|g\|_{L^2(dx)}^2\). The enlarged rectangles have overlap at most 25 and lie in the set
\[
     .09\le r,r'\le .78,\qquad
        |\Psi(d^2r^2,d^2(r')^2)|\le 2s.                             \tag{A14}
\]
Indeed each partial derivative of \(\Psi\) in \(E,F\) has magnitude below 3 there and the energies move by at most \(2s/100\).

## A.6. A one-dimensional phase integral on each level curve

We show that the integral of the squared kernel of \(T^*D_x^i g D_x^j T\) over (A14), with measure \(d^2\,dr\,dr'\), is bounded by \(10^{450}\sqrt s\,\|g\|_{L^2(dx)}^2\). In conjunction with (A12)–(A13) this proves (A8). We may integrate by parts on the left so both derivatives are on the waves. In particular no derivative of \(g\) is needed.

For each sign pair, up to conjugating the phase the kernel has the form
\[
      \int_{\mathbb R} g(x) b_*(x,r,r')
              \exp\left(i d\int_0^x (k(u,r)\pm k(u,r'))\,du\right)dx .
\]
The plus is used for opposite signs. We can reduce to amplitude independent of \(r,r'\), retaining only multipliers on \(g\), by an absolutely summable separated expansion. Indeed each factor of \(b_*\) consists of a cutoff times \(b\), with possibly \(dp\) or its reflected conjugate and a sign, by (A9). Extend periodically in each parameter with period 1 using the cutoff. Two integrations by parts per parameter and the bounds in A.4 give a product Fourier expansion with sum of the suprema of its coefficient functions of \(x\) below \(10^{90}\). The parameter exponentials have unit modulus after any substitution. Use the triangle inequality in the output \(L^2\) norm. Thus for the rest of the argument we take amplitude one, with an arbitrary compactly supported \(g\in L^2\) in the integral.

Write
\[
      u=r+r',\quad v=r-r',\qquad \lambda=s/d^2,\qquad
      \sigma=\Psi/d^2
        =\tfrac14\big[ Q^2(1-u^2-v^2)-d^2 u^2 v^2\big].             \tag{A15}
\]
The Jacobian for \(dr\,dr'\) is \(1/2\). The following bounds only concern \(|\sigma|\le2\lambda\), where \(\lambda\le 8\cdot10^{-120}/Y^2\).

* For the minus phase fix \(\sigma\) and integrate in \(v\), solving \(u=\sqrt{(Q^2(1-v^2)-4\sigma)/(Q^2+d^2 v^2)}\). On (A14) \(u\ge.18\). The density in \(\sigma,v\) is at most 10. The wave number difference is \(v\) plus a function with derivatives through order 5 bounded by \(10^{80}\epsilon\), uniformly in the physical coordinate. By (A11) in the adjoint direction the integral of the squared modulus in \(dv\) is at most \(10^{130}d^{-1}\|g\|_{L^2(dx)}^2\). Including \(d^2\) and the range of \(\sigma\) costs at most \(10^{133} d\lambda\|g\|_{L^2(dx)}^2\).
* For the plus phase on \(|v|\le\sqrt\lambda\), integrate in \(u\) at fixed \(v\), dropping the \(\sigma\) restriction. The wave number sum is \(u\) plus an error with the same derivative bounds. This gives at most \(10^{133} d\sqrt\lambda\|g\|_{L^2(dx)}^2\).
* On the rest for the plus phase fix \(\sigma\) and integrate in \(u\), solving
\[
                v^2=\frac{Q^2(1-u^2)-4\sigma}{Q^2+d^2u^2}.
\]
The density is at most \(10/\sqrt\lambda\) on each branch. Even at \(v=0\), the wave number sum is \(u\) plus an error with the stated smooth bounds as a function of \(u\), since \(k(x,(u+v)/2)+k(x,(u-v)/2)\) is even in \(v\). Thus (A11) and the \(\sigma\) range give at most \(10^{134}d\sqrt\lambda\|g\|_{L^2(dx)}^2\).

For precision, here are uniform neighborhood bounds for these uses of (A11). Around any admissible value of the one integration parameter use a disk of radius \(10^{-10}\) in that parameter. In either rational formula for the square, the denominator stays above 3 in modulus and the change of the quotient is below \(100\cdot10^{-10}\) by differentiation. For the minus phase use the analytic square root with the positive real value at the centre. For the plus phase the two possible roots differ from the two original ones up to reordering by at most \(10^{-4}\), since the product of the distances to the two original roots is the change of the square. Both arguments of \(k\) stay in its holomorphic neighborhood. The sum extends across a zero of the square by the Taylor series in even powers, and the choice of root has no effect. The fixed-\(v\) case needs only the linear substitutions. The error in wave number in all cases is bounded there by \(4\cdot10^4\epsilon\) by A.4. Cauchy estimates on radius \(10^{-11}\) give the asserted derivative bounds on half the disk. For real parameters the extended phase is real, also at negative values of \(v^2\) by complex conjugation. Cover the requested real set by at most \(10^{14}\) intervals of radius \(10^{-11}\) with centres in the set, by a maximal separated set. Use a plateau cutoff twice as wide about each centre, with derivatives through order 4 bounded by \(10^{70}\) if using (A11) directly. To track the constants more tightly, apply (A11) in a **rescaled parameter** on each interval. With \(u=u_*+10^{-11}z\) or the corresponding substitution for \(v\), subtract the wave number at the centre and divide by \(10^{-11}\), replacing \(d\) in (A11) by \(10^{-11}d\). The centre phase is a unit multiplier on \(g\), and the Jacobian cancels the rescaling in the resulting \(L^2\) bound. On \(|z|\le2\) the derivative conditions hold and the cutoff costs at most \(10^{30}\) as in A.4. Thus even adding all intervals the \(10^{130}\) bound before the density and other parameter integration suffices. This procedure also covers noninterval parameter sets by positivity.

Since \(d\sqrt\lambda=\sqrt s\), summing the signs and allowing the squared amplitude-expansion cost proves the claimed kernel bound. This completes (A8), and hence (A2).

## A.7. Scope

Condition (A1) bounds just one sum of squares. For instance it follows if the power in \(|q_z|\le r,\ |4-Q^2|\le r^2\) is at most \(K r/4\) for \(4d_0\le r\le1\) in the small-\(\delta\) range of the proof. An arbitrary concentration of directions on the exact sphere away from this shrinking belt is allowed. A power density comparable with area on the sphere is allowed even inside the belt with the constant \(K\) appropriately chosen. These are conditions on discrete masses in the stated regions. No continuum distribution on a sphere is required. At \(|4-Q^2|\lesssim\delta\) with \(|q_z|\lesssim\sqrt\delta\), a slow axial potential can change the two axial spectra on the scale of the whole small-energy region. The small parameter \(\epsilon\) in A.4 then fails to be small. This argument does not exclude the possibility of a different mechanism for such concentrations.

## A.8. Tests

**Numerical.** The scripts and matching text outputs use rescaled variables and shorter expansions for small examples. The estimates (L8), (L12), (F4) and (F5) were also tested in the scripts for those results.

* axial_shell tests projected frames on axial strings, the graph estimate and replacement in (A5), and power in a discretized equatorial belt. Across nine cases the largest ratio of the frame perturbation to \(\delta\) was below .05 before the additional contrast multiplier.
* axial_phase tests the Riccati recurrence and amplitude correction, periodic distorted waves and (A10). The wave residual decreased from about \(2.9\cdot10^{-5}\) at first order to \(1.44\cdot10^{-12}\) at sixth order. The three finite-fibre graph residuals were below \(5\cdot10^{-13}\).
* axial_edge checks the one-parameter average of the compressed discriminant at both signs, near-projector estimates, and the reconstruction of (A13). A one-step reconstruction error of .012 fell below \(3\cdot10^{-16}\) with repetition on an enlarged window.
* axial_pairs tests the tangency coordinates, the two phase derivatives and one-dimensional operator norms up to a branch endpoint, the sublevel estimate for a localized wave packet, spectral sums for an axial transfer near the double root, and compression to energy windows. The slopes lay between .966 and 1.034. A first buffer test with axial grid step .009 had leakage \(2.15\cdot10^{-8}\), above the trial tolerance. Widening the buffer in grid points by taking step .006 reduced it to \(4.12\cdot10^{-13}\). The proof uses much larger buffers. The small tests give no certificate of an actual gap.
