# XXI. An exact formula for the gap from a triplet and winding polynomials

**Proved.** This result applies to every spin on every even ring and uses XII.2, XIII.1 and XIX.1–2 only. It relates the full gap directly to first moments of probability measures on the roots of polynomials from the **ground amplitudes**. The masses at the roots require a triplet vector. We also give a formulation with positive semidefinite matrices. Neither the general positivity of the measures nor the strict sign in XIX gives the lower bound on the particular average needed for all integer spins.

## XXI.1 A rational function in the upper half-plane

In this section use \(b=2S,\ N=nb/2\), \(A,B\) for the two sets of strands (even and odd sites respectively), and \(x(i)\) for a strand's site. Each set has size \(N\). Use the real signed basis of XIX. Use the same letter for a vector and its polynomial in down-strand variables \(x_i\) for \(i\in A,\ y_j\) for \(j\in B\). Let \(F\) be the embedded ground vector with coefficient 1 at the Néel set \(B\). Let \(G_-\) be the positive lowest vector at magnetization \(-1\), normalized to have coefficient 1 at \(B\cup\{i\}\) for every \(i\in A\). This is possible by positivity, simplicity, translations by two sites and site symmetrization. Write \(G_+\) for its image under complementation of every bit. Let \(H\) in this section denote the **vector**
\[
             H=-S^+_{\rm tot}G_- ,
\]
where the physical raising operator is represented in the signed basis. All three are eigenvectors with energy \(E_0+\gamma_n\), by XIII.1 and spin reversal. They form a spin-one multiplet and
\[
 S^+_{\rm tot}H=2G_+,\qquad H_B=N,\qquad H_{D^c}=-H_D .
\]
Indeed the rotation through \(\pi\) about \(x\) is bit complementation in this basis. On all \(2N\) strands the factor \((-i)^{2N}\) cancels the sign from the \(N\) strands on the even sites. On the triplet this rotation takes a lowest vector to minus its twice-raised vector divided by two, and negates the weight-zero vector, as seen in the symmetric square of the spinor representation. The coefficient \(H_B\) follows from the \(N\) possible even-site moves, each with raising sign \(-1\).

Set \(g=G_-/F,\ h=H/F,\ d=G_+/F\). When all variables are strictly upper, \(g\) is strictly upper too. Indeed every nonzero combination \(F+tG_-\), \(t\in\mathbb R\), is stable. To prove it, start with \(F\) and apply the real shear \(1+c\sigma_i^-\) at one even strand, where \(\sigma^-\) takes up to down and has its signed-basis sign. This preserves stability for every real \(c\) by the same fractional-linear check as in XIX.1. The new vector has only the two weight components. The lowered part has nonzero overlap with \(G_-\) by its single coefficient sign and positivity. Apply the stable heat and symmetric projection from XIII, normalize the ground part, and choose \(c\) equal to a fixed real multiple of \(e^{r\gamma_n}\) at time \(r\). The simple lowest eigenvector in magnetization \(-1\) gives any desired limiting \(t\) by choice of the multiple. Coefficient limits give the assertion. Also \(G_-\) is stable by taking \(|t|\to\infty\) after rescaling. Thus \(g\) takes no real value in this domain. At all inputs equal to \(i\) its imaginary part is positive by homogeneity and coefficient signs. Connectedness proves the claim.

For complex numbers \(a,c_1,c_2,d_1\), write \(M(z)=(az+c_1)/(c_2 z+d_1)\), \(D=ad_1-c_1c_2\ne0\). Apply \(M\) to all \(x_i\) and \(-M(-\,\cdot\,)\) to all \(y_j\). Under this operation,
\[
 F_{\rm new}=\frac{D^N F}
  {\prod_i(c_2 x_i+d_1)\prod_j(d_1-c_2 y_j)},\qquad
 g_{\rm new}=(a^2 g+a c_1 h-c_1^2 d)/D .                    \tag{XXI.1}
\]
For a translation of \(x\) by \(u\) and \(y\) by \(-u\) the generator on polynomials is \(-S^+_{\rm tot}\). Thus \(F\) is fixed and \(g\mapsto g+u h-u^2d\). For \(M(z)=z/(1+u z)\), include the product of denominators in the transformed polynomials. The derivative at zero is the sum of \(x_i-x_i^2\partial_i\) on the even strands minus the corresponding sum on the odd strands, i.e. \(-S^-_{\rm tot}\). The resulting one-parameter action fixes \(F,G_-\) since both are killed by this lowering. Scalings follow by homogeneity. For \(a\ne0\) factor the matrix as a lower shear, \(\operatorname{diag}(a,D/a)\), and an upper shear with entry \(c_1/a\), in this order from left to right. This proves (XXI.1), including the scalar multipliers. The remaining case follows by continuity as a rational identity.

## XXI.2 A family of positive matrices

Switch to the coordinates \(x_i=z_i,\ y_j=1/w_j\), multiplying all polynomials by \(\prod_j w_j\) to obtain polynomials at \(w=0\), and keeping the letters for the ratios. In these coordinates a monomial records flips from \(B\). Write \(P_{ij}=F_{B\setminus\{j\}\cup\{i\}}\) for the single pair-flip coefficient. For one fixed \(j\in B\) define a real symmetric matrix on \(A\) by
\[
  C^j_{ii}=P_{ij},\qquad
  2 C^j_{il}=P_{ij}+P_{lj}-(G_-)_{B\setminus\{j\}\cup\{i,l\}}
                                  \quad (i\ne l).
\]
Here coefficients with set indices always use the original down sets. Put \(\tau_{ij}=(C^j{\bf1})_i\). Then
\[
 C^j\succeq0,\qquad \sum_{j\in B} C^j=1_{N\times N}
     \ \text{(identity matrix)},\qquad
  \operatorname{tr} C^j={\bf1}^T C^j{\bf1}=1 .               \tag{XXI.2}
\]
In fact the Taylor expansion at \(w=0\) is
\[
     g(z,w)=\sum_i z_i-\sum_j w_j z^T C^j z+O(|w|^2).
\]
This follows by dividing the numerator by \(1+\sum P_{ij} z_i w_j+O(|w|^2)\). For real \(z\) fix all \(w\)'s except \(w_j\) to zero. As a function of \(-w_j\) the ratio maps the upper half-plane into its closure wherever finite, by taking limits in the strict property of XXI.1. Near zero it is regular and real on real arguments. Its derivative there with respect to \(-w_j\) is nonnegative, by evaluating at \(i\epsilon\) and sending \(\epsilon\downarrow0\). This proves positivity. The lower shear in (XXI.1) replaces \(z_i\) by \(z_i/(1+u z_i)\) and \(w_j\) by \(w_j-u\), keeping \(g\) fixed. Differentiate at \(w=0,u=0\) to obtain \(\sum_j z^T C^j z=\sum_i z_i^2\). The two final equalities follow by symmetry among the odd strands. In particular (XXI.2) implies
\[
  |\tau_{ij}|\le \sqrt{P_{ij}},\qquad \sum_i\tau_{ij}=1 .
\]
The individual entries of \(C^j\) need not be positive.

Under the upper shear the \(w_j\)'s are replaced by \(w_j/(1-u w_j)\). Differentiation at \(u=0\) now gives
\[
       h(z,w)=N-2\sum_{ij}\tau_{ij} z_i w_j+O(|w|^2),\qquad
       2\tau_{ij}=NP_{ij}-H_{B\setminus\{j\}\cup\{i\}} .      \tag{XXI.3}
\]
Take the Néel entry of the eigenvector equation for \(H\) minus \(N\) times the same equation for \(F\). The diagonal cancels. Each neighboring pair of strands has off-diagonal coefficient \(-1/2\) for this flip in the signed basis. We obtain
\[
       N\gamma_n=\sum_{i\sim j}\tau_{ij},\qquad
       \gamma_n=\sum_{i\sim j}\tau_{ij}\quad\text{with \(j\) fixed
                     in the second sum}.                     \tag{XXI.4}
\]
In the first sum count each pair once with even endpoint first. In the second equality use the same symmetry among the \(N\) odd strands. These are identities for the full spacing by XIII.1.

## XXI.3 A positive measure for each winding

Apply (XXI.1) to the fractional-linear map \(M(t)=i(1+t)/(1-t)\). If \(|z_i|,|w_j|<1\) then all new variables are strictly upper. Thus the polynomial of \(F\) in flip coordinates has no zero in this polydisk. At \(w_j=0\) the statement still holds directly by (XXI.1) after multiplication by \(\prod_j w_j\), since the factor from \(d_1-c_2y_j\) becomes \(1+w_j\). The new ratio is \(\tfrac i2(g+h-d)\). Rotating \(z\) by a common phase and \(w\) by the inverse phase leaves \(h\) fixed and multiplies \(g,d\) by the phase and its inverse respectively, by their degrees. Thus
\[
                \Re h\ >\ |g-\bar d| \qquad
                    (|z_i|,|w_j|<1).                          \tag{XXI.5}
\]

Let \(q=2\pi k/n\), \(0\le k<n\). Define polynomials \(P_q(\lambda),Q_q(\lambda)\) by taking the \(F,H\) flip polynomials at \(z_i=e^{iq x(i)},\ w_j=\lambda e^{-iq x(j)}\). Thus
\[
  P_q(\lambda)=\sum_{|D|=N}F_D\,
   e^{iq(\sum_{i\in D}x(i)-\sum_{j\in B}x(j))}
                         \lambda^{|D\cap A|},                 \tag{XXI.6}
\]
and \(Q_q\) has \(H_D\) instead. Unlike (XIX.3) this uses normalized **amplitudes** per strand word. Both have real coefficients by site reflection. By complementation \(P_q\) is reciprocal up to \((-1)^{bk}\) and \(Q_q\) is reciprocal up to the opposite sign. Indeed the sum of the even-site positions minus that of the odd-site positions with strand multiplicity is \(-nb/2\). We have \(P_q(0)=1,\ Q_q(0)=N\). For \(|\lambda|<1\) one can replace the unit amplitudes on the even sites by a common factor \(r\in(|\lambda|,1)\) and divide the odd amplitudes by \(r\). The polynomials are unchanged. By (XXI.5) and reciprocity every root of \(P_q\) has modulus one, and \(Q_q/(N P_q)\) has strictly positive real part inside the circle.

There is a probability measure \(\nu_q\) supported on these roots such that
\[
 \frac{Q_q(\lambda)}{N P_q(\lambda)}
       =\int \frac{1+\bar\zeta\lambda}{1-\bar\zeta\lambda}
                                             \,d\nu_q(\zeta).
                                                               \tag{XXI.7}
\]
Here is a direct proof. The rational function is imaginary on the circle off its poles by the two reflection identities. At a pole \(\zeta\), use \(u=1-\bar\zeta\lambda\). Approaching along rays of argument in \((-\pi/2,\pi/2)\), a leading term \(c/u^j\) cannot have nonnegative real part on all these rays if \(j>1\), and for \(j=1\) one must have \(c>0\) real. Subtract the kernel at that point with coefficient \(c/2\). After all such subtractions the remainder is constant, being rational without poles and bounded at infinity. It is imaginary by the boundary values and real at zero, hence zero. The weights sum to one by evaluation at zero. Conjugate poles have equal weights. No nonvanishing assumption on residues at common zeros is needed.

In particular define
\[
 A_q=\frac1N\sum_{ij}\tau_{ij}e^{iq(x(i)-x(j))}.
\]
By the derivative at zero of (XXI.7) and by (XXI.3),
\[
 A_q=-\int\Re\zeta\,d\nu_q(\zeta),\qquad
 \boxed{\displaystyle\gamma_n=\frac2n\sum_{k=0}^{n-1}
                           \cos(2\pi k/n)\,A_{2\pi k/n}}.      \tag{XXI.8}
\]
Indeed summing the complex exponentials on the right gives the two neighboring displacements modulo \(n\), distinct since \(n\ge4\), and (XXI.4) applies. Always \(|A_q|\le1,\ A_0=1,\ A_{q+\pi}=-A_q\) by (XXI.2) and the opposite parities of the sublattices.

## XXI.4 A parity restriction on the supporting roots

At \(q\ne\pi\) we have
\[
 \begin{array}{ll}
 P_q(1)>0 &\text{if }bk\text{ is even},\\
 P_q(1)=0,\quad P_q'(1)\ne0 &\text{if }bk\text{ is odd}.
 \end{array}                                                  \tag{XXI.9}
\]
Here is an independent check that this applies to the amplitude polynomial. Use \({\cal F}\) of (XIX.2) with the Néel vector on the bra side and the ground vector on the ket side, and \(\theta_x=q x\). The Néel monomial is admissible. The restriction to \(v_i=u\) is
\[
      {\cal F}(u{\bf1})=
       2^{-N} e^{i\pi kS-iNu}P_q(e^{2iu}) .
\]
To verify this, rotate the \(y\)-axis to the \(z\)-axis by a common rotation around \(x\). The ground state is invariant. Each Néel spin in the bra becomes an equatorial spin with equal-modulus coordinates, in opposite directions on the two sublattices. The relative sign of a flipped even down strand in the physical ground vector is cancelled by the opposite equatorial directions, since flips occur equally often on the two sublattices. The two spinor phases of the unflipped even-up and odd-down entries cancel in their product for that common \(x\)-rotation. Thus the diagonal twist calculation is exactly (XIX.3) with the stated factor and amplitudes.

If the value at zero vanishes, the lowest Taylor term in all the \(v_i\)'s is as in XIX.2, with transitive union of supports. In the translation check one additionally uses that the reversed Néel bra differs from the original by a common \(\pi\) rotation around \(y\) up to sign, and this rotation commutes with the insertions and fixes the ground state. In the variables \(u_i=(s_{x(i)}\theta_{x(i)}+v_i)/2\), write \(f\) for this multivariate overlap. For neighboring \(i\in A,j\in B\) put \(c=\cos(u_i+u_j)\), \(s=\sin(u_i+u_j)\). Inserting the operator \(B_{ij}\) of XIX immediately against the ket gives
\[
                    c^2(f-\partial_{u_i}\partial_{u_j}f)
                            -cs(\partial_{u_i}f+\partial_{u_j}f).
                                                               \tag{XXI.10}
\]
Indeed the physical local bras after rotation are \((\cos u_i,-\sin u_i)\), \((-\sin u_j,\cos u_j)\). Together with the derivatives each gives an orthonormal basis. The overlaps of the unnormalized singlet with the four product bras in these bases are \(c,-s,-s,-c\), which proves (XXI.10). Summing over neighboring pairs must give a scalar multiple of \(f\). If the order of the zero were at least two, in degree two less than that order only the mixed derivatives could contribute. Each has factor \(-4\cos^2(q/2)\ne0\) in the \(v\) coordinates, and all leading monomials have one sign. Thus no neighboring pair can occur in a leading monomial, contrary to the connected-graph argument in XIX.2. This proves simplicity. Reciprocal symmetry, reality and unit-modulus roots now prove (XXI.9) as in XIX.4. At \(q=\pi\) all roots are \(+1\), since \(P_0(\lambda)=(1+\lambda)^N\) by singlet invariance in (XXI.1) or the upper shear, and \(P_\pi(\lambda)=P_0(-\lambda)\).

**Proved consequence of the calculation.** For all integer spins the measures in (XXI.8), except at \(q=\pi\), put no mass at \(+1\). The missing estimate for the nonasymptotic spins is a lower bound on the *average* in (XXI.8) independent of the ring. For example, (XXI.9) alone contains no uniform separation from \(+1\) and does not compare the different pole weights.

