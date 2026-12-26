# XIII. Short rings, the triplet and a rotation in the trace

**Proved.** Sections XIII–XV are a strengthening. They give the rate of (XII.6) for the **infimum** over all even lengths too. They can be omitted for the liminf statement, or for existence of a spin-dependent positive lower bound at all lengths, already obtained in XII.

## XIII.1 A finite-ring inequality

Use \(n\) sites and write \(\epsilon_m\) for the minimum at total magnetization \(m\). We will use
\[
       \gamma_n=\epsilon_1-\epsilon_0\ge 2/n .                  \tag{XIII.1}
\]
These inequalities hold for either spin parity. This is [Y, Proposition 2.1, (2.1)–(2.3)] with the spin arbitrary. The first equality for arbitrary spins is also in [W, Theorem 1]. We include the proof to check the extension and the role of the full spectrum. It uses the argument of [Y, Lemma 2.2 and (2.7)–(2.8)].

Use \(2S\) strands per site as in I, label the up strands by a subset of all the strands, and apply the sign change of XII. For an occupation-preserving matrix \(D\) with entries indexed by these sets, use its polynomial
\[
                \sum_{A,B}D(A,B)x^A y^{B^c},
\]
writing a monomial as the product over its index set. Call a polynomial stable if it has no zero when all arguments have strictly positive imaginary parts, allowing the zero polynomial separately. Stability holds for disjoint products, and taking the coefficient of the product of *all* intermediate variables in the product of two symbols gives the symbol of the matrix product. Coefficient extraction preserves stability. Indeed bounded-degree coefficient limits preserve it unless identically zero, by restricting to a complex line through a putative zero with nonidentically zero limit and using the change of argument on a small surrounding circle. This also allows real specialization as a limit. The top coefficient in one variable is obtained by a scaled limit at \(iR\) as \(R\to\infty\), so the degree does not drop with all other arguments in the upper half-plane. A derivative in that variable preserves stability since the logarithmic derivative, when the degree is positive, is a sum of reciprocals of differences from roots in the closed lower half-plane and has negative imaginary part. Differentiate and set to zero for extraction.

A real homogeneous quadratic with nonnegative coefficients, not zero, is stable exactly when its Hessian has one positive eigenvalue. For any imaginary part \(s>0\) coordinatewise the quadratic is strictly positive there as a real form. A zero with real part \(b\) requires \(b\) orthogonal to \(s\) for that form and of the same positive squared length. Such a vector exists exactly if there is a second positive direction, by splitting off the line through \(s\). On a pair of neighboring strands the signed interaction is \(1/4-|\psi\rangle\langle\psi|/2\), \(\psi=|10\rangle+|01\rangle\). Its heat symbol up to a positive scalar and the on-site pair averaging symbol are
\[
 (x+u)(y+v)+c(x+y)(u+v),\quad
 \tfrac12((x+u)(y+v)+(x+v)(y+u)),\qquad c=(e^t-1)/2
\]
at time \(t\ge0\). Their Hessian eigenvalues are \(2+2c,-2c,-2,0\) and \(2,0,-1,-1\) by multiplication in the four sum and difference directions. An unused strand gives \(x+u\). All have nonnegative coefficients.

On a site cycles of adjacent pair averages tend to the symmetric projection. On the orthogonal complement of their common fixed space the cycle has norm strictly less than one by compactness, since equality would require each projection to fix the input. The common space is invariant under all permutations. The sum of the signed strand interactions restricts to the signed physical Hamiltonian \(H'\) and respects the symmetric projections. Thus
\[
           D_r=W e^{-rH'} W^T
\]
has nonnegative entries and stable symbol for all real \(r>0\), with \(W\) the isometric inclusion into strands (each occupancy maps to the normalized uniform sum of its words). Use pair heat products of step \(r/k\) and the projections at both ends, with convergence from the norm estimate \(O(k^{-2})\) per step at fixed size as in XII. This argument includes one strand per site.

At filling \(k=nS\) take sets \(A=I\cup\{i\},A'=I\cup\{j\}\) differing by one exchange and put \(U=A\cup A'\). Set \(d_X=D_r(X,X),\ c_*=D_r(A,A')\). In the variables outside \(i,j\) extract the monomial \(x^I y^{U^c}\), including zero powers on every other outside variable. The remaining quadratic is
\[
 d_U x_i x_j+d_I y_i y_j+d_A x_i y_j+d_{A'}x_j y_i
                         +c_*(x_i y_i+x_j y_j).
\]
With \(a=d_U d_I,\ b=d_A d_{A'},\ e=c_*^2\), the Hessian determinant is \((a-b-e)^2-4be\le0\). Thus \((\sqrt b-\sqrt e)^2\le a\), and positivity of the matrix \(D_r\) gives \(0\le b-e\le 2\sqrt{ab}\).

Let \(\epsilon_{0,2}\) be the second eigenvalue at zero magnetization. By the connectivity argument of XII.2 the first eigenvector embeds as a strictly positive vector on all \(k\)-sets. The embedded second vector is independent of it, so their ratio differs across some single exchange, since the graph of all single exchanges is connected. For that fixed pair, expanding the principal minor of \(D_r\) by its eigenvectors gives a sum of squares of two-row minors times the two eigenvalue factors. The first two alone give the lower bound \(\eta e^{-r(\epsilon_0+\epsilon_{0,2})}\) with \(\eta>0\). The upper bound just found is at most \(2e^{-r(\epsilon_0+\epsilon_1)}\), using spin reversal and the operator norms on the three sectors. Sending \(r\) to infinity shows \(\epsilon_{0,2}\ge\epsilon_1\). By the multiplet argument of XII this proves the equality in (XIII.1). To see that a triplet occurs, in the product of strand singlets between paired even and odd sites replace one singlet by \(|11\rangle\) and project onto the symmetric subspaces. This has magnetization one and is killed by the raising operator. It is nonzero since after the sign change it has nonnegative coefficients up to one common sign with a positive entry. It has nonzero overlap with the lowest vector at magnetization one by the same connectivity argument. That vector has definite total spin by simplicity, so has spin one.

For the lower bound introduce arbitrary real fields \(b_i\) on bonds and minimize the lowest eigenvalue of
\[
 H_n+\sum_i\big[b_i^2/2-b_i(S_i^z+S_{i+1}^z)\big].
\]
A minimizer exists by quadratic growth. Take one with fewest nonzero fields. If some field is nonzero cut through that bond and the opposite one, identifying the right basis with the time-reversed reflected left basis. Represent a normalized lowest vector by its coefficient matrix \(C\), of Hilbert–Schmidt norm one. On a cut edge the spin sum in a component acts by \(LC-CL\) with \(L\) the corresponding left spin matrix, since the reflected matrix is \(-\bar L\). Completing the three squares, the cut energy plus \(S(S+1)\) is half the sum of \(\|LC-CL-bC\|_{\rm HS}^2\), with \(b\) its field on the \(z\) component only. Put \(P=(CC^*)^{1/2}, Q=(C^*C)^{1/2}\). Then
\[
 \|LC-CL-bC\|_{\rm HS}^2\ge
 \tfrac12\big(\|LP-PL\|_{\rm HS}^2+\|LQ-QL\|_{\rm HS}^2\big).
\]
For \(C=U\operatorname{diag}(s_i)V^*\), let \(A=U^*LU,B=V^*LV\). The difference is \(\sum_i s_i^2|A_{ii}-B_{ii}-b|^2+2\sum_{i<j}s_i s_j|A_{ij}-B_{ij}|^2\).

Reflect each half onto the opposite one reversing its internal fields on reflection, set the two cut fields to zero, and take respectively the trial matrices \(P,Q\). Their mean internal energy is unchanged, since the two original reduced matrices are \(P^2\) on the left and \(\overline{Q^2}\) on the right, and the copied operator is the conjugate of the retained one. Both trials have norm one and their mean total energy cannot increase. Thus both are minimizing, although their mean number of nonzero fields has dropped, impossible. The minimum is at zero. Taking every field \(2m/n\) yields \(\epsilon_m\ge\epsilon_0+2m^2/n\), proving (XIII.1).

## XIII.2 Interpolation for a temporal half-turn

For an integer spin define
\[
 Z_\pi(n,t)=\operatorname{Tr}\big[e^{-tH_n}\exp(i\pi\textstyle\sum_x S^z_x)\big],
              \qquad F_\pi=\log Z_\pi .
\]
Insert \(\exp(i\pi S^z)\) in the one-site trace of \(T_J\) in XII.1. The matrices are still symmetric and real by the same antiunitary, and the expansion now gives \(Z_\pi\) in the limit. Their empty-empty entry is \((-1)^S\), so \(Z_\pi\ge1\) by even powers. Thus \(F_\pi\) and \(F\) are convex in even lengths, by Hölder for each finite power list followed by passage to the limit. We also have \(F_\pi\le F\) and \(F(n,t)/n\) nonincreasing in even \(n\) by the power norm inequality (divide the powers by their sum at the smaller exponent).

Let \(r<n\le u\le 2r\) be even. For \(t\ge t_0\) suppose
\[
       D(r,t_0)\le P,\qquad Z_\pi(u,t)/Z(u,t)\ge1-\epsilon,
                   \qquad P\ge1,\quad 0\le\epsilon\le 1/2 .
\]
Then
\[
 4e^{-t\gamma_n-4P}
 \le 1-\frac{Z_\pi(n,t)}{Z(n,t)}
 \le 4\epsilon+\frac{u-n}{u-r}\frac{t}{t_0}P .               \tag{XIII.2}
\]
Indeed the normalized temporal sum \(R_n(t)=e^{tE_0(n)}Z(n,t)\) is bounded by \(R_n(t_0)\le\exp p(n,t_0)\le e^{4P}\) by XII.2. The states of magnetization \(1,-1\) at the gap each contribute twice their Boltzmann weight to the difference. For the right bound convexity at \(n,u,2u\) gives
\[
 F_\pi(n,t)\ge(2-n/u)F_\pi(u,t)-(1-n/u)F_\pi(2u,t)
                  \ge (n/u)F(u,t)-4\epsilon .
\]
Convexity at \(r,n,u\) gives \(F(n,t)\le (n/u)F(u,t)+\frac{u-n}{u-r}q(r,t)\), since \(F(u,t)/u\ge F(2r,t)/(2r)\). Finally \(q(r,t)\le(t/t_0)[q(r,t_0)+p(2r,t_0)]\le(t/t_0)P\), by the time power norm at \(r\) and \(\log R_{2r}(t_0)\le p(2r,t_0)\) at \(2r\). Use \(1-e^{-x}\le x\).

## XIII.3 A classical estimate at finite width

Use a classical cylinder closed with a proper rotation \(A\) across the time seam. Write its nearest-neighbor integrals as \(Z_b^{\rm cl}(l,w;A)\) at width \(l\) and height \(w\). With \(B=1+bl\), for \(w\ge3\) and whenever the right side is sufficiently small,
\[
 \left|\frac{Z_b^{\rm cl}(l,w;A)}{Z_b^{\rm cl}(l,w;1)}-1\right|
               \le C B^3 \exp[-c(w-2)/B].                     \tag{XIII.3}
\]
Here no uniformity as \(l\to\infty\) at fixed aspect is intended. The gain from using this estimate will be that the **shorter** classical history has a much smaller bare coupling.

Use normalized Haar measure on \(SO(3)\), equivalently the uniform frame measure described in G.1. One may realize it by a uniform unit quaternion acting by conjugation on imaginary quaternions. Left and right multiplication preserve the area of the unit three-sphere, and every rotation has such a representative \(\cos(\theta/2)+a\sin(\theta/2)\) for a unit axis \(a\), by quaternion multiplication. A ball of angles at most \(x\le1\) therefore has measure at least \(c x^3\) by spherical polar integration.

For any two rows of spins \(v_i,v_i'\) consider the probability density
\[
             p(g)\ \propto\ \exp(b\textstyle\sum_{i\le l} v_i\cdot g v'_i).
\]
Logarithmic second derivatives along unit speed right rotations have modulus \(\le bl\). Integrating about a maximum on a ball of radius \(B^{-1/2}\) gives \(\|p\|_\infty\le C B^{3/2}\). For any fixed unit generator let \(\partial\) denote the derivative along its rotations. Invariance gives \(\int p|\partial\log p|^2=-\int p\partial^2\log p\le bl\). Thus \(\int|\partial p|\le\sqrt{bl}\) and the overlap mass \(\int\min(p(g),p(gh))\,dg\) is at least \(1/2\) for every rotation \(h\) through angle at most \(B^{-1/2}\).

On mean-zero \(L^2\) write \(R_g f(x)=f(xg)\) and \(v=\int p(g)R_g f\,dg\). The mean under \(p\) of \(\|R_g f-v\|_2^2\) is \(\sigma^2=\|f\|_2^2-\|v\|_2^2\). For a small \(h\) as above integrate \(\|R_g f-R_{gh} f\|_2^2\) against the overlap. The integrand is constant in \(g\), so \(\|f-R_h f\|_2^2\le8\sigma^2\). Every rotation is a product of at most \(1+\pi\sqrt B\) such rotations. The triangle inequality and averaging over all rotations give \(2\|f\|_2^2\le C B\sigma^2\). The convolution thus contracts mean-zero functions by a factor at most \(1-c/B\). The same proof applies to inverse densities, exchanging the two rows. A convolution of \(w\) such densities differs from one uniformly by at most \(C B^3 e^{-c(w-2)/B}\), applying the contraction to the centred last density and Cauchy–Schwarz at the first.

In the original area integrals rotate each row by an independent Haar element. Horizontal weights do not change. The vertical weights give these densities times their normalizations. If the row rotations start at \(g_1\), their relative rotations multiply to \(g_1^{-1}A g_1\). Integrating the intermediate Haar elements gives exactly the convolution at that point, by the substitutions \(g_j^{-1}g_{j+1}\). All other factors are positive and independent of \(A\). Integrating the uniform upper and lower estimates and taking the ratio gives (XIII.3).
