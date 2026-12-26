# I. Exact time slices and localization of the phase

**Proved.** Statements in this section concern finite systems. All spin operators have the normalization of the problem. Use \(\ell\) for the even spatial circumference, \(w\) for the number of time slices, \(n=2S\), \(b_*=S/2=n/4\), and \(s_x=(-1)^x\). Both coordinates are periodic, indexed from zero. A step has duration \(\tau/S\). Set
\[
 {\cal Z}(\ell,w)=\operatorname{Tr}\exp[-(w\tau/S)(H_\ell+\ell S^2)].
\]
The scalar shift cancels in every comparison of log partition functions in which area cancels.

## I.1 Exact integrand

Realize spin \(S\) in the symmetric tensor power of \(n\) copies of \(\mathbb C^2\), with generators \(\sum_a \sigma_a^\mu/2\) where \(\sigma^\mu\) are the Pauli matrices. The basis with \(r\) down spins has \(S^z=S-r\) and \(S^+\) matrix element \(\sqrt{r(n-r+1)}\) to \(r-1\), by counting flips. This also identifies the realization from the question by the usual raising and lowering argument. Write \(P_{xa,yc}\) for the swap of two individual copies. Since \(2P=1+\sum_\mu\sigma^\mu\otimes\sigma^\mu\),
\[
 H_\ell+\ell S^2=\frac12\sum_{x,a,c}P_{xa,(x+1)c}
\]
on the physical space. The full sum commutes with site permutations. We may therefore use the unrestricted exponential
\[
 G=\exp\left[-\frac{\tau}{n}\sum_{x,a,c}P_{xa,(x+1)c}\right]
 \tag{I.1}
\]
between symmetric vectors.

For a unit real vector \(q_i\), \(i=(x,t)\), choose a unit two-spinor \(v_i\) with projector \(p(q_i)=(1+q_i\cdot\sigma)/2\). Write \(h_i=v_i\) on even sites and \(h_i=(-\bar v_{i,2},\bar v_{i,1})^T\) on odd sites. Thus \(h_i h_i^*=p(s_x q_i)\). Integrating the projector of \(h_i^{\otimes n}\) against normalized area \(d\omega(q_i)\) gives the symmetric projection divided by \(n+1\). Indeed the integral commutes with rotations, and has trace one in an irreducible representation. Inserting these identities gives the exact formula
\[
 {\cal Z}=(n+1)^{\ell w}
 \int\prod_t\left\langle\bigotimes_x h_{x,t+1}^{\otimes n},
 G\bigotimes_x h_{x,t}^{\otimes n}\right\rangle
 \prod_i d\omega(q_i).                                      \tag{I.2}
\]
There is no product-formula limit in (I.2).

We record a complex version. For a smooth real tangent field \(V_i=V_i(q)\) on the product of spheres put
\[
 q_i^c=\cosh |V_i|\,q_i+i\frac{\sinh |V_i|}{|V_i|}V_i,\qquad
 D_i=\exp((q_i\times V_i)\cdot\sigma/2).
\]
At zero the quotient has value one. Direct Pauli multiplication gives \(D_i p(s_x q_i)D_i^{-1}=p(s_x q_i^c)\). The integrand after the spinor contractions is a polynomial in the projectors at the vertices. On the complex quadric \(q\cdot q=1\) the area form \(q\cdot(dq\times dq)/2\), divided by \(4\pi\), is a closed holomorphic two-form. The product form times the polynomial is closed since it is holomorphic of top degree. Stokes' formula along \(uV\), \(0\le u\le1\), proves that (I.2) is unchanged if each ket is multiplied by \(D_i\), each bra on the same vertex by \(D_i^{-1}\) on its right, and the pulled-back area Jacobian is included. The bra is not the adjoint of the deformed ket.

## I.2 Exact parity identity

Write \({\rm ph}(a)=a/|a|\) and define
\[
 u_i={\rm ph}(v_{x,t+1}^*v_{x,t}),\qquad
 v_i^{\rm h}={\rm ph}(v_{x+1,t}^*v_{x,t}),\qquad
 F_i=\frac{u_i v_{i+\hat t}^{\rm h}}{u_{i+\hat x}v_i^{\rm h}} .
\]
Zero overlaps are null sets in the real parametrization. Equivalently choose an arbitrary phase in the chosen frames on a zero link. The plaquette \(F_i\) has modulus one and is independent of frames on the complement of this null set. For **integer** \(S\),
\[
 \prod_i u_i^{n s_x}=\prod_i F_i^{S s_x}.                    \tag{I.3}
\]
Horizontal phases cancel around time. A vertical phase has exponent \(S(s_x-s_{x-1})=2Ss_x\). The right side is a product of single-valued functions of four spins. Near four coincident spins their logarithms with value zero at coincidence are real analytic, as seen by multiplying the four rank-one projectors cyclically and taking the phase of their trace with the corresponding orientation. No assumption of small variations on the entire torus was made.

For half-odd-integer \(S\) the prescription \(\exp(iS s_x\arg F_i)\) with principal argument need not give (I.3). Here is a finite counterexample. Set all spinors equal to \((1,0)^T\) except at the four corners of a single plaquette in a torus of both sides at least four. In the cyclic order used by \(F\), take them to be
\[
 v_j=(\sqrt a,\sqrt{1-a}\,e^{ij\pi/2})^T,\quad j=0,1,2,3,\quad a=1/3 .
\]
On each of its four directed edges the phase angle is \(-\arctan 2\). The central plaquette alone needs a \(2\pi\) correction to the sum of those link angles in taking principal arguments. Adjacent plaquettes have just one reversed nonzero angle. The correction multiplies the product by \(-1\), regardless of the central parity. A constant configuration gives \(+1\). The counterexample also shows why an omitted global sign would be consequential.

## I.3 A normalization without small denominators

Extract \(u_i^{s_x}\) from the one-strand vertical dyad and write
\[
 A_i=u_i^{-s_x}D_i h_i h_{i+\hat t}^*D_{i+\hat t}^{-1}.
\]
At \(V=0\) its trace equals \(r_i=\sqrt{(1+q_i\cdot q_{i+\hat t})/2}\). Suppose the uniform deformation is small and vanishes at both ends when \(r_i<1/4\). At each such bad link replace \(A_i\) by \(A_i+\zeta_i\,1\), averaging independently over \(|\zeta_i|=1/5\) with uniform angle. Denote the resulting matrices, unchanged elsewhere, by \(B_i\), and set \(b_i=\operatorname{tr}B_i,\ R_i=B_i/b_i\). At a bad link \(3/20\le |b_i|\le 13/20\). Elsewhere \(|b_i|\ge1/8\) by smallness. All \(R_i\) have trace one and uniformly bounded trace norm. The added angle integral extracts the constant coefficient of a polynomial and is exact even though the same \(\zeta_i\) is used for all \(n\) strands at that link. Thus the new weight in (I.2), apart from the Jacobian and the factor \((n+1)^{\ell w}\), is
\[
 \mathbb E_\zeta\left[
 \prod_i F_i^{S s_x} b_i^{\,n}
 \prod_t\operatorname{Tr}\left(G\bigotimes_x R_{x,t}^{\otimes n}\right)
 \right].                                                   \tag{I.4}
\]
In particular no division by the overlap of nearly antipodal states will occur. All statements about exceptional choices of frames can be understood almost everywhere. The constant-coefficient operation is performed after the contour change, on the real parameters. There is no deformation of a discontinuous choice of phase or a cutoff.

## I.4 Symmetric branch convention

Here are precise conventions at singular sets when the logarithms of (I.4) are split among local terms. We use them for both periods of the comparison, each with both sides at least four. We may multiply the integrand by a product of local indicators excluding any zero nearest-neighbor overlap and any \(F_i=-1\). This leaves the integral unchanged. Indeed zero overlaps have measure zero by conditioning on one endpoint. The imaginary part of the corresponding cyclic trace of four projectors, on clearing the positive stereographic denominators, is a nonzero real polynomial. It is nonzero somewhere by taking three successive directions along the three different positive coordinate axes and repeating the first. Its zero set has measure zero, by induction in the number of variables using the finite root set in one variable and Fubini. Stereographic exceptions have measure zero too. On bad links the auxiliary angle can be integrated on \((-\pi,\pi)\), omitting the endpoints. For the scalar there, \(r_i+2\zeta_i\) can be on the negative real ray only at an omitted endpoint. Good scalar links have positive real part by the uniform smallness of the deformation.

Take the principal logarithms of the plaquettes and the scalar links on this domain. The exclusions concerning spins occur only on failed small-edge masks, since four sufficiently close spins give a plaquette near one. Keep each zero indicator as a single multiplier of the exceptional component containing its bad edge, using the full plaquette for a plaquette test. If a needed local argument is excluded, prescribe bounded dummy values, for example zero for the undefined phase logarithm, and at an exactly zero vertical overlap take the undeformed dyad for this dummy rule to be zero, the scalar \(2\zeta_i\) and the normalized matrix \(1/2\) times the identity, before multiplying by the indicator. The dummy choices can be made invariant under all the symmetries below. The modulus bounds needed **for the component** are then automatic when it is killed by a zero. The good-domain terms are unchanged. Equivalently all integrand identities may first be read off these null sets, then extended in this way. In particular a conjugation of an **individual** branch logarithm introduces no additive \(2\pi i\), even if its exponent will later be divided among several anchors. No selection of a globally continuous spinor frame is being made.
