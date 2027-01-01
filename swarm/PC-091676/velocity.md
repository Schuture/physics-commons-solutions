# What measurements determine the state?

**Status. Proved.** The example in [invisible.md](invisible.md) makes every initial harmonic DOS moment and current identical, while changing transport. We show first how these quantities include the entire local polynomial trace hierarchy of the NLS field. Even adding effective tracer speeds at every spectral point outside the deformed region does not distinguish that pair. In the other direction, the effective speed as a function on the *whole upper half-plane* determines the areal density by a scalar differential inversion. It has no critical points there.

## 1. Actual local charges and their fluxes

Here \(x,t\) are physical coordinates, \(z=\xi+i\eta\) is spectral. Use the normalized Darboux matrix \(D\) of (8) in [proof.md](proof.md), before any channel division. At infinity use series in \(1/z\), with \([k]\) denoting the coefficient of \(z^{-k}\). Write \(r=D_{21}/D_{11}\). Then
\[
 \begin{split}
   r_x&=-\bar q+2iz r-q r^2,\qquad r=\bar q/(2iz)+O(z^{-2}),\\
   \partial_x\log D_{11}&=q r,\\
   \partial_t\log D_{11}&=i|q|^2+(2z q+i q_x)r .
 \end{split}
\]
These follow from the two Lax equations on the first column, with the exponential removed. The first equation uniquely recurses for the coefficients in differential polynomials of \(q,\bar q\). For each positive integer \(k\), set
\[
   C_k=\Re\{(ik/2)[k]\log D_{11}\},\quad
   \rho_k=\Re\{(ik/2)[k](qr)\},\quad
   j_k=-\Re\{(ik/2)[k](i|q|^2+(2z q+i q_x)r)\}.
\]
Thus \(\rho_k=\partial_x C_k,\ j_k=-\partial_t C_k\), and the densities and currents are local, with \(\partial_t\rho_k+\partial_x j_k=0\). For example \(\rho_1=|q|^2/4,\ j_1=\Im(\bar q q_x)/2\). For each fixed \(k\), the limiting local field of [local-law.md](local-law.md) satisfies
\[
 \mathbb E\rho_k=\int\Im(z^k)\, f\,dA,\qquad
 \mathbb E j_k=\int\Im(z^k)\, s f\,dA.                                    \tag{V1}
\]
The same formulas hold for Euler-scale spatial averages in probability, integrating their right sides over the observation interval and dividing by its width.

For a proof at a cut, \(D_{11}=E_{11}B_+\) in (L8). The coefficient of \(\log\beta_i\) is \(-2i\Im(z_i^k)/k\). The contribution of \(\log E_{11}\) is a polynomial in the first \(k\) Laurent coefficients and has uniformly bounded moments by §6 of the local proof. Hence
\[
       C_k(LX,LT)=\sum_{s_i=+1}\Im(z_i^k)+O_{\Pr}(1).
\]
The signs in this formula are those maximizing (14). The error is bounded in every fixed mean power. By (15) and the empirical law of the reference signs, \(C_k/L\) converges in \(L^1\) to \(\int\Im(z^k)F(X,T,z)\,dA(z)\), uniformly in the choice of a deterministic point in a compact region. For the maximizing sum use the deterministic \(O(N)\) bound on the exceptional event. The convergence of expectations of \(\rho_k,j_k\) to continuous local means is also uniform on such compacts. Indeed (L4) and uniform integrability apply along every sequence of base points tending to a given one. This implies continuity of the limit by diagonal selection and uniform convergence by compactness.

Integrate the two derivative identities for \(C_k\), in space and time respectively, take expectations, rescale and pass to the limit. Differentiating the limiting interval identities gives (V1) since \(F_X=f,\ -F_T=sf\). For spatial averages of either observable, the variance tends to zero by double integration of the covariance over slow positions. Indeed at distinct macroscopic positions and equal time the two local jets converge jointly to independent ones, by the two-point construction in §3 of [edges.md](edges.md). In that argument the Laurent coefficients converge jointly by convergence of the matrices on a circle at infinity, and the jet identities of the local proof apply. Uniform moment bounds justify convergence of covariances and dominated convergence. This proves the assertions. Neither (V1) nor equality of all these means asserts equality of the full joint statistics of the jets.

## 2. The velocity in the spectral plane

At a fixed local state let \(f\) be bounded of compact support in \(\mathbb H\), with \(Kf\le1-c\) on the support. Put
\[
    u=\eta-Gf,\qquad w=\eta\xi-G(f t),\qquad
        t=w/u=-s/4 .
\]
For the rest of this proof \(t\) denotes the normalized velocity, extended to the whole half-plane by the trial-particle equation. In particular \(t=\xi\) in vacuum. Then
\[
           \nabla\cdot(u^2\nabla t)=0
\]
in spectral coordinates since \(\Delta w=2\pi f t,\ \Delta u=2\pi f\). Let \(\Psi\) be its real stream function with
\[
        \Psi_\xi=-u^2 t_\eta,\qquad \Psi_\eta=u^2 t_\xi,
        \qquad \Psi(\xi,0)=0.
\]
We claim that
\[
              (\xi,\eta)\longmapsto(t,\Psi)                              \tag{V2}
\]
is an orientation-preserving diffeomorphism of the upper half-plane onto the upper half-plane, with Jacobian \(u^2|\nabla t|^2>0\). We mean at least \(C^1\) with \(C^1\) inverse. This is related to the planar theory of conductivity equations, for example [Alessandrini and Nesi](https://arts.units.it/retrieve/handle/11368/2931681/244264/98%20Alessandrini%20Nesi.pdf), §2. We give the argument including the behavior at the line where the coefficient degenerates.

First \(u>0\) by the maximum-principle argument of the main proof, with coefficient \(2\pi f/u\) extended by zero off the support. The potentials are \(C^{1,\alpha}\) on interior compacts for every \(0<\alpha<1\). For instance the gradient kernel is \(O(1/|z-w|)\) locally and its difference at points distance \(d\) apart integrates to \(O(d(1+|\log d|))\) by splitting at radius \(2d\). Thus \(\Delta t=-2\nabla\log u\cdot\nabla t\) has locally Hölder right side, giving \(t\in C^{2,\alpha}_{\rm loc}\) by interior Poisson regularity. At the real line both potentials extend harmonically and oddly, and \(u_\eta>0\) by the boundary point lemma. Thus the quotient extends smoothly there. The stream function exists by simple connectivity, extends to the boundary, and is constant on the real line since \(u\) vanishes. Normalize that constant to zero.

Uniformly at infinity with \(R=|z|\),
\[
 u/\eta=1+O(R^{-2}),\quad t=\xi+O(R^{-1}),\quad
 \nabla t=(1,0)+O(R^{-2}),\quad \Psi=\eta^3/3+O(\eta).                   \tag{V3}
\]
Indeed \(G(z,z')/\eta=\log(1+4\eta\eta'/|z-z'|^2)/(2\eta)\) for compact source \(z'\) is \(O(R^{-2})\) with gradient \(O(R^{-3})\), using the smooth quotient \(\log(1+a)/a\) at zero. Divide both potentials by \(\eta\) to obtain the assertions about \(t\). Then \(u^2t_\xi-\eta^2=O(1)\) globally, so integrate vertically for the last estimate.

For clarity any zero of \(\nabla t\) has a positive local branching index for (V2). Write \(p=t_\xi-i t_\eta\), using \(\partial_{\bar z}=(\partial_\xi+i\partial_\eta)/2\). The equation gives \(|\partial_{\bar z}p|\le C|p|\) locally. Thus \(p=e^H h\) on each small disk, \(H\) continuous and \(h\) holomorphic. To verify this, set \(a=(\partial_{\bar z}p)/p\) where nonzero, zero otherwise, and cut it off outside a larger interior disk. Convolve with \(1/(\pi z)\) to get the continuous \(H\) with \(\partial_{\bar z} H=a\) distributionally. Continuity follows from local integrability and translation of the kernel. The distributional product identity \(\partial_{\bar z}(e^{-H}p)=0\) follows by mollifying \(H\) on smaller disks, using uniform convergence and local \(L^1\) convergence of \(\partial_{\bar z}H\) of the mollifications. A continuous distributional solution is holomorphic by the same mollification and local uniform convergence. Since \(p\) is nonzero at infinity, overlap of disks precludes an identically zero factor on any disk.

Near any \(z_0\) we therefore have \(p=c(z-z_0)^j+o(|z-z_0|^j)\) for an integer \(j\ge0,\ c\ne0\). Integrating on radial segments gives the leading increments of \(t,\Psi\) as the real part and \(u(z_0)^2\) times the imaginary part of \(c(z-z_0)^{j+1}/(j+1)\), respectively, with remainders \(o(|z-z_0|^{j+1})\). The local winding about the image is \(j+1\), and each preimage is isolated. This also implies openness by degree on small circles.

For any target with nonzero second coordinate, use a large rectangle \([-R,R]\times[0,R]\). On its boundary the straight-line homotopy of (V2) to \((\xi,\eta^3/3)\) avoids the target by (V3) and the bottom normalization. All possible preimages are in the rectangle for large \(R\). The boundary degree is one above the real line and zero below. It equals the sum of the positive local indices by removing disjoint small disks around the finitely many preimages. Thus there is exactly one, with \(j=0\), for every target above the line, and none for a target below. An interior image on the line would contradict openness. This proves (V2).

## 3. Inversion from the speed function

Through any point solve using **only** \(t=-s/4\) the ordinary differential equation in the spectral plane
\[
                \frac{dz}{da}=\frac{\nabla t}{|\nabla t|^2},\qquad a=t(z)
\]
where the right side is a real two-vector. By (V2) these are exactly the lines of constant \(\Psi\), parameterized by \(a\), existing for \(-\infty<a<\infty\). In particular \(|z(a)|\to\infty\) as \(a\to+\infty\). Along them,
\[
 \boxed{\displaystyle
  \log\frac{u}{\eta}(z(a))
       =\int_a^\infty
          \frac{\Delta t+2t_\eta/\eta}{2|\nabla t|^2}(z(l))\,dl,\qquad
                       f=\frac{\Delta u}{2\pi}.}                         \tag{V4}
\]
Indeed differentiate the left side along the line, use the equation of §2 and normalize at infinity by (V3). The integral converges, also absolutely by the \(O(R^{-3})\) bound for \(\nabla\log(u/\eta)\) and \(t=\xi+O(R^{-1})\). The last formula is distributional, determining the bounded density up to null sets. Thus there is no ambiguity from harmonic shielding if the speeds are known throughout the spectral plane, including in the gas. Differentiating measured speeds could be ill-conditioned. This is an identifiability result, without a finite-data inversion guarantee.

Outside the deformed rectangle in [invisible.md](invisible.md), both \(u,w\) stay unchanged at every initial point, hence so do all the exterior tracer speeds. Inside, (V4) forces some speed change because the densities change. The same two potentials thus explain both the blindness of exterior probes and the information in an interior measurement. See [tracers.md](tracers.md) for the link between the velocity and bound states in the finite field.

