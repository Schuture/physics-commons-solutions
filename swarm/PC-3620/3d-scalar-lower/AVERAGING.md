# Spectral averaging in one and two parameters

**Summary [proved].** This file proves the finite matrix estimates used in TWOSCALE.md. The principal one, (A8), is a two-shell bound for *perturbed* spectral windows. It applies when each matrix uses momenta in a small ball of radius of order \(r\), the two balls have separation at least \(10^4r\), and the window scales are at least \(r^2\). The shift parameter is three-dimensional. In cylindrical coordinates two of the coordinates can be taken to be the two free energies. Although the eigenvectors of the two matrices change with the parameters, their tensor products at a given energy pair obey an upper frame bound. The degeneracy near opposite momenta is handled separately.

## 1. Conventions [proved]

Take fixed finite index sets of momenta \(p\) in
\[
                    .75\le |p|\le 1.25 .
\]
Each set \(J\) will be inside one cube of side .01, called a large cube. Subsets are allowed. Use the notation
\[
 d_p(k)=|p+k|^2-1,\qquad D_J(k)=d_J(k)+E_J,\qquad E_J=E_J^*,\quad
                 \|E_J\|\le\delta\le10^{-32},                            \tag{A1}
\]
where \(d_J\) is the diagonal of free energies. The perturbation is independent of \(k\). In this file \(k\) denotes a **shift**. Use boxes centered at 0 with coordinate half-length at most .05. For a large cube choose \(e\) in the direction of one of its momenta. Everywhere in the boxes
\[
              I\le\partial_e D_J\le 3 I,\qquad
              \|\partial_v D_J\|\le 3 \quad (|v|=1)
\]
for sets in this cube, since \(|p+k|\le 1.25+\sqrt3\cdot .05\) and \(p\cdot e\ge.75-\sqrt3\cdot .01\).

Let \(P_u(D)=\mathbf1_{[-u,u]}(D)\),
\[
 F_u(D)=\frac{u^2}{D^2+u^2},\qquad G_{u,J}=F_u(d_J)^{1/2}.
\]
Use \(\|\cdot\|_2\) for the Hilbert-Schmidt norm and \(\|\cdot\|\) for the operator norm. Let \(Z\) be a fixed matrix from the second set of momenta to the first. Write
\[
             M(Z)=\sum_{p,p'}\frac{|Z_{pp'}|^2}{|p-p'|},                 \tag{A2}
\]
omitting pairs with \(p=p'\) and requiring the entries at these pairs to vanish whenever this notation is used.

## 2. A single longitudinal variable [proved]

On a line in direction \(e\) write \(k=k_\perp+x e\). On its intersection with a box,
\[
                   \int P_u(D_J(k))\,dx\le 4u I.                         \tag{A3}
\]
Here and below an integral inequality between self-adjoint matrices is in quadratic forms. Order the eigenvalues increasingly. Each ordered eigenvalue is strictly increasing with slope bounds 1 and 3 in difference quotients, by comparison of quadratic forms. The comparisons follow by maximizing the dimension of a subspace where the form after a scalar subtraction is negative. For any fixed energy \(\lambda\), each index thus has at most one root. At a root use an orthonormal eigenbasis for the repeated indices there. Such bases may be chosen measurably by projecting the coordinate basis to the eigenspaces and applying Gram-Schmidt with zero remainders omitted. The projections are measurable, for example by limits of \(F_a(D-\lambda)\) as \(a\downarrow0\).

Stack the resulting vectors from all roots at energy \(\lambda\) into \(X\), with their parameters on the diagonal of \(U\). Put \(B=\operatorname{diag}(2p\cdot e)\) and \(G=X^*X\). Then
\[
                   X^* B X+UG+GU
\]
is block diagonal by equal parameters, by subtracting the two eigenvalue equations and dividing by the parameter difference. Each diagonal block is a compression of \(B+2x I\), hence bounded above by 3. Also \(B\ge1.46 I\), \(\|U\|\le.087\). Testing on a top eigenvector of \(G\) gives \(\|X\|^2\le3/(1.46-.174)<2.34\). In fact \(B\le2.5 I\) and the numerator is at most \(2.5+.174=2.674\). We can use a slightly sharper bound directly. If \(p_0\) defined \(e\), then
\[
 \|X\|^2\le
 \frac{2|p_0|+2\sqrt3\cdot .01+.174}
      {2|p_0|-2\sqrt3\cdot .01-.174}<2 .
\]
The measure in \(x\) transported by an ordered eigenvalue is bounded by Lebesgue measure in \(\lambda\), since its inverse is 1-Lipschitz. Integrate over \([-u,u]\) and sum the indices, using \(XX^*\le2I\) at every \(\lambda\), to obtain (A3).

For a continuously differentiable matrix \(Y(k)\) with values in this momentum set, and any box \(Q\) of half-length at most .04, we also have
\[
 \int_Q\|P_u(D_J)Y\|_2^2\,dk\le
 10^5\frac{u}{l}\int_{Q^+}\big(\|Y\|_2^2+l^2\|\partial_eY\|_2^2\big)dk
                        \qquad(0<l\le2).                                \tag{A4}
\]
Here \(Q^+\) increases the coordinate half-length by .003. On lines in direction \(e\), tile by intervals of length \(b=.001l\), retaining those meeting \(Q\). For such an interval \(I_0\) write \(Y(x)=Y(a)+\int_a^xY'(z)dz\) with \(a\in I_0\). Square after applying \(P_u(x)\) using twice the sum of squares. For the integral term use Cauchy-Schwarz with length \(b\), then enlarge the integral in \(z\) of the squared norm to all of \(I_0\). Integrate in \(x\) by (A3) and average \(a\). This gives \(8u\int_{I_0}(\|Y\|_2^2/b+b\|Y'\|_2^2)\), as required after summation.

## 3. One free weight [proved]

For two sets \(J,K\) in possibly different large cubes, use \(D=D_J\), \(H=D_K\). For \(0<u,v\le2\), \(v\ge\delta\), we have
\[
 \int_Q\|P_u(D)Z G_{v,K}\|_2^2\,dk \le 10^9 uv M(Z),\qquad
 \int_Q\|P_u(D) Z P_v(H)\|_2^2\,dk\le10^{10}uv M(Z).                      \tag{A5}
\]
The box half-length is at most .04. First, cylindrical coordinates along \(p'-p\), with the two free energies as in CROSSINGS.md §3, give
\[
 \int_{\mathbb R^3}(G_{u,J})_{pp}^2(G_{v,K})_{p'p'}^2\,dk
                \le \frac{\pi^3 uv}{2|p-p'|}.                            \tag{A6}
\]
Indeed the volume element is the product of both energy differentials and the azimuthal differential divided by \(4|p-p'|\), and the integration region can be enlarged to the full plane of energies. Also
\(\|(v+iD)^{-1}(v+i d_J)\|\le2\) by (A1). Here \(i\) in an operator resolvent denotes the imaginary unit. It follows that \(P_v(D)\le 2F_v(D)\le8G_{v,J}^2\). This proves the first estimate of (A5) at once when \(u\ge v\), by using the corresponding comparison at \(u\) and (A6).

For \(u\le v\) use (A4) with \(l=v\) and \(Y=(v+iD)^{-1}Z G_{v,K}\). Pointwise
\[
 \|P_u Z G_{v,K}\|_2\le\sqrt{2}v\|P_uY\|_2,\qquad
 \|Y\|_2\le(2/v)\|G_{v,J} Z G_{v,K}\|_2,\qquad
 \|\partial_eY\|_2\le (12/v^2)\|G_{v,J} Z G_{v,K}\|_2 .
\]
Use the derivative of the inverse and the entrywise bound
\(|\partial_e G_{v,K}|\le3G_{v,K}/v\). This gives the first estimate by (A6), since \(2\cdot10^5(4+144)\pi^3/2<10^9\). The second follows by the comparison for \(P_v(H)\).

With \(L=1+\log(1/\delta)\), for \(0<u\le1\),
\[
 \int_Q \|P_u(D) Z G_{\delta,K}^{1/2}\|_2^2\,dk\le10^{11}L u\delta M(Z),\quad
 \int_Q \|F_u(D)^{1/2} Z G_{\delta,K}^{1/2}\|_2^2\,dk
                        \le10^{12}L u\delta M(Z).                         \tag{A7}
\]
To check this, all spectra of \(D,H,d_J,d_K\) are in \([-1,1]\) by (A1) in these boxes. Use \(v=\delta,2\delta,4\delta,\ldots\) ending at the first \(v\ge1\). Pointwise \(G_\delta\le4\sum_v(\delta/v)G_v^2\), since the first scale at or above the absolute free energy already suffices. There are at most \(3L\) terms. Apply (A5). For the second estimate use
\(F_u(D)\le4\sum_{w}(u/w)^2 P_w(D)\) with the analogous dyadic scales starting at \(u\). Then \(\sum_w u^2/w\le 2u\). These uses of matrix order inside squared norms are justified by taking traces of products with positive semidefinite matrices.

## 4. Two small balls [proved]

Suppose that all momenta in \(J\) are within \(4r\) of \(a\in J\), and those in \(K\) are within \(4r\) of \(b\in K\), where
\[
   0<r\le10^{-8},\qquad r^2=s\le\delta\le r,\qquad d=|b-a|\ge10^4r.
\]
Then, for a box \(Q\) of half-length at most .04,
\[
             \int_Q\|F_s(D)^{1/2}Z F_s(H)^{1/2}\|_2^2\,dk
                       \le 10^{12}s^2 M(Z).                              \tag{A8}
\]
It suffices to bound the integral with the factors replaced by \(P_u(D),P_v(H)\) by \(10^{10}uv M(Z)\) whenever \(s\le u,v\le2\). Indeed the last dyadic argument gives a factor at most 64. If \(\max(u,v)\ge\delta\), use (A5), exchanging the roles if necessary. We can therefore assume \(s\le u,v\le\delta\).

### 4.1 Coordinates and the narrow cylinder [proved]

Take \(e_1=(b-a)/d\), and write \(k+a=z e_1+\rho e_2\), with \(\rho\ge0\), \(e_2\) a unit vector in the perpendicular plane of azimuth \(\varphi\). Put
\[
 U=z^2+\rho^2-1,\qquad V=(z+d)^2+\rho^2-1 .
\]
Thus \(dk=dU\,dV\,d\varphi/(4d)\). For fixed \(\varphi\) write
\[
 D=(z^2+\rho^2)I+z A+\rho B+C,\qquad
 H=(z^2+\rho^2)I+z A'+\rho B'+C' ,
\]
with \(A,B,A',B'\) real diagonal and
\[
 \|A\|,\|B\|,\|B'\|,\|A'-2dI\|\le8r.
\]
These follow by expansion of (A1) with the offsets from \(a\) and \(b\). If both windows are nonempty, then \(|U|,|V|\le18r\) by comparison to the centers, since \(|a+k|,|b+k|<1.34\). Thus \(|z+d/2|\le18r/d\).

First consider \(0\le\rho<\rho_0=1000r/d\le.1\). On the contributing set we must have \(|z|>.8\) by the bound on \(U\), and then \(d>1\) by the bound on \(z+d/2\). In the tensor space, \(P_u(D)\otimes\overline{P_v(H)}\) is bounded by \(P_u(D)\otimes I\). The integral of the latter along any line varying \(z\), restricted to the contributing region, is at most \(10u I\). In detail, on each of \([.8,1.4]\), \([-1.4,-.8]\) the eigenvalues are monotone with absolute slope at least 1. At fixed energy the column matrix \(X\) of unit eigenvectors as in §2 has \(X^*AX+U_zX^*X+X^*XU_z\) block diagonal by equal \(z\), with norm at most 3. Here \(U_z\) is the diagonal of parameters. Taking a top Gram eigenvector gives \((1.6-8r)\|X\|^2\le3\) on either interval by sign. This proves the bound by integrating over \([-u,u]\). Integrating over the transverse disk now gives at most \(10\pi\cdot10^6 u r^2 I\), which is at most \(10^8 uv I\). In passing from tensor bounds to squared norms, identify a matrix \(Z\) with the vector of its entries. The quadratic form of \(P\otimes\overline{Q}\) is \(\|P Z Q\|_2^2\) for projections \(P,Q\). Also \(|p-p'|\le2.5\), so the narrow cylinder costs at most \(2.5\cdot10^8 uv M(Z)\).

### 4.2 A frame for energy pairs [proved]

Work on the remaining region \(\rho\ge\rho_0\), at fixed \(\varphi\). The map \((z,\rho)\mapsto(U,V)\) is one-to-one there. For any two points write \(h=\max(|\Delta U|,|\Delta V|)\). Then
\[
 |\Delta z|\le h/d,\qquad
 |\Delta\rho|\le (1+3/d)h/(2\rho_0)
\]
by subtracting the formulas and using \(|z|\le1.4\). Thus changes in \(D-UI\) and \(H-VI\) have norms at most \(8r(|\Delta z|+|\Delta\rho|)<.05h\), since \(d\le2.5\). For any fixed ordered indices \(i,j\), the map
\[
        (U,V)\longmapsto (\lambda_i(D),\mu_j(H))
\]
therefore differs from the identity by a map of Lipschitz constant at most .05 in the maximum norm. It is injective with inverse Lipschitz constant less than 2 on its image. Area measure transported to the energy plane is at most 4 times ordinary area. Indeed preimages of squares of side \(l\) are contained in squares of side \(2l\), and covers by squares give the claim. The maps have compact domains using closed boxes and \(\rho\ge\rho_0\), so their images and inverses are measurable.

Fix an energy pair \((\lambda,\mu)\). For each index pair having this value there is one parameter pair. At any given parameter pair take the tensor products of an orthonormal eigenbasis at \(\lambda\) of \(D\) and the complex conjugate of one at \(\mu\) of \(H\), indexed consistently as in §2. Let \(X\) stack **all** these vectors as columns \(x_i\), now using a single index for the list. We prove
\[
                                  XX^*\le 2 I .                            \tag{A9}
\]

For two distinct parameter pairs \((z_i,\rho_i),(z_j,\rho_j)\), subtract the two eigenvalue equations between the corresponding eigenvectors of \(D\). The row consisting of their two scalar matrix elements of
\(A+(z_i+z_j)I, B+(\rho_i+\rho_j)I\)
annihilates \((z_i-z_j,\rho_i-\rho_j)^t\). The corresponding conjugated row for \(H\) has the same property. Their determinant vanishes. Changing its sign, this reads
\[
 x_i^*\left[(\rho_i+\rho_j)(I\otimes A'-A\otimes I)
       +(z_i+z_j)(B\otimes I-I\otimes B')
       +B\otimes A'-A\otimes B'\right] x_j=0.                              \tag{A10}
\]
For example, the constant matrices \(C,C'\) have dropped out upon subtraction. The diagonal matrices in (A10) are real.

For **all** pairs, form the matrix of the left side of (A10) divided entrywise by \(2d(\rho_i+\rho_j)\), denoting it by \(N\). Put \(G=X^*X\). Then
\[
                              \|N-G\|\le .1\|G\| .                         \tag{A11}
\]
Indeed entrywise multiplication by \(1/(\rho_i+\rho_j)\) has operator norm as a map on matrices at most \(1/(2\rho_0)\), by representing the result on a matrix \(T\) as
\(\int_0^\infty \operatorname{diag}(e^{-y\rho_i}) T\operatorname{diag}(e^{-y\rho_i})dy\).
The first term of (A10) after division differs from \(G\) by at most \(16r\|G\|/(2d)\). The remaining two coefficient matrices have norms at most \(16r\) and \(50r\), and multiplication by \(z_i+z_j\) costs at most \(2.8\) by the triangle inequality. Hence the remaining cost is at most
\((2.8\cdot16+50)r\|G\|/(4d\rho_0)\), proving (A11).

By (A10) the matrix \(N\) is block diagonal by equal parameters. Within each such block the columns of \(X\) are orthonormal. Thus \(\|N\|\le1+.1\|G\|\) using (A11) on the blocks. This and (A11) prove (A9). The proof includes repeated eigenvalues and requires no differentiable choice of eigenvectors.

Integrate the resulting quadratic form bound over \((\lambda,\mu)\in[-u,u]\times[-v,v]\), using the area domination for each ordered index pair above. This bounds the integral in \(U,V\) by \(32 uv\|Z\|_2^2\) at fixed azimuth. The volume factor and the azimuth integration multiply this by \(2\pi/(4d)\). Since \(|p-p'|\le d+8r<2d\), the sum with the narrow cylinder contribution fits the claimed \(10^{10}uv M(Z)\). This proves (A8).

## 5. Checks and dependencies

**Numerical.** The script scripts/joint_frames.py tests the cylindrical change of variables, monotone projection integrals, the moving matrix estimate, the inversion of pairs of eigenvalue branches, their tensor frame, the integral bound and the small transverse-radius case. It includes exact multiplicities and nearly opposite directions. The sampled frame Gram eigenvalues were very close to 1. See joint_frames.out. The free integral and elementary pencil comparisons are also tested in scripts/crossings.py and in the companion tests for TWOSCALE.md. These are tests only.

**Dependencies [proved as used].** The argument is finite-dimensional. The one-parameter construction extends the identity in CROSSINGS.md §2. No external spectral averaging or multiparameter eigenvalue theorem is assumed.
