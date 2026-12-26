# Arbitrary slow structure in three dimensions

**Theorem 11 (proved).** For either three-dimensional problem let \(0<\delta\le1/2\), use the mid-gap variables of [NOTES.md](NOTES.md), and put
\[
  0<h\le1/4,\qquad A=10^5/h,\qquad Y=\log(2/\delta).
\]
As in [SECTORS.md](SECTORS.md), partition the reciprocal vectors with \(||q|-2|<h\) into a set \(Z\) and any finite collection of sets \(B_j\). For arbitrary centres \(\xi_j\) of lengths in \([1,3]\) write
\[
 Z_0^2=\sum_{q\in Z}|v_q|^2,\qquad
 B_0=\sum_j\left[\sum_{q\in B_j}
           (1+|q-\xi_j|/\delta)|v_q|^2\right]^{1/2}.
\]
Then
\[
                w\le A^{200}Y^{100}
                      \big[\delta^2(1+B_0)+\delta^{3/2}Z_0\big].       \tag{C1}
\]
There is **no** condition on Fourier data at low frequencies. In particular for fixed \(h\), powers at **all** lengths outside this one annulus around 2 are unrestricted, including arbitrary slow modulations on any number of scales. One sufficient extra hypothesis for a square bound up to logs is that the annulus have squared Fourier mass at most \(K\delta\) outside \(N\) balls of radii \(K\delta\) centred in it. Then use \(B_0\le\sqrt{N(1+K)}\), \(Z_0\le\sqrt{K\delta}\). The constants and log power in (C1) are intentionally loose.

**Proof outline.** Delete interactions across an angular partition and count the levels crossing a candidate gap. For pairs of almost parallel velocities the cost of restoring interactions is estimated by a two-parameter spectral average. Its inverse Jacobian can be as large as the reciprocal of the separation of the two modes *normal* to an interface. For a fixed transfer this is offset by the area of the strip of possible modes along the interface. There are two complications. A velocity may be nearly tangent to a separating plane, and the energy equation is nonlinear in the two parameters. We use small patches with curved sides so the square of the tangential displacement is bounded by the normal coordinate. The eigenvector equation then controls the nonlinear terms in the Jacobian, even for products of eigenvectors at different momenta. To stabilize the estimate right at an interface we change velocities in a thin strip, paying for the change only in that strip. All statements in C.1–C.7 are **proved**.

## C.1. Reductions and notation

Suppose (C1) fails. We have \(w\le4\delta\), so \(\delta<4A^{-200}\) and \(Y>100\). Set
\[
 b=h^2/1000,\quad \eta=h/100,\quad t=w/64,\quad r=10\delta,
 \quad l=A^{-12},\quad M=10^{20},\quad L_*=100M .
\]
In particular \(\delta^2<t\le\delta/16\). We use S.1–S.6 of SECTORS.md and M.1–M.3 of [MULTISCALE.md](MULTISCALE.md). For clarity, the following are the details of their use here.

* For \(k\) in the reciprocal cell \(\mathcal B\), retain \(p\in k+\Gamma^*\) with \(||p|^2-1|\le b\), with one scalar or two transverse components. Put
  \[
     H=F-\delta\mathcal V(s),\quad F_p=|p+s|^2-1+2(p+s)\cdot y,
                           \quad |s|\le l,\quad |y|\le r.
  \]
  As in (M2), \(\mathcal V(s)\) compresses \(V\) in transverse frames at \(p+s\) in the vector case. In the scalar case it is independent of \(s\). The gap implies \(H\) has no eigenvalues in \((-t,t)\), by M.1. Decreasing \(l\) only improves that comparison.
* Let \(D\) be \(H\) with interactions between distinct angular cells deleted. We will take cells of chordal diameter \(\le\eta\) on the **unshifted** sphere of directions. Put \(R=(|D|+t)^{-1/2}\) and \(X=R(H-D)R\). Let \(\mathcal I=\int_{\mathcal B}dk\, r^{-3}\int_{|y|\le r}dy\). Then
  \[
                  t/100\le\mathcal I N_D(-t/3,t/3)
                              \le 8\mathcal I n(X),                   \tag{C2}
  \]
  with \(n(X)=\sum\min(1,\sigma_i(X)^2)\) as in (M8). These are (S4) and the inertia argument of S.6 with a single cutoff at \(1/2\), as in M.6. The first uses just the diameter condition in each cell and adds the number of radial crossings over the cells.
* In \(X\), the part from \(|q|\ge h\) splits into a trace norm and a squared Hilbert–Schmidt norm contribution as in (M3)
  \[
       \mathcal I\|X_{f,1}\|_1\le A^{11}Y^4\delta^2 B_0,\qquad
       \mathcal I\|X_{f,2}\|_{\rm HS}^2
                          \le A^{12}Y^6(\delta^2+\delta^3 Z_0^2/t).       \tag{C3}
  \]
  The number of cells does not enter these estimates. Indeed (S5) uses the supremum over cells, (S6) adds squared norms across different blocks in (S15), and the rank and volume bounds (S7), (S9) use the whole shell. The estimate (S8) is **not** used.
* Write \(\mathbb E_s\) for the probability average on \(|s|\le l\). Each cell will have a fixed diagonal projection \(P_C\), and \(P\) is their direct sum. For any one of \(a=0,\pm e_1,\pm e_2,\pm e_3\), in a fixed orthonormal basis, set
  \[
     D^a=D+M\delta(a\cdot s)P,\qquad R^a=(|D^a|+t)^{-1/2}.
  \]
  A cell subscript denotes restriction. Since \(Ml<1\), this is a perturbation of \(F\) of norm at most \(2\delta\). As in (M5), with the smaller \(l\),
  \[
                         \|\mathbb E_s (R^a)^2\|\le A^{14}Y.           \tag{C4}
  \]
  In the one-variable secant, the extra term has norm \(\le M\delta\), so the total error is still \(<1/2\). The average costs at most \(100Y/l\) in each block. The direct sum bound is unchanged. If \(U(s)\) consists of any selection of entries by pairs of modes in \(\mathcal V(s)\), write \(U_*\) for its unrotated physical version, with entries \(v_{p-p'}I\) on those pairs and zero elsewhere (one or three components). The selection is independent of \(s\). By the frame expansion in M.2 and (S10)'s trace factorization, exactly as in (M7),
  \[
              \mathbb E_s\|R^a U(s) R^{a'}\|_1
                               \le A^{16}Y\|U_*\|_1 .                 \tag{C5}
  \]
  All the matrices in this proof are finite for each lattice. No uniform bound on their dimensions is used.

## C.2. A partition by intersections of caps

We construct finitely many mutually disjoint closed patches, each an intersection of three caps
\[
                 d_i\cdot\theta\ge \tau_i,\qquad
             |d_i|=1,\qquad .5\le\tau_i\le .8 .
\]
We call these the good cells. Remaining directions are divided arbitrarily within the initial grid squares below and called exceptional cells. A good cell belongs to a grid square of side \(R_j\) at one of the levels \(0\le j\le J\). We use the letter \(R_j\) for a geometric length only in the partition estimates. The grid consists of the six cube faces projected to the sphere. On one face the chart is \(\theta(x)=H(x)/|H(x)|\) with \(H(x)=(1,x_1,x_2)\), \(x_i\in[-1,1]\), and the other charts are signed permutations. The chart is 1-Lipschitz with surface Jacobian \(|H|^{-3}\ge1/6\). Its inverse on the face is 5-Lipschitz by coordinate division. Use the largest dyadic \(R_0\le A^{-2}\), then
\[
       R_{j+1}=R_j^2/16,\qquad J=\min\{j:R_j^2\le\delta\}.
\]
In particular \(J\le1+\log_2Y\). A square is active if it meets a direction still uncovered at the start of its level. Denote the number of active squares by \(N_j\). The construction has at most 20 good cells per square, each of diameter \(\le2R_j\), and satisfies
\[
 \mathcal P=\sum_{j=0}^J N_j R_j\le A^{10}Y^{70},\qquad
       \operatorname{area}(\text{exceptional})\le10^7\mathcal P\delta. \tag{C6}
\]
In addition, the area in good cells within chordal distance \(d>0\) of their respective complements is at most \(10^7\mathcal P d\).

Here are details including the control of leftover directions. At each level of side \(R_j=u\), all pairs of patches installed by its end will have mutual distance at least \(u^2\). Thus at the start of that level at most one old patch can come within \(u^2\) of a given square \(S\), by \(2u+2u^2<16u\). Let \(\theta_S\) be the direction of the centre. If such a patch exists, put
\[
        L_i(x)=(d_i-\tau_i\theta_S)\cdot H(x).
\]
The difference of \(L_i\) from \(d_i\cdot H(x)-\tau_i|H(x)|\) lies in \([0,2u^2]\), by \(|H|(1-\theta_S\cdot\theta)\le2u^2\). Leave out of \(S\) the region where all \(L_i\ge-20u^2\). Its portion outside the old patch is in the three strips \(|L_i|\le22u^2\). Whenever such a strip meets \(S\), the length of the planar gradient of \(L_i\) is \(\ge .05\). Indeed the coefficient vector has length at least .2, whereas a planar part of length below .05 forces the first coefficient to have modulus at most \(22u^2+.05\sqrt2\) at such a point, a contradiction. Decompose the rest of \(S\) into the three convex polygons given by the first failed inequality, taking closures. Triangulate each by joining one vertex to the others. Each polygon has at most seven sides, so there are at most 20 nondegenerate triangles. If no old patch was nearby, simply triangulate \(S\). Boundaries of zero area in these operations may be left uncovered.

For a triangle take the unit inward normals \(m_i\) to the three planes through 0 and its edges, so \(m_i\cdot H(x)\ge0\) on it. Install the core
\[
                   (m_i+\theta_S)\cdot\theta\ge1+16u^2
                             \qquad(1\le i\le3).
\]
Keep only cores of positive area. Since \(|m_i\cdot\theta_S|\le2u\) by the presence of the edge, division by \(|m_i+\theta_S|\) gives the required range of thresholds. The core is inside the projected triangle, since \(m_i\cdot\theta\ge16u^2\) and the three positive half-spaces bound precisely the positive cone on the triangle. Indeed the lifts of the vertices are a basis, and the three inequalities give positive coefficients in that basis by taking dot products. Each new patch is therefore separated from points outside its triangle by at least \(16u^2\). This proves the required separation between new patches, also across faces of the cube. Separation from the nearby old patch follows since one of its \(L_i\le-20u^2\) everywhere on the triangle, giving \(d_i\cdot\theta-\tau_i\le-20u^2/\sqrt3\). Any other old patch already has distance at least \(u^2\).

Conversely a point of the triangle with \(m_i\cdot H(x)\ge40u^2\) for every \(i\) belongs to the core by the same estimate on \(1-\theta_S\cdot\theta\). The discarded strips have planar gradients of length at least .05 as before. Each strip of affine half-width \(\le40u^2\) thus costs at most \(2\sqrt2 u\cdot40u^2/.05\) in area. Including the three strips for the old patch and all the triangle edges gives at most \(10^7 u^3\) of uncovered area per active square.

For a patch in a square of side \(u\), the tube of radius \(0<d\le u\) about its boundary has area at most \(10^5 u d\). Its boundary lies on three circles of radii at least .6, each restricted to a ball of chordal diameter \(4u\) around a patch point. On each circle a portion in that ball is contained in an arc of length at most \(20u\), by the circle chord formula measured from a point of the portion. Cover each arc by at most \(2+20u/d\) balls of radius \(d\), and use spherical area \(\pi(2d)^2\) for each enlarged ball. For the inner collar and \(d>u\) use the area of the square instead. This proves the stated collar bound, summing over the patches. For the use of the boundary tube here, the shorter great-circle arc from an interior point to a point in the complement meets the boundary no farther from the starting point in chordal distance.

Every active square at the next level either lies in the uncovered region or meets a patch boundary. Thus with \(v=u^2/16\),
\[
 \frac{N_{j+1}v^2}{6}\le10^7N_j u^3+
                       2\cdot10^5 v\cdot20\sum_{i\le j}N_iR_i .
\]
Indeed a whole square meeting a boundary lies in its \(2v\) tube. This gives growth of the partial sums of \(\mathcal P\) by at most \(10^{12}\) per step. Since \(N_0 R_0\le48 A^2\), the bound on \(J\) proves (C6), using \((10^{12})^{\log_2 Y}\le Y^{40}\). The area assertion follows from the last uncovered area bound. Exceptional cells may now be taken as the leftover parts of individual initial squares with a tie convention on their boundaries. All cells have diameter \(<\eta\).

## C.3. Normal coordinates of a pair

For a good cell \(C\), let \(P_C\) select all its momenta with direction of chordal distance at most \(L_*\delta\) from \(S^2\setminus C\). For exceptional cells take \(P_C=0\). Consider distinct good cells \(C,C'\) which admit a pair of shell momenta at distance \(<h\). Choose closest directions \(u_1,u_2\), one in each. Their angular separation \(\alpha\) satisfies \(0<\alpha<.3\) by the shell and \(h\le1/4\). Choose
\[
      u=\frac{u_1+u_2}{|u_1+u_2|},\qquad
      n=\frac{u_1-u_2}{|u_1-u_2|},
\]
and complete them by a perpendicular unit vector \(v\). Use \(\hat p=p/|p|\), and write \(\zeta=p\cdot n,\ \zeta'=p'\cdot n\). For **all** pairs of momenta in these cells we have
\[
 \begin{split}
  .95<p\cdot u,\ p'\cdot u<1.05,\qquad
      &\zeta\ \ge .001|\hat p-u|^2>0,\\
      &-\zeta'\ge .001|\hat p'-u|^2>0 .                         \tag{C7}
 \end{split}
\]
Here both axial coordinates lie in the indicated interval.

To prove the curvature assertion, let \(b_1=(u_2-\cos(\alpha) u_1)/\sin(\alpha)\). For \(\theta\in C\), \(b_1\cdot\theta\le0\) by maximality of \(u_1\cdot u_2\), differentiating the normalized segment from \(u_1\) to \(\theta\). This segment stays inside the caps since they have positive thresholds. In fact its normalized midpoint \(m=(u_1+\theta)/|u_1+\theta|\) has slack in every cap of at least \(|\theta-u_1|^2/16\), using \(1/\sqrt{1-x}\ge1+x/2\) and the thresholds \(\ge1/2\). The normalization of \(m+\epsilon b_1\), \(\epsilon=|\theta-u_1|^2/64\), lies within \(2\epsilon\) of \(m\), hence also in \(C\). Thus \(-b_1\cdot m\ge\epsilon\), and \(-b_1\cdot\theta\ge\epsilon\). Now \(n=\sin(\alpha/2)u_1-\cos(\alpha/2)b_1\). Since \(u_1\cdot\theta>.99\) and \(|u_1-u|^2=2(1-\cos(\alpha/2))\le 2\sin(\alpha/2)\), this proves (C7) after multiplication by the length of the momentum. Reverse the roles for the primed cell. In particular \(B=p\cdot v\) satisfies \(B^2\le10^4|\zeta|\), with the same bound on the primed side. If \(|\zeta|\le M\delta\), the direction is selected by \(P_C\), because the equator \(n\cdot\theta=0\) misses \(C\) and has chordal distance at most \(2|\zeta|/|p|\). The primed assertion also holds.

Orient each ordered pair by choosing one of the six signed coordinate axes \(a\) with \(a\cdot n\ge1/2\). Use \(a\) on \(C\) and \(-a\) on \(C'\). Put, with \(P_C(p)\in\{0,1\}\) denoting the diagonal value,
\[
 \gamma_p=2\zeta+M\delta (a\cdot n)P_C(p),\qquad
 \gamma'_{p'}=-2\zeta'+M\delta (a\cdot n)P_{C'}(p').
\]
Define the positive weight \(W\) on the tensor product, scalar in the component indices, by
\[
 W_{pp'}=\gamma_p\,2p'\cdot u+2p\cdot u\,\gamma'_{p'}
                    \ge \tfrac14(\zeta-\zeta'+M\delta).                \tag{C8}
\]
The bound follows from (C7) and the observation about \(P_C,P_{C'}\).

## C.4. Weighted two-parameter average

For such a pair let \(U(s)\) consist of any fixed selection of mode pairs in the \(C,C'\) block of \(\mathcal V(s)\). Write \(R^a_l\) for \(R^a\) restricted to the spectral part \(|D^a|\le\delta\) and zero elsewhere. We claim at each fixed \(k,y\)
\[
 \mathbb E_s\|R^a_{l,C} U(s) R^{-a}_{l,C'}\|_{\rm HS}^2
             \le A^{35}Y^2
             \sum_{p,p'}\frac{\| (U_*)_{pp'}\|_{\rm HS}^2}
                               {\zeta-\zeta'+M\delta}.                 \tag{C9}
\]
The sum includes only the selected entries. We prove the claim by a change of variables and a weighted version of M.2. Some care is required because a pointwise lower bound on the Jacobian at preimages would not by itself give the required Bessel bound.

### Parameters and secants

Write
\[
 s=T(z)e+zn-(1+x)u,\quad T(z)=\sqrt{1-z^2},\quad
             e=c u+f v,\quad c=\cos\omega,\quad f=\sin\omega .
\]
The \(l\)-ball lies in the image of \(|x|,|z|,|\omega|\le 5l\). Indeed \(z=s\cdot n\), \(\sin\omega=(s\cdot v)/T(z)\) near 0, and \(x=T(z)c-1-s\cdot u\). The absolute Jacobian is \(T(z)c\le1\). Extend to this box and fix \(\omega\). Abbreviate
\[
  X=D_C^a,\quad X'=D_{C'}^{-a},
\]
here considered as functions of the two real coordinates \(x,z\). Allow the addition to each of a constant Hermitian splitting of norm \(\le\delta\). Define secants by
\[
 X_i-X_j=-(x_i-x_j)K_{ij}+(z_i-z_j)L_{ij}.
\]
Use the derivative values on the diagonal. We specify the secants even when only one coordinate changes. In formulas for \(X\), treat mode coordinates as diagonal matrices. Write \(T_i=T(z_i)\), \(d_i=p\cdot u-1-x_i\), \(G_i=c d_i+ f B\), and
\[
          \kappa_{ij}=-\frac{z_i+z_j}{T_i+T_j},\qquad
          \bar q=(q_i+q_j)/2
\]
for an arithmetic average of two quantities. Thus \(T_i-T_j=\kappa_{ij}(z_i-z_j)\). For the potential derivative use \(\mathcal V_b^{ij}\) for the derivative in direction \(b\) of the compressed \(C\) block, integrated along the straight segment from \(s_j\) to \(s_i\) with parameter of length 1. The formulas are
\[
 \begin{split}
  K_{ij}&=2(\bar d+\bar T c+y\cdot u)+M\delta(a\cdot u)P_C
                                             -\delta\mathcal V_u^{ij},\\
  L_{ij}&=2\zeta+2y\cdot n+2\kappa_{ij}(\bar G+e\cdot y)
         + M\delta(a\cdot n+\kappa_{ij}a\cdot e)P_C
                     -\delta(\mathcal V_n^{ij}+\kappa_{ij}\mathcal V_e^{ij}).
                                                                  \tag{C10}
 \end{split}
\]
Indeed
\[
  F_p=(2T_i c+d_i)d_i+2T_i f B+B^2+2z_i\zeta+\zeta^2+2(p+s_i)\cdot y
\]
at point \(i\). Subtract using the symmetric average product identity and \(s_i-s_j=-(x_i-x_j)u+(z_i-z_j)(n+\kappa_{ij} e)\). Use the same formulas with primed momenta and \(-a\) for \(X'\).

We recall the separated representation bound from M.2. A bound \(b\) means a sum of products of scalar contractions in the individual points \(i,j\) times constant matrices with sum of norms at most \(b\). A single point dependence is allowed. Bounds multiply, including for tensor products. For a diagonal matrix we say the bound is *relative to* another positive diagonal matrix if it holds for the diagonal quotient. We give explicit slack in the bounds that follow. In these coordinates \(|s_i|\le 20l\), \(T_i-1\) has bound \(25l^2\), and \(\kappa_{ij}\) has bound \(10l\) by the geometric series about \(T_i+T_j=2\). Each \(\mathcal V^{ij}\) derivative in (C10) has bound \(10^9\) by M.2 with \(20l\) in place of the power series argument radius \(l\). This uses the original power series in \(s\), whose radius \(10^{-3}\) and norm bounds are unchanged. Also \(d_i\) has bound .06, using (C7), and \(J_i=(2T_i c+d_i)^{-1}\) has bound 1 by the geometric series about 2.

### An eigenvector substitution

Suppose \(u_i\) here denotes a unit eigenvector of \(X_i\) of energy \(|\lambda|\le2\delta\), the same energy for all \(i\) under consideration. The earlier geometric directions \(u_1,u_2\) are not used in this calculation. Set \(Q_i=B^2+2z_i\zeta+\zeta^2\). Then
\[
 \begin{split}
       d_i u_i &= S_i\,u_i,\qquad
       S_i:=J_i[-2T_i fB-Q_i+E_i],\\
       G_i u_i &= J_i[-cQ_i+ f B S_i+cE_i]u_i,          \tag{C11}
 \end{split}
\]
where
\[
  E_i=\lambda I-2(p+s_i)\cdot y+\delta\mathcal V_C(s_i)
                    -M\delta(a\cdot s_i)P_C-\text{constant splitting}.
\]
The first identity is the eigenvalue equation. For the second, multiply \(G_i\) by \(2T_i c+d_i\), use the same equation and then the first identity on the term \(fB d_i\). This cancels the term linear in \(B\) with coefficient \(2T_i c f\).

The representation bound of \(E_i\) is at most \(10^5\delta\) by M.2 and the bounds on \(y,s_i\). Consequently the operator representing \(G_i\) on \(u_i\) in (C11) is a sum of a diagonal term of bound \(10^6\) relative to \(|\zeta|\), and an unrestricted term of bound \(10^6\delta\). Indeed \(Q_i/|\zeta|\) has bound \(10^4+2\), the product of \(B\) with the linear \(B\) term gives another \(B^2\), and \(|B|\le 1\). This assertion would generally be false for \(G_i\) on the whole space. In the mixed element \(\langle u_i,\bar G u_j\rangle\) use the substitution on the **left** for \(G_i\), by taking the adjoint of (C11)'s matrix, and on the **right** for \(G_j\). They need not be the same matrix. Conjugation and transposition preserve the representation bounds. The same argument applies on the primed side.

It follows that in these mixed elements \(K_{ij}\) equals \(2p\cdot u\) up to a diagonal term of representation bound \(100l\) and an unrestricted term of bound \(10^{10}\delta\). Likewise \(L_{ij}\) equals \(\gamma_p\) up to a diagonal term of bound \(10^{10}l\) relative to \(\gamma_p\) and an unrestricted term of bound \(10^{10}\delta\). In the latter estimate use \(|\zeta|\le\gamma_p/2\) and \(M\delta P_C\le 2\gamma_p\), and in the former \(M\delta<l\). For the primed matrices the main terms are \(2p'\cdot u\) and \(-\gamma'_{p'}\) respectively, with the relative bound taken against \(\gamma'_{p'}\).

### Orthogonality and the weighted Bessel inequality

Use normalized unit eigenvectors \(v_i\) on the primed side with a common energy \(|\mu|\le2\delta\), and write \(h_i=u_i\otimes\overline{v_i}\). Use complex conjugation in the tensor products below. Define
\[
   \Delta_{ij}=L_{ij}\otimes\overline{K'_{ij}}
                           -K_{ij}\otimes\overline{L'_{ij}}.
\]
It is the tensor determinant for the variables \(x,z\). At any finite collection of preimages of the two energies there are matrices \(B_{ij}\) such that
\[
 \langle h_i,\Delta_{ij}h_j\rangle
     =\langle h_i,(W+B_{ij})h_j\rangle,\qquad
 W^{-1/2}B_{ij}W^{-1/2}\ \text{has representation bound }\le1/2.    \tag{C12}
\]
To see this, use just the mixed-element replacements above in each tensor factor. Products containing only diagonal terms give the main term \(W\) plus a diagonal error of bound \(\le10^{12}l\) relative to \(W\). This follows from \(2p\cdot u,2p'\cdot u\ge1\) and the two positive summands in (C8). All products with at least one unrestricted error have combined bound \(\le10^{12}\delta\) before weighting, since the diagonal factors have bounds below 4. After the two factors \(W^{-1/2}\) this costs \(\le4\cdot10^{12}/M\). This proves (C12), including the diagonal \(i=j\).

Where both spectra are simple the Jacobian \(j_i=\langle h_i,\Delta_{ii}h_i\rangle\) is positive by (C12). For distinct preimages \(\langle h_i,\Delta_{ij}h_j\rangle=0\), by subtraction of the two eigenvalue equations as in (S3). Thus if \(Z\) now denotes the matrix of columns \(h_i/\sqrt{j_i}\), the matrix with entries \(\langle Z_i,\Delta_{ij}Z_j\rangle\) is the identity. By (C12) the contribution of \(B_{ij}\) has norm \(\le\tfrac12\|W^{1/2}Z\|^2\). In fact each term in its weighted representation gives a constant matrix between \((W^{1/2}Z)^*\) and \(W^{1/2}Z\), and diagonal contractions on the outside. Hence
\[
            \|W^{1/2}Z\|^2\le 2,\qquad
            \sum_i|\langle Z_i,m\rangle|^2\le 2\|W^{-1/2}m\|^2.         \tag{C13}
\]
This holds for every finite selection, so also for a countable sum.

Apply the change of variables of S.1 to the two energy branches with the weight \(\mathbf1_{[-\delta,\delta]}(\lambda)/(|\lambda|+t)\) on each. The energy integrals are at most \(2Y\) each. For a constant matrix of entries \(m\) this gives a bound \(8Y^2\|W^{-1/2}m\|^2\) before integrating \(\omega\). The same approximation for repeated eigenvalues as in M.2 is valid. Take arbitrarily small constant splittings making the spectra simple at the centre, and use continuous majorants of the two weights supported in \([-2\delta,2\delta]\) with integrals arbitrarily close. The discriminants for fixed \(\omega\) are real analytic on the box. The argument can be performed separately for each fixed \(\omega\), taking the limit before integrating \(\omega\). This avoids making any generic choice depending measurably on the angle.

For \(U(s)\), apply the triangle inequality for the square root of the integral to the frame expansion of M.2. The sum of the resulting weighted Hilbert–Schmidt norms is \(\le 10^4\|W^{-1/2}U_*\|_{\rm HS}\), where the weight acts entry by entry. Indeed both embedding series are mode diagonal and the weight is scalar on every pair of component spaces. Thus the proof in M.2 applies to the weighted entries as well. Finally the \(\omega\) length is \(10l\), and the normalizing volume is \(4\pi l^3/3\). Using (C8) gives (C9).

## C.5. Summing the weighted entries

Fix \(0<|q|<h\) and a radius \(.99\le d\le1.01\) of the unshifted \(p\). The map on directions
\[
       \theta\longmapsto \theta'=\widehat{d\theta-q}
\]
and its inverse have Lipschitz constants at most 4. For the forward bound use \(|d\theta-q|\ge .74\), and for the inverse use \(\theta=(q+\nu\theta')/d\), with
\(\nu=-q\cdot\theta'+\sqrt{d^2-|q|^2+(q\cdot\theta')^2}\).
Consider any ordered pair of good cells where \(p=d\theta\) and \(p'=p-q\) are in the shell with the two indicated directions. Then \(n\cdot q=\zeta-\zeta'>0\). The contributing directions lie in
\[
             0<n\cdot\theta<(n\cdot q)/d
\]
and in a set of diameter at most \(8\min(R_j,R_{j'})\) by the Lipschitz estimates. The area is at most \(10^3\min(R_j,R_{j'})\, n\cdot q\). Indeed along this belt the latitude circles about \(n\) have radii \(\ge.9\), so the angle range at each height is bounded by the circle chord estimate. The area element is height differential times azimuth differential.

For a cell at the smaller size, at each fixed larger or equal size at most \(10^7\) cells can contribute as its partner. To count these use the image or inverse image of the small cell, of diameter at most 8 times its side, and then its intersection with each of the six faces. In planar coordinates the coordinate ranges have length at most 40 times the larger side, hence meet at most \(42^2\) grid squares per face, each with at most 20 good cells. The count is valid with either side the smaller. Thus summing the area estimate divided by \(n\cdot q+M\delta\) costs at most
\[
                       10^{13}(J+1)\mathcal P                         \tag{C14}
\]
at each radius and transfer. This calculation treats \(n\) as fixed for the cell pair, as it is by C.3. Integrating \(d^2\,dd\) over the kept radii costs less than 1.

Let \(U^a(s)\) select the entries of \(\mathcal V(s)\) with \(0<|q|<h\), both ends in distinct good cells, and ordered pair assigned \(a\) in C.3. Apply (C9) to each block, add squared norms, integrate \(k\) by unfolding \(p\), and apply (C14). There are at most three physical components and \(\sum_q|v_q|^2\le1\). Consequently for each of the six \(a\),
\[
       \mathbb E_s\mathcal I\|R^a_l U^a R^{-a}_l\|_{\rm HS}^2
                       \le A^{50}Y^{74}.                               \tag{C15}
\]
The bound includes the \(y\) average of mass \(4\pi/3\). No inverse power of the minimal transfer length remains.

## C.6. High spectral parts and the cost of changing velocities

Randomly rotate the entire partition before carrying out the above argument. The rotation is independent of the parameters and \(k\). One may use the random frame of S.8, taking the inverse if needed so that every fixed direction in coordinates of the partition is uniform on the sphere. For any two fixed shell momenta of distance \(Q<h\) the probability that they belong to distinct good cells is at most
\[
                               10^8 Q\mathcal P.
\]
Indeed their directions differ by at most \(3Q\) and the first direction then lies in the inner collar of its cell. Use (C6) and the collar estimate. Denote the average including the rotation by \(\mathcal A=\mathbb E_{\rm rot}\mathbb E_s\mathcal I\). All choices can be made measurably, for instance by rotating the fixed closest directions and using a first eligible axis.

Write \(R^a_h=R^a-R^a_l\). The high spectral parts satisfy
\[
 \mathcal A\left(\|R^a_h U^a R^{-a}\|_{\rm HS}^2+
                   \|R^a_l U^a R^{-a}_h\|_{\rm HS}^2\right)
                               \le A^{30}Y^{76}.                         \tag{C16}
\]
Here are details to check the use of radial bounds. At fixed \(s\) make the dyadic radial decomposition \(\Pi_L,\Pi_J\) of S.3 using the unperturbed \(|p+s|^2-1\), up to \(2b\) (the letter \(J\) as a radial index in this paragraph is local). In \(y\) these matrices are fixed. The bounds
\[
          \|R^a_h\Pi_L\|^2\le A^4/L,\qquad
       \left\|\Pi_L r^{-3}\int_{|y|\le r}(R^a)^2dy\,\Pi_L\right\|
                                    \le A^5Y/L
\]
follow from (S5) with the potential norm doubled. In its expansion for low energies the leading coefficient gains at most 2 and the same geometric ratio applies. For the high energy projection at \(L\ge512\delta\), the estimate becomes \(\|\Pi_L\mathbf1_{|D^a|\le L/4}\|\le16\delta/L\), which suffices. Neither argument uses a common potential on the two sides. By (S13)'s proof the two terms for a single radial pair thus cost at most \(2A^9Y/(LJ)\) times the squared Hilbert–Schmidt norm of \(\Pi_L U^a\Pi_J\) before integration in \(k\) and rotation. At fixed \(q\), unfolding and the two-shell bound (S7) for \(p+s,p+s-q\) give volume at most \(2\pi LJ/Q\). Multiply by the collar probability, taken for \(p,p-q\) before the shift by \(s\). The resulting integrated squared norm is at most \(10^{10}\mathcal P LJ\), by Parseval. Finally there are at most \((4Y)^2\) radial pairs and squaring a sum costs at most that number times the sum of squares. This proves (C16).

For the change of velocities use (M9) with both actual operators \(D\), the two references \(D^a,D^{-a}\) and every nested projection the identity. This gives
\[
 \begin{split}
  n(\delta R U^a R)&\le10^5 Y^2\big[
             n(J_a)+n(J_{-a})+n(\delta R^a U^a R^{-a})\big],\\
    J_a&=R^a M\delta (a\cdot s) P R^a .                            \tag{C17}
 \end{split}
\]
This comparison is on **whole direct sums**. In particular an interface strip is not charged separately for each partner. Since \(n\le\|\cdot\|_1\), (C4), \(Ml\le1\), and (C6) show
\[
                   \mathcal A n(J_a)\le A^{32}Y^{71}\delta^2.           \tag{C18}
\]
Indeed the trace norm is bounded by \(\delta\,\operatorname{tr}P(R^a)^2\). The rank of \(P\) integrated in \(k\) is at most \(2\cdot 10^7\mathcal P L_*\delta\) by unfolding the shell. The factor \(L_*=10^{22}\) is covered in (C18).

Let \(U_{\rm exc}\) be the remaining part of the slow cross-cell selection, with at least one exceptional end. Divide it into two pieces with respectively the row and the column in the exceptional set, assigning entries with both ends exceptional only once. For either piece the integral over \(k\) of the unrotated physical rank is bounded by \(3\cdot10^7\mathcal P\delta\). So is the integral of the squared Hilbert–Schmidt norm, by Parseval for each possible row or column. Cauchy–Schwarz hence gives the same bound on the integral of the trace norm. By (C5) with \(a=a'=0\),
\[
                 \mathcal A\|\delta R U_{\rm exc} R\|_1
                                    \le A^{30}Y^{71}\delta^2 .         \tag{C19}
\]

## C.7. Completion

Use (C15)–(C16) to bound the last count of (C17) by the squared Hilbert–Schmidt norm, with a factor 3 for the three terms and \(\delta^2\) for the prefactor. By (C17)–(C19) and (M8), the sum \(X_{\rm slow}\) of all slow parts of the original weighted perturbation satisfies
\[
                     \mathcal A n(X_{\rm slow})
                                  \le A^{60}Y^{80}\delta^2 .
\]
For seven pieces one may for example bound the count by \(2^6\) times the sum of the counts. Combining with (C3), (C2) and \(t\ge\delta^{3/2} Z_0\) under the failure hypothesis yields
\[
    t/100\le 32\big[A^{60}Y^{80}\delta^2+A^{11}Y^4\delta^2 B_0
                        +A^{12}Y^6(\delta^2+\delta^{3/2}Z_0)\big].
\]
This contradicts failure of (C1), completing the proof.

## C.8. Tests and boundary of the argument

**Numerical.** In addition to the tests for S.1–S.8 and M.1–M.3, cap_geometry.py tests individual refinements including oblique older boundaries, strips, area estimates, facing patches of different curvatures, the change of directions, the latitude measure and the comparison of six modified weights. The smallest sampled ratio of normal height to squared distance in its facing-cap examples exceeded .28. cap_secants.py solves for simultaneous eigenvalues in two five-mode cells with scalar or transverse components. It tests (C10), both substitutions (C11), mixed determinants, (C13) and coefficient weights varying by a factor above 30,000. Test parameters are enlarged to remain numerically resolvable, including \(M=250\) in place of \(10^{20}\). A bare Newton solver in the first test missed some roots near avoided crossings. The recorded version also eliminates the first coordinate by iteration and brackets the second when needed. The largest weighted Gram error was below .004, with maximum mixed determinant below \(4\cdot10^{-11}\). See the text outputs with the same names.

**Limit of this proof.** The positive weight (C8) uses distinct good cells containing two nearly *parallel* directions. For directions near opposite incidence the appropriate comparison would involve a cell and the reflection of the other through the origin. Those patches can overlap in a set of positive area. The proof of (C7) would then be inapplicable. This is why (C3) still enters independently in the argument.
