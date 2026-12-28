# Approximating the orientation to inverse polynomial error

**Proved analytically.** This is a conditional harmonic expansion inside the clicked rows. The dimension of the rotation group in this argument is the click count $h$. The input to that rotation has already been projected onto those rows. This change is essential to the new sampling regime in [continuation.md](continuation.md).

Use $n$ photons, $h$ clicked sites and size parameter $m$ with $h/m$ bounded away from zero and $n/h$ in a compact subinterval of $(1,\infty)$. Write $\mathcal H=\operatorname{Sym}^n\mathbb C^h$, $D=D_n(h)$, $F=I/D$, and $M$ for the projector on compositions positive at all sites divided by their number. For $0\le k\le n$ let $\mathcal R_k$ be the $k$-particle reduction, taking partial trace in the ordinary particle tensor power. Let $M^{[k]}$ be the Hilbert–Schmidt projection of $M$ onto $\operatorname{ran}\mathcal R_k^*$. We include $k=0$, giving $M^{[0]}=F$.

With the spin conventions of [twocopy.md](twocopy.md) now in dimension $h$, put
\[
       B_J=p_M(J)/p_F(J),\qquad
       B_J^{[k]}=p_{M^{[k]}}(J)/p_F(J),\qquad Y_J=J(J+1).
\]
The spin transform is used bilinearly even for a signed argument. For every fixed $k$,
\[
 \begin{split}
  B_J^{[k]}&=\sum_{l=0}^k a_l (Y_J/m^{3/2})^l,
                  \qquad \max_l |a_l|=O_k(1),\\
  |B_J-B_J^{[k]}|&\le C_k
        \left(\frac{1+J/\sqrt m}{m^{1/4}}\right)^{2k+2}
                     \qquad (0\le J\le m^{3/4-\sigma}).           \tag{1}
 \end{split}
\]
Here $\sigma>0$ is arbitrary and fixed, for all sufficiently large $m$ depending also on $\sigma$. In particular **any fixed inverse polynomial error** is available throughout this range by choosing a fixed $k$. For every density matrix $\tau$ on $\mathcal H$ we have
\[
 \mathbb E_V\left|D\,\operatorname{tr}\big[
           (M-M^{[k]})V^{\otimes n}\tau(V^\dagger)^{\otimes n}\big]\right|^2
                       =\sum_J p_\tau(J)(B_J-B_J^{[k]}) .         \tag{2}
\]
The possible signs of the individual terms on the right matter. We bound small and intermediate spins by absolute values.

## 1. Exact matching of Taylor coefficients

A coherent power $|x^n\rangle$ at a unit vector reduces to $|x^j\rangle$ in projector notation. Diagonal coherent symbols determine operators on $\mathcal H$ by homogenizing and comparing polynomial coefficients. For two copies call $C_j$ the operator with joint symbol $|\langle x,y\rangle|^{2j}$. Equivalently exchange $j$ prescribed particles between the copies and compress to the symmetric subspaces, or lift the whole $j$-particle swap by $\mathcal R_j^*\otimes\mathcal R_j^*$. In particular
\[
              \operatorname{tr}[(A\otimes B)C_j]
                       =\operatorname{tr}[\mathcal R_j(A)\mathcal R_j(B)].
\]
All these operators are invariant under common spatial rotation. With $c=\cosh(z/2)$, $v=\tanh^2(z/2)$, their spin eigenvalues $C_j(J)$ obey
\[
                  P_J(\cosh z)=c^{2n}
                              \sum_{j=0}^n\binom nj^2 C_j(J)v^j .
\]
This follows by computing the rotated two-color coherent matrix element. Choose $j$ particles from each color to change colors, obtaining that many pairs of off-diagonal overlaps and factors $\sinh(z/2)$, leaving the other overlaps one and factors $c$. The equal-color compression of the rotation has eigenvalue $P_J$ by twocopy.md. Since
\[
 P_J(1+2x)=\sum_{l=0}^J
       \frac{\prod_{a=0}^{l-1}(Y_J-a(a+1))}{(l!)^2}x^l ,
\]
$C_j(J)$ is a polynomial of exact degree $j$ in $Y_J$. Thus the $C_j$ through $k$ span all invariant operators on the two $k$-particle spaces after the indicated lift. Indeed on the $k$-particle spaces the invariant dimension is $k+1$ by the multiplicity-free decomposition, and the symbols are independent.

The range of $\mathcal R_k^*$ contains the ranges at all smaller indices by composition, so the reductions through $k$ of $M^{[k]}$ agree with those of $M$. It follows that $p_M$ and $p_{M^{[k]}}$ have identical integrals against the $C_j(J)$ through $k$. Their transforms therefore have identical Taylor coefficients in $z$ through order $2k$. The Haar twirl of $M^{[k]}\otimes M^{[k]}$ is the lift of an invariant operator on the $k$-particle spaces, hence a polynomial in $Y_J$ of degree at most $k$. Multiplying its eigenvalues by $D^2$ gives precisely $B_J^{[k]}$. Equivalently $B^{[k]}$ is the orthogonal polynomial projection of $B$ for weights $p_F$. Moreover the twirl of $(M-M^{[k]})\otimes M^{[k]}$ vanishes. Indeed test it against each $C_j$. For $j\le k$ the first reduction vanishes. For $j>k$, the operator $\mathcal R_j^*\mathcal R_j$ preserves $\operatorname{ran}\mathcal R_k^*$ as follows. On a coherent input the symbol of this map tested against $|y^n\rangle\langle y^n|$ is $|\langle x,y\rangle|^{2j}$. Alternatively the map is equivariant, and the space of operators on $\mathcal H$ is multiplicity free. To see the latter, use the harmonic splitting of polynomials of bidegree $(n,n)$ into powers of $\|x\|^2$ times harmonic polynomials of bidegree $(i,i)$. Multiplication by $\|x\|^2$ is adjoint to the complex Laplacian in the factorial inner product, and each harmonic kernel has dimension $D_i(h)^2-D_{i-1}(h)^2$ and highest weight $(i,0,\ldots,0,-i)$, as proved in [prior.md](prior.md). This proves preservation and the cross term is zero by orthogonality. Applying the twirl formula to the difference proves (2).

## 2. Analytic comparison at the fourth-root scale

Put $f_M(z)=\sum p_M(J)P_J(\cosh z)$ in this file, and likewise for $F$. For a fixed disk about $0$ in complex $z$, of sufficiently small radius independent of size, the functions have representations
\[
 f_T(z)=\exp(mg_T(z))\,d_T(z),\qquad
 g_T(0)=0,\quad g_T''(0)=C_m/2,\quad
                  C_m=\frac nm(1+n/h),\qquad T=M,F,              \tag{3}
\]
where $g_T$ and $d_T$ are even analytic with uniform bounds there and $d_T$ bounded away from zero. Here $g_T$ uses the **actual** finite ratios.

Here is a proof with complex parameters. Use the single-site generating function $H_T(t_1,t_2,z)=\sum t_1^a t_2^b d_{ab}(z)$ of (7) of twocopy.md, taking $a,b\ge1$ for $M$ and $a,b\ge0$ for $F$. The letters $a,b$ in this sum are occupations. It converges uniformly with derivatives in neighborhoods of the zero-tilt saddle radii, since $|d_{ab}(z)|\le e^{(a+b)|z|/2}$. At the common saddle $t_1=t_2=t(z)$ both log derivatives of $\log H_T$ are $n/h$. At zero the saddle distributions of $a,b$ are independent positive or ordinary geometric variables respectively, with means $n/h$ and variances uniformly positive. Thus the saddle is analytic, even and stays in the interior of convergence by compactness and the implicit function theorem. Take
\[
        m g_T=h\log H_T(t(z),t(z),z)-2n\log t(z)
                            -\text{the same value at zero}.
\]
The second derivative follows from $d''_{ab}(0)=(a+b+2ab)/4$.

For coefficient extraction through the complex saddle use $t_j=t(z)e^{i\phi_j}$. On the two-dimensional torus at zero tilt the normalized modulus has a uniform gap off any fixed neighborhood of zero, by the three neighboring atoms used in twocopy.md. This persists on shrinking the complex disk. On the neighborhood the linear term in the phase including the coefficient factors vanishes exactly, and the quadratic term is $-h\phi^t V_T(z)\phi/2$ where the analytic Hessian $V_T$ retains positive real part uniformly. The remainder is $O(h\|\phi\|^3)$. Gaussian integration gives the prefactor of the ratio to the untilted coefficient
\[
                  d_T(z)=\sqrt{\det V_T(0)/\det V_T(z)}+o(1)
\]
uniformly, by the normalized Gaussian tail and dominated convergence. This proves (3), including analyticity and bounds for the *exact* remainder factor.

Write $\mathcal D=\partial_z^2+\coth z\,\partial_z$ so that $\mathcal D P_J(\cosh z)=Y_J P_J(\cosh z)$. Use the scaled variable $w=m^{1/4}z$. By (3), on any fixed bounded disk in $w$,
\[
       f_M/f_F=O(1),\qquad
       \frac{(m^{-3/2}\mathcal D)^j f_F}{f_F}
                 =(C_m^2 w^2/4)^j+o(1)\qquad(0\le j\le k).     \tag{4}
\]
Indeed $m(g_M-g_F)=O(m z^4)$ by exact matching of curvature. For the operator relation conjugate by $f_F$ and use $\partial_z\log f_F=m C_m z/2+O(m|z|^3+|z|)$. Squaring the first derivative gives the displayed multiplier. The second log derivative and the $\coth z$ term on it cost $O(m)$ before scaling. The mixed term with a derivative on the previous analytic quotient is $O(m)$, and the two-derivative terms are $O(m^{1/2})$, using Cauchy on a slightly larger disk and evenness at zero. Induction proves (4).

The polynomial coefficients of $B^{[k]}$ in (1) must match the Taylor series through $w^{2k}$ of $f_M/f_F$ by a linear combination of the $k+1$ quotients in (4). This is exactly the Taylor matching of Section 1 divided by $f_F$. By Cauchy and (4) the matrix of this system is a perturbation tending to zero of a diagonal matrix with entries $(C_m^2/4)^j$ bounded away from zero. This proves boundedness of the coefficients in (1). On $|w|\le1$ the matched difference therefore obeys
\[
 \left| f_M(z)-\sum_J p_F(J) B_J^{[k]} P_J(\cosh z)\right|
                     \le C_k |f_F(z)|\, |w|^{2k+2}.              \tag{5}
\]
Use the bounded analytic quotients on $|w|\le2$ and the zero at the origin of the indicated order.


## 3. Inverting on a tilted contour

Use the ellipse of Section 3 of twocopy.md with
\[
             z=\lambda+i\theta,\qquad
       \lambda=\frac{2\max(J,\sqrt m)}{m C_m},\quad |\theta|\le\pi .
\]
For $J\le m^{3/4-\sigma}$ and $|z|\le m^{-1/4}$, (3) gives
\[
          |f_F(z)|\le C\exp[m C_m(\lambda^2-\theta^2)/4].
\]
The exponent remainder $O(m|z|^4)$ is bounded. The other part of this ellipse is negligible. Indeed (11) of twocopy.md, valid also for the flat state by the identical site argument with the axes included, bounds both transforms by $C\exp(C m\lambda^2-c m\theta^2)$. To apply the fixed polynomial in $\mathcal D$ to $f_F$ use Cauchy disks of radius $m^{-2}$ and $\lambda\gtrsim m^{-1/2}$, so all derivatives and the powers of $\coth$ cost only polynomial factors. At the ends of the angular interval use periodicity there. Outside the local region $m\theta^2\gtrsim\sqrt m$ whereas $m\lambda^2=o(\sqrt m)$.

For $J\ge\sqrt m$ the bound on $Q^*_J$ from twocopy.md applies directly in the contour integral of the difference in (5). After removing $2J+1$ the cost is at most
\[
 C_k e^{-J^2/(m C_m)}
       \frac{\lambda/\sqrt m+1/m}{\sqrt{(J+1)\lambda}}
       \left(\frac{1+J/\sqrt m}{m^{1/4}}\right)^{2k+2}
           +e^{-c\sqrt m}.
\]
Indeed the integral uses $|\sinh z|\le C(\lambda+|\theta|)$, and the extra power in (5) gives the displayed factor by Gaussian moments of $\sqrt m\,\theta$. The rational prefactor is $O(1/m)$. For $J<\sqrt m$ instead use ordinary Legendre inversion on $z=i\theta$ without the tilt. The bounds outside the local region for derivatives remain valid on $m^{-1/4}\le|\theta|\le\pi-m^{-2}$ by the same disks, shrinking their radii to $m^{-3}$ if needed. At distance below $m^{-2}$ from $\pi$ use the maximum principle on a disk centered at $i\pi$ of radius $2m^{-2}$ for the entire polynomial transform. The boundary uses the same estimates, with reflection to positive real part by evenness and periodicity. Thus the same display with rational prefactor replaced by $1/m$ follows from $|P_J(\cos\theta)|\le1$ and $|\sin\theta|\le|\theta|$. Finally $p_F(J)\ge c (2J+1)e^{-J^2/(m C_m)}/m$ on this range through $m^{3/4-\sigma}$ by the explicit dimensions, since the quartic Taylor error is bounded. Dividing proves (1).

## 4. Computing the projected observable

The operator $D M^{[k]}$ is diagonal in the occupation basis by individual phase invariance of the orthogonal projection. Its diagonal $F_k(x)$ is the least-squares projection of $(D/\binom{n-1}{h-1})\mathbf1_{x_i>0\ \forall i}$ for uniform compositions of $n$ into $h$ parts onto polynomials of degree at most $k$. Indeed the phase average of a lifted operator is the lift of its phase average. Lifting a diagonal unit at occupation $\gamma$ of total $j\le k$ gives the entries $\prod_i\binom{x_i}{\gamma_i}/\binom nj$ by choosing $j$ particles. These span exactly the stated polynomials on the fixed sum.

One can eliminate the last coordinate and use the product binomials in the first $h-1$ coordinates of total order $\le k$. Independence follows by evaluating at the integer simplex through $k$ using triangularity. Their Gram matrix and right side in the projection system use sums over all and all-positive compositions respectively. Ordinary single-variable generating functions or a recursion in the sites and total compute these sums. The right side uses the mean of each basis function under all-positive compositions. For fixed $k$ the matrix size is polynomial and the system is rational.

For the projected pair state after the clicked rotation, moments of these polynomials cost polynomial time. Let $D_S=(RR^t)_{S,S}$ be the compressed pair matrix in the **actual** output coordinates, and $A=\operatorname{diag}(a_i)$ a formal occupation marker. Use
\[
       [z^{n/2}]\det(I-z D_S^\dagger A D_S A)^{-1/2}.             \tag{6}
\]
Each output monomial of occupations $x$ in the squared pair norm has gained the factor $\prod_i a_i^{x_i}$, by scaling the amplitudes by $\sqrt{a_i}$ and cycling the determinant. Thus putting $a_i=1+y_i$ and extracting coefficients through degree $k$ gives all the binomial moments times the containment coefficient. Formula (6) can use the trace-exponential recursion of [containment.md](containment.md) truncated in these extra variables. No division by a small containment coefficient is required. With the normalization $G_{n/2}$ of that file, dividing the projected linear combination of (6) by $G_{n/2}$ gives exactly
\[
       L^{[k]}=T_{n/2}\,
          D\,\operatorname{tr}\big[M^{[k]} V^{\otimes n}
                                  \tau(V^\dagger)^{\otimes n}\big].
\]
Here $T_{n/2}$ is the plane likelihood, $\tau$ the normalized pre-rotation pair state and $V$ the clicked orientation. At zero projected norm set the result to zero as given by (6). The case $k=0$ recovers the determinant sampler score.

All rational entries for $n\le m^2$ have polynomial bit length at fixed $k$. For the Gram system this follows from binomial bounds and the determinant bound after clearing denominators. For (6) use the same powers of entry denominators and factorials as in containment.md, since the extra binomial markers introduce only integer coefficients. The number of retained terms is polynomial at fixed $k$. The coefficients $B_J^{[k]}$ for a finite error test need no matrix integrations. Compute them by the orthogonal projection of $B_J$ on polynomials of degree through $k$ in $Y_J$ with weights $p_F(J)$, using **unscaled** $Y_J$ for rational arithmetic. These small Gram matrices also have nonzero determinant and polynomial bit length.

