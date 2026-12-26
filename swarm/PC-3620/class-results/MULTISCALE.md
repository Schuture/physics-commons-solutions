# A finite number of arbitrarily separated slow scales

**Theorem 9 (proved).** Use either 3D problem with the normalization of NOTES.md. Keep \(0<h\le1/4,\ A=10^5/h,\ Y=\log(2/\delta)\), and the hypotheses and quantities \(Z_0,B_0\) of [SECTORS.md](SECTORS.md) for transfers near length 2. Take \(K\ge 1\), an integer \(m\ge0\) and \(0<\delta\le1/2\). Suppose all occupied reciprocal vectors of lengths below \(h\) are covered by
\[
 [0,A^4\delta]\ \cup\ \bigcup_{j=1}^m [a_j/K,a_j]
 \quad\text{in the length variable},\qquad 0<a_j\le h .
\]
Then
\[
   w\le \big[(AK)^{100}Y^6\big]^{m+1}
                       \big[\delta^2(1+B_0)+\delta^{3/2}Z_0\big].          \tag{M1}
\]
In particular the square exponent holds up to logarithms for fixed \(h,K,m\), bounded \(B_0\) and \(Z_0\le C\sqrt\delta\). The ratios **between distinct scales** are unrestricted. There is no directional condition, no bound on the number of harmonics per annulus and no bound on the absolute sum of the coefficients. The ball around zero may contain arbitrarily slow components, including a nonzero mean. All the frequencies separated from 0 and 2 are free. For example one may use fully three-dimensional Fourier data in the annuli \([\delta^{1/6},2\delta^{1/6}]\), \([\delta^{1/2},2\delta^{1/2}]\), \([\delta^{9/10},2\delta^{9/10}]\) simultaneously, as well as arbitrary very slow modulation and the faster frequencies just described, when the annuli lie below \(h\).

**Plan.** Use successive refinements of angular sectors into small cubes in momentum space. The matrix between two adjacent large cells contains interactions across a large range of scales. In the narrow strip relevant to that interface we can replace the spectral weights of a large cell by those of its children, at a cost measured by a count of singular values. Interactions on the current scale are handled by spectral averaging between small cells. For earlier scales we reuse the count at the child level. A key point is to pay for the *area* of child interfaces in the strip, not the number of children in the bulk. The large shift used to average the current scale requires a curved version of (S3). Details follow. All claims through M.6 are **proved**. We use the elementary matrix results and tests of SECTORS.md.

## M.1. Two displacements of the momentum

Assume failure of (M1). In particular \(\delta<4A^{-100},\ Y>100\). Use \(t=w/64,\ r=10\delta,\ b=h^2/1000,\ \eta=h/100\), the shell \(||p|^2-1|\le b\), and the angular sectors of S.2. Thus \(p\in k+\Gamma^*\) for \(k\in\mathcal B\), with the kept set unchanged under the following additional displacements. Write \(s,y\in\mathbb R^3\), with \(|s|\le l=A^{-3}\) and \(|y|\le r\). Use the Hermitian matrix
\[
 H(s,y)=F(s,y)-\delta\mathcal V(s),\qquad
 F_p(s,y)=|p+s|^2-1+2(p+s)\cdot y.                              \tag{M2}
\]
In the scalar problem \(\mathcal V\) is just compressed multiplication by \(V\), independent of \(s\). For Maxwell take orthonormal transverse frames at \(p+s\) by rotating the fixed frames at \(p\) by shortest rotations. Thus the dependence on \(s\) is retained, and \(\mathcal V(s)\) is a contraction in both cases.

For each fixed \(s\), this is exactly the linearization of S.2 in the variable \(y\), about the momenta \(p+s\). The shell membership is based on \(p\). This causes no issue in S.2–S.6 for the following reasons.

* The actual displaced momenta are \(p+s+y\). Outside the retained set the same free inverse bound \(2/b\) applies because \(l+r<b/10\). Inside, the frame rotation from \(p+s\) to \(p+s+y\) again costs at most \(3r\), and the scalar kinetic error is \(|y|^2\). The argument of S.2 gives absence of spectrum in \((-t,t)\) for (M2).
* \(D\) denotes \(H\) with all couplings between different angular sectors deleted. The directions of \(p+s\) are within \(2\eta\) of the sector centres and \(.99<|p+s|<1.01\). All momenta with \(||p+s|^2-1|\le\delta\) are included. Thus (S4) holds averaging in \(y\) and integrating in \(k\), with exactly the same bounds 1 and 3 on the slopes and the same transverse disk. The transverse variation costs at most \(6\eta r/4\), still giving the strict endpoint inequalities.
* For the transfers of length at least \(h\) use S.3–S.5 with radial projections based on \(|p+s|^2-1\). The shell has squared half-width at most \(2b\) in these variables. All estimates remain valid. In (S15) use \([h-4b,2-h+4b]\) for the chord and \(8\eta\) as the maximum loss in projected determinant. The sine lower bound \(h/2\) and the final determinant bound \(h/2\) are unchanged. In the volume estimates first translate the unfolded variable by \(s\). The transfer lengths have not changed. In particular, with \(R=(|D|+t)^{-1/2}\) the part \(X_f\) of \(R(H-D)R\) from \(|q|\ge h\) splits as in S.5 with costs
  \[
    \mathcal I(\|X_{f,1}\|_1)\le A^{11}Y^4\delta^2 B_0,\qquad
    \mathcal I(\|X_{f,2}\|_{\rm HS}^2)
                      \le A^{12}Y^6(\delta^2+\delta^3 Z_0^2/t).           \tag{M3}
  \]
  Here \(\mathcal I=\int_{\mathcal B}dk\,r^{-3}\int_{|y|\le r}dy\).

Write \(\mathbb E_s\) for averaging by probability measure over the \(l\)-ball in \(s\). In the analysis of slow transfers we keep \(y\) fixed and take this larger average. All powers of \(A\) below are deliberately loose.

## M.2. A spectral average for curved families

Here and below an absolutely convergent separated representation of a matrix function \(B(z,z')\) means \(\sum_i f_i(z)g_i(z')B_i\), with scalar functions bounded by 1 and \(\sum_i\|B_i\|<\infty\). A bound for this last sum is called a bound for the representation. Products and tensor products admit the product bound. We use also representations in just one variable.

Consider two real parameters \(z=(z_1,z_2)\) in a disk, and real-analytic finite Hermitian matrices \(X(z),X'(z)\) on a neighborhood. Let
\[
 L_j(z,z')=\int_0^1\partial_j X(z'+u(z-z'))\,du,\qquad
 L_j'(z,z')=\int_0^1\partial_j X'(z'+u(z-z'))\,du.
\]
Suppose
\[
 \Delta(z,z')=L_1\otimes\overline{L_2'}-L_2\otimes\overline{L_1'}
             =\Delta_0+B(z,z'),\quad
 \Delta_0\ge d I,\qquad B\text{ has representation bound }\le d/2.
                                                                    \tag{M4}
\]
Then (S3) on this disk holds with \(2/d\) instead of \(1/d\). In one dimension if \(L_1=L_0+B,\ L_0\ge d I\) with the same bound on \(B\), (S2) holds on the interval with factor \(2/d\).

Indeed, in the change of variables proof of (S3), the Jacobian \(J_i\) at the \(i\)-th preimage \(z_i\) is evaluated using \(\Delta(z_i,z_i)\), and is positive. For any finite set of preimages of fixed energies, let \(U\) have columns \(u_i\otimes\bar v_i/\sqrt{J_i}\), using unit eigenvectors as in S.1. By subtracting the eigenvalue equations at two points and using the secants \(L_j,L_j'\), the matrix with entries
\[
       \langle U_i,\Delta(z_i,z_j)U_j\rangle
\]
is the identity. The part with \(B\) has norm at most \(\tfrac12 d\|U\|^2\), since each summand in its representation gives \(U^* B_i U\) multiplied on the two sides by diagonal contractions. Thus \(d\|U\|^2\le1+d\|U\|^2/2\), which is precisely the required Bessel bound. The one-parameter proof uses the same argument with single eigenvectors. To dispense with simple spectra, perturb only the constant matrices as in S.1. A nonzero real-analytic discriminant is zero on a null set here. For instance on a disk where its value at the centre is nonzero each ray from the centre has isolated zeros by one-variable analyticity. We make the perturbations to ensure simplicity at the centre of the disk being integrated, and similarly on intervals. The secants are unchanged. The approximation of the weights and the limit are as in S.1.

### Bounds on the frame dependence

Take any orthonormal coordinates for \(s\). For a matrix power series at 0 use \(\sum_\alpha\|C_\alpha\|\rho^{|\alpha|}\) at \(\rho=10^{-3}\), with the norm of a momentum-diagonal coefficient equal to its maximum block norm. This series norm is submultiplicative. For the Maxwell embedding \(\mathcal R(s)\) from two components per mode into three the norm is at most 100. Here are explicit checks. With \(e=p/|p|\), let \(v=(p+s)/\sqrt{(p+s)\cdot(p+s)}\) and \(W=ve^{\mathsf T}-ev^{\mathsf T}\). Use the rotation
\[
                    I+W+W^2/(1+e\cdot v).
\]
It sends \(e\) to \(v\) by a rotation on their plane and is the identity on its orthogonal complement. The norm of the power series of \((2p\cdot s+s\cdot s)/|p|^2\) is below .01, so by the binomial expansion with absolute coefficients at most 1 the series norm of \(v-e\) is below .02. The geometric series gives an inverse of norm below 1 for \(1+e\cdot v\). This proves the stated bound. Transposing and conjugating coefficients costs nothing (the variables are real).

Hence compressed \(\mathcal V(s)\) in any fixed block has series norm at most \(10^4\). The derivative with respect to one parameter evaluated on the segment between two points in the \(l\)-ball has a separated representation of bound \(\le10^9\), also after integration along the segment. Indeed expand each coordinate of the segment as a convex combination of the two endpoints, and factor out \(l\) from each coordinate factor. The binomial absolute sum for that convex combination is 1 at every power. The derivative costs at most \(\rho^{-1}\sup_{n\ge1}n(l/\rho)^{n-1}\) times the series norm. These arguments also apply after fixing one or two coordinates in the ball. For the scalar case the embedding is the identity.

If \(M(s)\) is the part of \(\mathcal V(s)\) for any designated set of pairs \((p,p')\), it has the form \(\mathcal R(s)^*M_* \mathcal R(s)\), with \(M_*\) given by the fixed entries \(v_{p-p'} I\) on these pairs and zero elsewhere, using either one or three components. Thus \(M(s)\) has a one-variable representation in \(s\) with sum of Hilbert–Schmidt norms at most \(10^4\|M_*\|_{\rm HS}\), or sum of trace norms at most \(10^4\|M_*\|_1\). This follows by expanding both embeddings and using the two-sided operator norm bounds on each term. No norm bound on a masked Fourier multiplier is assumed.

### Estimates for blocks

For any set \(C\) of kept momenta contained in a single angular sector write \(H_C\) for the compression of (M2) and \(R_C=(|H_C|+t)^{-1/2}\). Along the sector direction the secant for \(H_C\) is the diagonal velocity \(2p\cdot n_i\ge1\), with an error of representation bound at most \(2l+2r+10^9\delta<1/2\). Apply the one-dimensional estimate on lines in the \(s\)-ball with the weight \(\mathbf1_{[-1,1]}(x)/(|x|+t)\), of integral at most \(6Y\). All these block spectra have modulus below 1. Thus
\[
                            \|\mathbb E_s R_C^2\|\le A^4 Y.               \tag{M5}
\]

For a pair of such blocks \(C,C'\) consider a matrix \(M(s)\) as above between them. Suppose there is a contributing pair \(p_0,p_0'\) of distance \(q_0\) with
\[
       A^4\delta<q_0\le h,\qquad
       \operatorname{diam} C,\operatorname{diam} C'\le q_0/200 .
\]
Then
\[
  \mathbb E_s\|R_C M(s) R_{C'}\|_{\rm HS}^2
               \le A^{12}Y^2 q_0^{-1}\|M_*\|_{\rm HS}^2 .             \tag{M6}
\]
To prove this, first take \(M\) constant. If the sine of the angle of \(p_0,p_0'\) is at least \(q_0/4\), take the parameter plane spanned by them and choose its orientation for a positive determinant. For the two velocity matrices \(2p,2p'\) the projected determinant is at least \(q_0/2\) for all pairs, by the diameter bounds. This supplies \(\Delta_0\) in (M4). For the kinetic part each velocity in the secants receives the *same* addition \(s+s'+2y\). Its contribution to the determinant is linear in this addition and in \(2(p-p')\), whose norm is \(\le 3q_0\). The contribution thus has representation bound at most \(30(l+r)q_0\) by expanding the two coordinates. The terms containing potential derivatives have bound at most \(10^{11}\delta\), by the derivative estimate and the velocity bounds. The total is below \(q_0/4\). The common addition, including the fixed \(y\), is why a ball of fixed radius \(l\) can be used even for \(q_0\) tending to zero. The two-variable average, integrating over the third coordinate as well, gives the constant \(4(6Y)^2/(l^2 q_0)\) or less.

If the sine is smaller, then \(\big||p_0|^2-|p'_0|^2\big|\ge1.6 q_0\). Indeed the perpendicular component of the difference relative to \(p_0\) is at most \(1.01 q_0/4\), so the parallel component has modulus at least \(.96q_0\). Expand the difference of the two squares using \(2p_0\cdot(p_0-p'_0)-q_0^2\) and \(q_0\le1/4\). For every \(s\) the kinetic values still differ by at least \(1.5q_0\) at these two points. Within either cell their variation is below \(.02q_0\). Since the perturbation has norm at most \(\delta\), one of the two blocks has spectral distance at least \(q_0/2\) from zero. Use this bound pointwise on that side and (M5) on the other, summing the two choices. Finally allow \(M(s)\) by the triangle inequality in the square root of the integral and the Hilbert–Schmidt representation bound above, giving (M6).

Also for **any** two blocks in sectors, by (M5) and the trace norm factorization in (S10),
\[
          \mathbb E_s\|R_C M(s) R_{C'}\|_1
                        \le A^6 Y\,\|M_*\|_1 .                         \tag{M7}
\]

## M.3. A count stable under restriction and summation of blocks

For a finite, possibly rectangular, matrix set
\[
          n(X)=\sum_i\min(1,\sigma_i(X)^2)
               =\min_{X=E+F}\big(\operatorname{rank} E+\|F\|_{\rm HS}^2\big)
\]
with \(\sigma_i\) its singular values. Indeed split at singular value 1 for the upper bound. For the reverse, restricting \(F\) to the kernel of \(E\) gives the restriction of \(X\), of squared Hilbert–Schmidt norm at least the sum of squares after omitting the largest \(\operatorname{rank}E\) singular values. To see that lower bound, the complementary projection has diagonal entries in \([0,1]\) summing to the codimension in the right singular basis, so the discarded sum is maximized by taking the largest squares first.

In particular
\[
 \begin{split}
 n(X)&\le\min(\|X\|_1,\|X\|_{\rm HS}^2),\qquad
 n(X+Y)\le2(n(X)+n(Y)),\\
 n(UXV)&\le\max(1,\|U\|^2\|V\|^2)n(X),\qquad
 n(X)\le\sum_{\alpha,\beta} n(X_{\alpha\beta}),                  \tag{M8}
 \end{split}
\]
for any orthogonal rectangular block decomposition in the last inequality. For that inequality decompose in each block, add the ranks and use additivity of squared Hilbert–Schmidt norms on disjoint blocks. An extra term of rank \(r_1\) added to \(X\) increases \(n(X)\) by at most \(r_1\).

Here is a form of the strip argument of S.8 for use with a block diagonal reference. On each of two spaces labelled \(C,C'\) take a Hermitian matrix \(H_C\) of norm at most 1, a reference \(P_C\) of norm at most 1 and
\[
       T_C=|P_C|+t,\qquad R_C=(|H_C|+t)^{-1/2}.
\]
Suppose nested projections \(\Lambda_0^C,\ldots,\Lambda_N^C\), \(N=\lceil4Y\rceil\), commute with \(P_C\), and
\[
 \Lambda_j^C(H_C-P_C)=\Lambda_j^C(H_C-P_C)\Lambda_{j+1}^C,\quad j<N.
\]
Use the same hypotheses on \(C'\). Define
\[
       J_C=T_C^{-1/2}\Lambda_N^C(H_C-P_C)\Lambda_N^C T_C^{-1/2}.
\]
Whenever \(M=\Lambda_0^C M\Lambda_0^{C'}\), one has
\[
 n(R_C M R_{C'})\le 10^5 Y^2\left[n(J_C)+n(J_{C'})
                        + n(T_C^{-1/2}M T_{C'}^{-1/2})\right].         \tag{M9}
\]
Indeed run (S19) with \(D=H_C,\ F_*=P_C,\ D_1=P_C-H_C\) and the prescribed projections, now in an eigenbasis for \(P_C\) respecting the nested projections. The argument there used only the displayed propagation property, commutation with the reference, and the rank of the part of \(J_C\) of modulus \(>1/8\), which is at most \(64 n(J_C)\). Hence there is a subspace of codimension at most \(1280Y^2 n(J_C)\) where \(T_C^{1/2}\Lambda_0^C R_C\) has norm at most \(16\sqrt Y\). The same holds on \(C'\). Compress between these good subspaces and apply the product inequality (M8) to the middle matrix \(T_C^{-1/2} M T_{C'}^{-1/2}\). Removing these compressions costs at most the sum of the codimensions in rank, giving (M9).

## M.4. The hierarchy and its geometry

Put \(a_0=A^4\delta\). Assign each occupied transfer with \(0<|q|<h\) to the first eligible scale in increasing order of the \(a_j\), starting with the ball of radius \(a_0\) (scale 0). We may drop annuli with \(a_j\le a_0\), reducing \(m\), and assume \(a_0<a_1\le\cdots\le a_m\) if \(m>0\). All estimates with the reduced \(m\) imply the original ones. Denote the scale sets by \(E_0,\ldots,E_m\), and their successive unions by \(E_{\le j}\).

For level \(j<m\) take the largest dyadic side length
\[
                d_j\le a_{j+1}/(400K),\quad\text{so}\quad
                d_j>a_{j+1}/(800K).
\]
Use the grid of cubes of this side, refining \([-2,2)^3\), and intersect with the angular sectors of S.2. At level \(m\) take just the angular sectors within this single cube, \(d_m=4\). Intersections are assigned by a fixed boundary convention. All partitions are nested. A cell in this proof means one member of such a partition of **momentum space**, with the modes restricted to the kept shell. A child of a level-\(j\) cell is a member at level \(j-1\) contained in it. Repeated partitions are allowed. Projections onto cells or unions of cells are just coordinate projections.

For a cell \(C\) at level \(j<m\), its diameter is at most \(\sqrt3\, d_j < a_{j+1}/(200K)\). Thus all nonzero transfers present in \(H_C\) belong to \(E_{\le j}\). For \(j=m\) all distances within one sector are below \(h\), so this conclusion still holds. Also \(a_j/d_j\le800K\) at every level, including 0. At any level the number of cells within distance \(a_j\) of a given cell is bounded by \(A^2(3+1600K)^3\le (AK)^6\), by the grid and sector counts.

For later use, the set of points in \(C\) within distance \(a_j\) of a different cell lies in the union of the strips about the six faces of its cube and at most \(A^2\) bisecting planes of its sector. A segment to the other cell must meet one of these planes. In a cube of side \(d_j\) a strip of half-width \(w_1\) has volume at most \(4w_1d_j^2\), by slicing in a direction whose normal component has modulus at least \(1/\sqrt3\). In particular these strips have total volume at most \(A^3 d_j^2 a_j\).

For \(j\ge1\) let \(\Lambda_i^C\), \(0\le i\le N\), select all children of \(C\) meeting the strips about the same planes of half-width \((2i+1)a_j\). The selected cells are contained in the strips of half-width \((2i+2)a_j\), by the child diameter. These projections therefore have the following properties.

* \(\Lambda_0^C\) includes the \(C\) end of every transfer of length at most \(a_j\) to a distinct level-\(j\) cell.
* A transfer within \(C\) of length at most \(a_j\) from \(\Lambda_i^C\) lands in \(\Lambda_{i+1}^C\) for \(i<N\).
* The last projection uses a volume of at most \(A^4 Y d_j^2 a_j\) and at most
  \[
                       (AK)^6 Y (d_j/d_{j-1})^2                      \tag{M10}
  \]
  children. Indeed the full grid cubes for these children also lie in the same enlarged strips (their full diameters are less than \(a_j/200\)). Each child uses the fixed sector of \(C\), so one counts these disjoint cubes just once. Divide the volume bound by \(d_{j-1}^3\) and use \(a_j/d_{j-1}\le800K\).

## M.5. Interface estimate by induction

For two distinct cells \(C,C'\) at the same level \(j\), let \(M_{CC'}(s)\) be the part of \(-\delta\mathcal V(s)\) from \(C'\) to \(C\) corresponding to transfers in \(E_{\le j}\). In the next calculation \(\int_*\) denotes \(\int_{\mathcal B}dk\,\mathbb E_s\), still with \(y\) fixed. We claim
\[
 \int_* n\big(R_C M_{CC'} R_{C'}\big)
          \le F_j\delta^2 d_j^2,\qquad
             F_j=\left[(AK)^{60}Y^6\right]^{j+1}.                \tag{M11}
\]
When a cell is empty endpoints and counts involving it are interpreted as zero. We always integrate with the original unnormalized \(dk\). Counts for rows in a fixed momentum region then integrate to at most twice its volume by unfolding. For squared entries of \(M_*\) before a prefactor \(\delta\), a region of volume \(V_1\) for possible rows gives
\[
     \int_{\mathcal B}\|M_*\|_{\rm HS}^2\,dk
                     \le 3V_1\sum_q |v_q|^2\le3 V_1,             \tag{M12}
\]
by summing over the transfers for each row momentum.

At level 0 possible rows are in the strips of volume at most \(A^3 d_0^2 a_0\). In the notation of M.2, rank of \(M_*\) integrates to at most three times this volume (allow all physical components). Thus (M12) and Cauchy–Schwarz bound the integral of its trace norm by the same quantity. Apply (M7), including the factor \(\delta\) in \(M_{CC'}\), and \(n(X)\le\|X\|_1\). This proves (M11) since \(a_0=A^4\delta\).

Suppose now (M11) holds at level \(j-1,\ j\ge1\). For \(C,C'\) use as \(P_C,P_{C'}\) the direct sums of the child Hamiltonians. These are just the respective \(H_C,H_{C'}\) with cross-child interactions removed. The propagation property for (M9) follows from M.4, because every nonzero off-diagonal transfer in either matrix has length at most \(a_j\). The masks commute with the references and \(M_{CC'}=\Lambda_0^C M_{CC'}\Lambda_0^{C'}\).

Consider the three counts on the right side of (M9). Each is a matrix of interactions between **distinct children** with the child's own \(R\) on each end. All children involved belong to the final strips. Split the entries into the current scale \(E_j\) and earlier scales \(E_{\le j-1}\), using (M8). We detail the two costs, for any one of the three counts.

* **Earlier scales.** On any pair of contributing children this part is exactly their interface matrix from the preceding level with the prescribed weights. In the within-parent difference the child diagonal is absent, and in the cross-parent matrix both children are necessarily distinct. The strips keep entire children. For each row child there are at most \((AK)^6\) possible column children for the earlier scales. By the disjoint-block inequality of (M8), (M10) and induction, the integral of the count for this part is at most
  \[
        (AK)^{12}Y(d_j/d_{j-1})^2 F_{j-1}\delta^2 d_{j-1}^2
                      =(AK)^{12}Y F_{j-1}\delta^2 d_j^2 .
  \]
* **Current scale.** In every contributing pair of children choose any contributing distance \(q_0\), so \(q_0\ge a_j/K\) and \(q_0>A^4\delta\). Their diameters are at most \(q_0/200\). Equation (M6) applies, since the child sets and this choice can be fixed at each \(k\) independently of \(s\). Use \(n(X)\le\|X\|_{\rm HS}^2\) and sum the squared norms over all those pairs. In (M12) the entire row volume is at most \(A^4 Y d_j^2 a_j\), with no multiplicity from summing the squared entries. The cost is bounded by
  \[
              3\delta^2 A^{12}Y^2(K/a_j)\,A^4 Y d_j^2 a_j
                          \le (AK)^{18}Y^3\delta^2 d_j^2.
  \]
The factor \(a_j\) from the strip has cancelled the inverse scale in the spectral average.

Combining the two estimates and (M9) gives a sufficient recursion
\[
    F_j\ \ge\ 6\cdot10^5Y^2
          \big[(AK)^{12}Y F_{j-1}+(AK)^{18}Y^3\big],
\]
satisfied by the displayed \(F_j\). This finishes the induction.

## M.6. Final comparison

At the angular sectors \(j=m\), the direct sum of \(H_C\)'s is \(D\) of M.1. Apply (M11) and sum over at most \(A^4\) ordered cross-sector pairs. Integrating also over \(y\) gives for the part \(X_s\) of \(R(H-D)R\) with transfers below \(h\)
\[
          \mathbb E_s \mathcal I\big(n(X_s)\big)\le
                        80 A^4 F_m\delta^2 .
\]
This uses (M8) and \(d_m=4\). For the remaining two terms \(X_{f,1},X_{f,2}\) of (M3), use trace norm and squared Hilbert–Schmidt norm, respectively. Thus by (M8) the integrated \(n\) of the total weighted perturbation is at most four times the sum of these three estimates.

For a Hermitian \(X\) the number of singular values above \(1/2\) is at most \(4 n(X)\). Exactly the inertia argument of S.6 therefore gives \(N_D(-t/3,t/3)\le 8n(R(H-D)R)\). Apply (S4) and integrate. Since failure of (M1) implies \(t\ge\delta^{3/2}Z_0\), this yields
\[
     t/100\le 32\left[80 A^4 F_m\delta^2+A^{11}Y^4\delta^2 B_0
                         + A^{12}Y^6(\delta^2+\delta^{3/2}Z_0)\right] .
\]
It contradicts the assumed failure of (M1), proving the theorem.

## M.7. Tests and remaining losses

**Numerical.** In addition to the tests for S.1–S.8, sector_curved.py solves the two simultaneous energy equations for genuinely quadratic dependence, including changes of transverse frame, with transfer distances .18, .025 and .004. It tests the secant products, tensor Gram matrix and a radial alternative. In the original unperturbed vector run some double levels gave parameter roots separated by about \(5\cdot10^{-16}\). Individual eigenvectors there did not give a reliable orthogonality test. The recorded version uses a small generic constant splitting in the vector matrices as allowed by the approximation in M.2. The largest sampled absolute mixed secant product for distinct preimages was below \(5\cdot10^{-11}\). sector_tree.py checks (M8), the localized support and recurrence with two refinements and nondiagonal child Hamiltonians. For example in the second stage at test amplitude .025, the parent count was 3.18 and the fine block bound before any constants was 44.94 or less. See the matching text outputs.

**Limitations.** The loss in (M1) is per scale. It need not be small when \(m\) grows proportionally to \(\log(1/\delta)\), as could be required for a medium with power in every octave. Also the argument still uses the separate condition near length 2. The two-parameter transversality used for the current scale in M.5 concerns only small transfers and applies without any directional restrictions on those transfers.
