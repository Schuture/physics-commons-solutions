# LI. A sign obstruction for the Kennedy–Tasaki approach

**Proved.** This result concerns an integer-spin-specific route to the problem. In the spin-one open chain one can use the Kennedy–Tasaki unitary followed by an on-site basis diagonalizing the two commuting half-turns to get nonpositive off-diagonal matrix entries. For the formulas see [OH, (2), (4)–(5), (7)–(9)] at \(\alpha=0\). We give a classification for the higher spins. We call a Hermitian matrix stoquastic in a given basis if every off-diagonal entry is real and nonpositive.

Take integer \(S\ge2\), an even ring \(n\ge4\) in the problem, and number sites \(1,\ldots,n\). The conclusions also hold for the open chain obtained by deleting the last bond, and for arbitrary positive exchanges on the retained bonds. Write \(X,Y,Z\) for a site's spins,
\(R_\alpha=\exp(i\pi S^\alpha)\), \(P_\alpha=(1-R_\alpha)/2\).
Let
\[
 U=U_{zx},\qquad U_{ab}=\prod_{j<k}\exp(i\pi S^a_j S^b_k).
\]
The factors for distinct orthogonal coordinate labels \(a,b\) are \(1-2P_{a,j}P_{b,k}\). They commute since the half-turns commute for integer spin (their lifts commute up to the central sign in the spinor representation).

In **any** product orthonormal basis making \(U H U^\dagger\) stoquastic, all sites must use the same one of the following three eigenbases up to phases and permutations.
\[
                      X,\qquad Z,\qquad -iY R_z.              \tag{LI.1}
\]
All three are possible with suitable phases. In every such basis the resulting matrix agrees up to a permutation of configurations with the original Marshall-sign Hamiltonian. In particular **no** such basis diagonalizes both \(R_x,R_z\) locally. This refutes the extension of the spin-one sign and character-basis construction in [OH] to spin \(S\ge2\) for this interaction. It does not concern more general nonlocal unitaries or rule out other uses of the transformation.

## LI.1 Reduction to a bond

Define two triples of Hermitian matrices
\[
             C=(-X,-iYR_z,-Z R_z),\qquad
             D=(R_x X,-i R_x Y,Z).
\]
On an interior bond the transformed **negative** interaction is \(\sum C_\alpha\otimes D_\alpha\). Indeed \(U\) sends \(X_j\) to \(X_j\prod_{k>j}R_{x,k}\), \(Z_j\) to \((\prod_{k<j}R_{z,k}) Z_j\), and \(Y_j\) acquires both strings. This follows by acting on the two projections of each control spin and using the half-turn on the target. The strings cancel except at the displayed endpoints. On the closing bond each of the two endpoint factors has the form of a spin times one or more commuting half-turns, possibly none, up to sign. Each has trace zero. Indeed the rotation product is identity or another half-turn, and \(\operatorname{tr} S^\alpha R_\beta=0\) by pairing opposite magnetic numbers for \(\alpha=\beta\), or conjugating by \(R_\beta\) otherwise.

Consequently the normalized partial trace on any two consecutive sites \(j,j+1\), \(1\le j<n\), leaves precisely the transformed bond times its positive strength. This includes \(n=4\) and follows because every other term loses a traceless endpoint. In a stoquastic product basis the partial trace is stoquastic by summing entries. Thus it suffices for necessity to analyze a single bond, with independent unitary bases on its two sites.

For either \(A=C\) or \(A=D\), let \(J_i=S^i\), with \(i=1,2,3\) labeling the axes. Write \(\{a,b\}=ab+ba\). Direct use of the half-turns and the spin commutators gives, for distinct \(i,j,k\),
\[
 \begin{split}
 D_i&=-C_i R_i,\qquad A_i^2=J_i^2,\qquad \{A_i,A_j\}=A_k,\\
 \operatorname{tr} A_i A_j &=0,\qquad
 \operatorname{tr} A_i^2 = d S(S+1)/3=:\kappa,\qquad d=2S+1 .
 \end{split}                                                \tag{LI.2}
\]
For example \(\{C_1,C_2\}=i[X,Y]R_z=C_3\), \(\{C_2,C_3\}=i[Y,Z]=C_1\), \(\{C_3,C_1\}=[X,Z]R_z=C_2\). Passing to \(D\) uses \(R_iR_j=R_k\). Each \(A_i\) transforms by conjugation under the half-turns with the same signs as \(J_i\). These distinct nontrivial characters give the trace orthogonality. Use the notation \(A(u)=\sum_i u_i A_i\) for real or complex \(u\).

## LI.2 Consequences of the sign

Use the proposed bases throughout. In \(B=\sum C_i\otimes D_i\), entries changing only one site must all be zero. They are nonnegative and summing over the unchanged index gives zero since the matrices on that site are traceless. Thus the real span \(V_C\subset\mathbb R^3\) of the vectors of diagonal entries of the triple \(C\) lies in the subspace on which \(D(u)\) is diagonal. The latter subspace is contained in \(V_D\), by testing its orthogonal complement and using (LI.2), or by expanding \(u_i=\operatorname{tr} D_i D(u)/\kappa\). Reversing the two sides shows that both spans and both diagonal subspaces coincide with a single \(V\). Write \(r=\dim V\). We have \(r\le1\), since no two independent real combinations of \(C_i\) commute. Indeed the three commutators \([C_i,C_j]\) for cyclic pairs have distinct characters and are nonzero. This last fact also follows from
\[
            [A_k,[A_i,A_j]]=2(J_j^2-J_i^2),                  \tag{LI.3}
\]
by expanding \([A_k,A_iA_j]=\{A_k,A_i\}A_j-A_i\{A_k,A_j\}\). The squares on the right differ by the nonzero two-step ladder transitions in the \(k\)-axis basis.

On \(V^\perp\) take any real orthonormal coordinates. Regard the \(3-r\) corresponding \(C\) matrices as columns indexed by ordered off-diagonal entries, and likewise for \(D\). After division by \(\sqrt\kappa\) these are isometries \(E,F\) by (LI.2). The realigned matrix of the two-site changes divided by \(\kappa\) is
\[
                                M=EF^T .
\]
It is real and nonnegative by assumption. Both \(MM^T=EE^\dagger\) and \(M^TM=FF^\dagger\) are nonnegative orthogonal projections (use reality of \(M\) before multiplying). Each has an orthonormal range basis of nonnegative real vectors with disjoint supports. Indeed after grouping indices by connectivity of the positive entries, omit zero rows. Each block is strictly positive by taking powers along paths and idempotence. Its image of the all-ones vector is a strictly positive eigenvector of eigenvalue 1, and every real fixed vector is proportional by subtracting a maximal multiple leaving a nonnegative vector with some zero coordinate. The positive unit basis on these blocks is unique up to permutation.

For each \(A=C,D\) this gives an orthonormal **complex** basis of \(V^\perp\otimes\mathbb C\) in whose directions \(u\) the matrices \(A(u)\) have zero diagonal and nonnegative real entries. Their transposes permute this list. In fact transposition preserves its real span since \(A(u)^T=A(\bar u)\) for real-valued matrices in the list. It permutes the nonnegative unit basis of disjoint supports, since it and its inverse preserve the positive cone in that span, whose extreme rays are exactly the listed ones. Thus conjugation permutes the direction vectors.

Every one of these matrices has at most one nonzero entry per column and per row. To see this, sum \(A(u)A(u)^\dagger\) over the list, adding the square of the diagonal matrix in the real unit direction of \(V\) if present. The result is \(S(S+1)1\) by unitarity of the coordinates and (LI.2). Every summand has nonnegative off-diagonal entries, so each is diagonal. Nonnegative rows with zero mutual scalar products have disjoint supports. Apply this also to the transposes.

## LI.3 Only three directions

Work on the first site with \(A=C\). For any real direction \(v\) in the list or in \(V\), the matrix \(A(v)^2\) is diagonal by LI.2. Its Hilbert–Schmidt projection onto the triple has coefficient vector
\[
        \big(v_2v_3,v_1v_3,v_1v_2\big)\in V.                 \tag{LI.4}
\]
Indeed expand the square using (LI.2). The terms \(J_i^2\) have zero projection since they are invariant under all half-turns. The membership in \(V\) follows from diagonality.

If \(r=0\) and the list is real, (LI.4) requires all three axes, so \(J_1^2,J_2^2\) commute. They do not for \(S\ge2\). In the \(J_1\) basis \(J_2^2\) connects \(S\) to \(S-2\), whose squares differ. If \(r=0\) and there is a conjugate pair, the remaining real direction must still be an axis \(k\). The other two have the form \((e_i\pm i e_j)/\sqrt2\) up to phases, since they are conjugate and orthonormal. Their products with their adjoints are diagonal, so the difference shows \([A_i,A_j]\) is diagonal. This would commute with \(J_k^2\), also diagonal. In fact \([A_i,A_j]\) is, up to a nonzero scalar, \(\{J_i,J_j\}\) times a product of half-turns. This follows directly from \(C\) since exactly one of the two commuting-through signs in \(C_i C_j,C_j C_i\) is negative. The rotation product commutes with \(J_k^2\), and \(\{J_i,J_j\}\) has the same nonzero two-step transition in the \(k\)-axis basis. This excludes \(r=0\).

Let \(v\) span \(V\), real and of unit length. By (LI.4), \(v\) is an axis or all three components have the same absolute value. In the latter case a real off-diagonal direction \(w\) is impossible. Its vector in (LI.4) either vanishes, making \(w\) an axis, or has three nonzero components proportional to \(v\), forcing \(w\) parallel to \(v\) by taking ratios. Neither is perpendicular to \(v\).

If there is a conjugate pair in this latter case, its real and imaginary parts times \(\sqrt2\) are a real orthonormal basis of \(v^\perp\). Subtracting the two products with their adjoints shows that
\[
                      K(v)=\sum_{\rm cyclic} v_i[A_j,A_k]
\]
is diagonal, by the cross product of that basis. Thus it must commute with \(A(v)\). In \([A(v),K(v)]\) the component with the character of \(A_k\) equals
\[
                 2v_i v_j\{J_j^2-J_i^2,A_k\}
\]
for cyclic \(i,j,k\). Indeed the three terms with repeated coefficient \(v_i^2\) have trivial character by (LI.3), and
\([A_i,[A_i,A_k]]=2\{J_i^2,A_k\}-A_k\) follows by anticommuting twice. The displayed component is nonzero. Write \(A_k\) as a scalar times \(J_k\) times a product of half-turns commuting with the squares. Before that invertible last factor, the \(S\) to \(S-2\) entry of \(\{J_j^2-J_i^2,J_k\}\) has the nonzero multiplier \(2S-2\). This is a contradiction.

Thus \(V\) is a coordinate axis. The corresponding \(C_i\) has simple spectrum. It squares to \(J_i^2\), and on each two-dimensional nonzero square eigenspace a perpendicular half-turn exchanges its signs. Its zero space is one-dimensional. The corresponding \(D_i\) has the same eigenlines by (LI.2). At a site incident to two interior bonds the axes must match, since different squares do not commute. This propagates along the open path and proves (LI.1), including the claim about half-turns, since conjugating by some half-turn negates the diagonal operator.

## LI.4 Realization and permutation

In a common \(S^b\) eigenbasis for orthogonal axes \(a,b\), choose phases by rotating the standard \(Z,X\) pair to \(S^b,S^a\). Then \(R_a\) sends \(m\) to \(-m\) with phase \((-1)^S\) by the symmetric-power construction. Consequently \(U_{ab}\) acts by a permutation with phases. On a word of magnetic numbers \(m_j\), an odd \(m_k\) flips all earlier numbers and multiplies by \((-1)^{S(k-1)}\). The word phase factors by sites, and each parity is unchanged. The Marshall sign is also unchanged up to a constant since it uses only the parities. Thus an on-site choice of signs in this basis gives the Marshall matrix up to permutation. This proves the \(X\) case with \(a=z,b=x\). For the \(Z\) case use the other ordering of roles in the same factors of \(U\), with odd \(m_j\) flipping all later numbers.

For the remaining case put \(L=(-i)^{P_z}\), so \(L Y L^\dagger=-iY R_z\), since \(Y\) interchanges the two parity spaces. We have
\[
            U_{zx}=U_{zy}\prod_{j<k}(1-2P_{z,j}P_{z,k}).
\]
Here \(R_x=R_y R_z\). On the subspace where \(m=\sum_j P_{z,j}\), the last product is \((-1)^{m(m-1)/2}=(-i)^m i^{m\bmod 2}\). The last phase is a function of the global \(z\) half-turn, commuting with \(H\) and \(U_{zy}\). Hence \(UHU^\dagger\) is the conjugate by \(L^{\otimes n}\) of \(U_{zy}HU_{zy}^\dagger\). Apply the preceding construction at \(a=z,b=y\). Finally within any of the three eigenbases all other choices differ by permutations and phases. For a stoquastic result the diagonal and the absolute values off diagonal determine the matrix. This proves the full claim.

**Numerical.** `diagnostics/kt_checks.py` tests the spin algebra, commutator obstructions, two-site partial traces, singular values on the off-diagonal block and the three permutations. In developing the last test the order of the sites to be flipped was initially reversed. Correcting it as in LI.4 gave agreement for all three choices.

