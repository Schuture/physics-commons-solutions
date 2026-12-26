# XVIII. An obstruction to comparison across spin sizes

**Refuted extension.** A comparison \(\gamma_n(P)\le C(P,S)\gamma_n(S)\) for larger integer \(P>S\) on the **homogeneous** rings would be very helpful in extending XII to all spins. A proof by such a comparison for general positive nearest-neighbor couplings cannot work. Here is a counterexample to that stronger inequality, including if the larger spin is required to have the same parity as the smaller spin.

**Proved.** Fix any \(P>S>0\), both admissible spin sizes. On even rings with positive bonds \(J\) write \(\gamma_n(S;J)\) for the full gap with these couplings. Then
\[
               \sup_{n,J}\frac{\gamma_n(P;J)}
                                  {\gamma_n(S;J)}=\infty ,
\]
even with \(0<J_i\le1\). This conclusion makes **no** assertion at \(J_i=1\) for all \(i\). The one-dimer coefficient below is the familiar perturbative decimation factor, as in Saguia, Boechat and Continentino [R, p. 1, general formula before (1) and spin-\(3/2\) example (1)]. We give the simultaneous-order calculation since iterating a one-pair approximation with no error control could be misleading.

Number the sites from 0 to \(2m+1\), \(m\ge1\). On each of the \(m\) edges \((2j-1,2j)\) use exchange 1. On \((2j,2j+1)\), \(j=0,\ldots,m\), use \(\epsilon\). Close the ring by a bond of strength \(\epsilon^{m+2}\), \(0<\epsilon<1\). For each fixed \(m,S\) we claim
\[
 \gamma_{2m+2}(S;J)=
   \left(\frac{2S(S+1)}{3}\right)^m\epsilon^{m+1}
                           +O_{m,S}(\epsilon^{m+2}).           \tag{XVIII.1}
\]
First omit the closing bond. Adding it back changes each eigenvalue by at most \(S(S+1)\epsilon^{m+2}\) by the Rayleigh principle on subspaces.

Let \(H_0\) be the sum on the dimers with the ground energy shifted to zero. Its ground projection \(P_0\) fixes all dimer singlets and leaves both end spins free. On \(Q=1-P_0\) the spectrum starts at 1. Let \(V=\sum_{j=0}^m x_j \mathbf S_{2j}\cdot\mathbf S_{2j+1}\). For \(|z|,\max|x_j|\) small the operator
\[
 A(z,x)=P_0VP_0-P_0 VQ\,[Q(H_0+V-z)Q]^{-1} QVP_0
\]
on the end spins is analytic by a convergent Neumann series on the complementary subspace. The low eigenvalues are exactly the roots of \(A(z,x)u=zu\) near zero, by solving for the \(Q\) component and substituting back. It commutes with simultaneous rotations. If **any** \(x_j=0\), it commutes with independent rotations of the two end spins since the chain splits there, hence it is scalar. This last assertion follows directly by commuting with the two \(S^z\)'s and the two raising operators. Therefore every nonscalar Taylor coefficient uses all \(x_j\)'s, and the leading possible degree in them is \(m+1\).

Compute the coefficient of \(\prod_{j=0}^m x_j\) at \(z=0\). Each ordering \(\sigma\) of the weak bonds contributes with sign \((-1)^m\), with \(m\) intervening resolvents \(Q H_0^{-1}Q\) understood on the complement. A dimer receives exactly two spin operators, one at each end. After the first it has spin one, since the three single-spin components on the singlet transform as a vector and have nonzero norms. After the second only its spin-zero component contributes, since that dimer will never be acted on again and the resolvents are diagonal in dimer spins. Its tensor factor is
\(\langle 0|S_{\rm left}^a S_{\rm right}^b|0\rangle=-S(S+1)\delta_{ab}/3\)
by the singlet identity and rotations. Thus the signs cancel and the end operator is
\[
   (S(S+1)/3)^m\,\mathbf S_0\cdot\mathbf S_{2m+1}
           \sum_{\sigma}\prod_{l=1}^m k_l(\sigma)^{-1}.
\]
Here \(k_l\) counts adjacent pairs of weak-bond indices \(j-1,j\) with exactly one in the first \(l\) places of \(\sigma\), the number of triplet dimers at the corresponding resolvent. This is positive for a nonempty proper prefix.

Set \(t_0=0\) and integrate
\(\exp(-\sum_{j=1}^m |t_j-t_{j-1}|)\)
over \(\mathbb R^m\). Changing to successive differences gives \(2^m\). Partitioning by the order \(\sigma\) of the \(m+1\) times and using their consecutive gaps gives exactly the sum above. The absolute Jacobian is one since one ordered time is fixed and the others are reconstructed by successive addition or subtraction, and the exponential decay rate on gap \(l\) is \(k_l\).

Set \(x_j=\epsilon\). On the total end-spin \(a\) subspace, \(a=0,\ldots,2S\), \(A\) acts by a scalar since each irrep occurs once, by the count in XII.2. Write \(B(z,\epsilon)\) for the normalized trace of \(A\). Uniformly for \(|z|\le C_{m,S}\epsilon\) these scalars are
\[
 B(z,\epsilon)+\epsilon^{m+1}
       (2S(S+1)/3)^m
            [a(a+1)-2S(S+1)]/2+O_{m,S}(\epsilon^{m+2}).
\]
The end-spin product has trace zero. The derivatives in \(z\) of \(A,B\) are \(O_{m,S}(\epsilon^2)\) by their definitions. For real small \(\epsilon\) each scalar has a unique fixed point in this interval for a sufficiently large fixed \(C_{m,S}\), by the derivative and endpoint bounds. These account for the \((2S+1)^2\) low eigenvalues counting multiplicity, and the rest remain above \(1/2\) by the operator norm bound on \(V\). Subtracting two fixed-point equations changes their difference by a relative \(O_{m,S}(\epsilon^2)\) due to \(B\). Thus spin zero is lowest, spin one is next and (XVIII.1) follows. The closing bond has the already stated smaller order.

At fixed \(m\) the gap ratio tends to \([P(P+1)/(S(S+1))]^m\) as \(\epsilon\downarrow0\). Letting \(m\) increase proves the obstruction. This order of limits needs no uniform estimate on the remainder in (XVIII.1).

