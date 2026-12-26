# Arbitrary lattice and arbitrary large index

**Proved by hand.** For each prescribed three-dimensional lattice I obtain complete Maxwell gaps at **every** sufficiently large index, with contrast tending to zero as an explicit power of the index up to an iterated logarithm. Folding a cubic example into a large cell only produces counts divisible by the folding multiplicity. The additional step is to use the localization from [INDEX.md](INDEX.md) to change the count by zero, one or two independently in each copy of a cube. Thus an arbitrary remainder in the count is possible. If the index is free, the fourth-power width lower bounds of [NOTES.md](NOTES.md) and [FLATTEN.md](FLATTEN.md) transfer directly to any prescribed lattice with an explicit period estimate.

## 1. Statement [proved]

Write the lattice as \(s_0 A\mathbb Z^3\) where \(s_0>0,\ |\det A|=1\), and set
\[
                  K_A=\max(1,\|A\|,\|A^{-1}\|),\qquad C_0=10^{60}.
\]
Use Euclidean operator norms. For any integer \(n\) and contrast allowance satisfying
\[
 n\ge \exp(10^{16})K_A^{12},\qquad
      C_0^6 K_A^{1/8}(\log\log n)^{1/4} n^{-1/24}
                \le\delta\le 1/2 ,                                   \tag{L1}
\]
there exists a real scalar \(1\le\varepsilon\le1+\delta\) with precisely that period group and a complete gap after \(n\) bands. Its relative width is \(\ge n^{-1/6}\) and the lengths of the three prescribed basis vectors in midpoint wavelengths are at most \(10^4 K_A n^{1/3}\). The index convention is the one in §1 of the I proof. This gives a weaker index exponent than on the cube. For the bound with no specified index see §6 below.

Use the sources in the main notes. The rotation and lattice rounding ideas and the use of coordinate harmonics for the full period group are from the supplied `files/review_existence.md`, rederived here. Letters I refer to [INDEX.md](INDEX.md). No large-index existence theorem is used. All statements through §6 are **proved**.

## 2. The cell and the integer residue [proved]

Let
\[
  H=C_0^{20}\sqrt{K_A}\, n^{1/6},\qquad
  J=\text{entrywise nearest integer matrix to }H A,\qquad
        d=|\det J|,\qquad n_0=2\lceil n/(2d)\rceil .
\]
Since \(\|J-HA\|\le 3/2\), \(J\) is nonsingular and \(H^3/2\le d\le2H^3\), by applying the norm bound to \((HA)^{-1}J-I\). Thus
\[
        n/(2H^3)\le n_0\le3n/H^3,\qquad
         n_0\ge\exp(10^{14}),\qquad 0\le n_0 d-n<2d.                 \tag{L2}
\]
Here \(n/H^3=n^{1/2}/(C_0^{60}K_A^{3/2})\), giving the large lower bound by (L1). The contrast condition in §1 of the I proof at \(n_0\) is met by (L1), since \(10^{26}2^{1/12} C_0^5<C_0^6\) and \(n_0\le n\).

Use the I construction through §6 at the even index \(n_0\), with \(q,B,L',\beta,g_*,t_*,\delta_0\) from that proof for **this** index. Set \(D_*=0\) initially. Consider the supercell with basis \(L'J\), consisting modulo translations of \(d\) cubes with side \(L'\). We will prepare the desired count in this supercell, then move it to the basis \(L' H A\).

For any fixed phase of the supercell, scalar or vector functions for the smaller periodic medium split into the \(d\) small-cell phases extending that phase. To see this, take representatives \(j\) of \(\mathbb Z^3/J\mathbb Z^3\), and write a function as its restrictions to the cubes translated by \(L' j\), in identical physical local coordinates. For the supercell multiplier \(e^{2\pi\mathrm i k\cdot l}\) under translation by \(L'Jl\), the small phases are \(\theta=J^{-\mathsf T}(k+r)\) modulo \(\mathbb Z^3\), where \(r\) runs over \(\mathbb Z^3/J^{\mathsf T}\mathbb Z^3\). Both quotients have size \(d\) by volumes of fundamental domains (a set of translates of the unit cube by quotient representatives is a fundamental domain). The matrix
\[
                   U_{j\theta}=d^{-1/2}e^{2\pi\mathrm i j\cdot\theta}
\]
is unitary, since sums of nonconstant characters vanish by translation. This gives the map from phase coefficients to cube restrictions with ordinary unnormalized \(L^2\) norms. Fourier series on the supercell also split into these classes, so the map respects the curl domain and each block has the stated small boundary phases. Multipliers periodic in the small cell respect these classes. If the supercell phase is nonzero modulo \(\mathbb Z^3\), all the corresponding small phases are nonzero. Thus for the unshifted auxiliary operator the relative count of §8.1 of the I proof is \(n_0d\). The low space \(U\) of the main proof (distinguished from the finite matrix above) also splits since the momentum cutoff is identical.

## 3. The localized three-component blocks [proved]

For the single top level in the distinguished sector on each axis in §5 of the I proof, the normalized eigenfunctions can be chosen so that their restrictions to the same physical cell differ from a fixed one by at most \(C_0^{-20}\) in \(H^1\), simultaneously for every phase. The paired normalized functions in §6.1 of the main notes can then be chosen to differ by at most \(C_0^{-18}\) in \(L^2\). We give details since small variation in eigenvalues alone would be insufficient here.

Before subtraction of the ground energy and scaling, take a real reference eigenfunction \(u\) in the periodic fiber at the new simple top level \(z\). The profile of the bump and the cell are as in §5 of the I proof. In the notation of §5.1 there, \(u=R_\theta b u\). The weight \(e^\psi\) on the support of the smoothed bump \(b\) is at most 2, since the support extends only \(C_0^{-40}\) beyond \(I\), \(\psi\) vanishes there on \(I\), and \(\|\psi'\|_\infty\le 20\cdot10^{-10}q\). The conjugated estimates there show that the \(H^1\) norm of \(u\) on \(|x|\ge 3L/8\) is bounded by \(10^4 e^{-10^{-10} qL}\), using \(\|b\|_\infty\le 3\cdot10^{-5}q\). Thus the cutoff \(\chi u\) of that subsection is a trial vector in **every** phase with residual at \(z\) at most \(q C_0^{-60}\) by the commutator bound and (I4), and its \(H^1\) difference from \(u\) is below \(C_0^{-60}\).

All other eigenvalues are at distance \(\ge g_* q/3\) from \(z\) by §5 there. Projecting \(\chi u\) off the special eigenfunction has \(L^2\) norm at most \(3C_0^{-60}/g_*\). The same projection has \(H^1\) norm at most \(10^2 C_0^{-60}/g_*\) by taking its inner product with its residual and using the potential bound \(<1/10\) and \(|z|\le2\). Normalize the projection onto the special eigenfunction to fix its phase. Its norm before normalization differs from one by at most \(5 C_0^{-60}/g_*\), and normalized eigenfunctions have \(H^1\) norms at most 3 by the equation. These estimates give the asserted \(H^1\) bound also after the common scaling by \(\sqrt{\mathcal T}\), including normalization. The paired function is \((\partial-w_i)u_i/k_i\) with \(k_i>.5\). The squared \(k_i\)'s over the phases differ by at most \(5t_* q\) by the single-level bounds. Thus the claim for the paired functions follows from (I10) and the preceding estimates.

In each small phase \(\theta\), take the three normalized component products of the special levels as in §6.1 of the main notes. They span an invariant block, including its longitudinal mode. Denote the isometry from \(\mathbb C^{3d}\) onto this direct sum in the supercell by \(W\), using coordinates indexed by \(\theta\) and the three components. Denote by \(W_0\) the same map into the space of cube restrictions using the fixed reference products instead. This latter map is only needed on \(L^2\). For \(P_*\) of §6 of the I proof we have
\[
    \|W-W_0\|\le C_0^{-16},\qquad
    \|W^*P_*W-I_d\otimes P_0\|\le C_0^{-23}q,                         \tag{L3}
\]
where \(P_0=(|v_0|^2-1)I-v_0v_0^{\mathsf T}\) uses the three reference square roots in (I11). For the first bound telescope the products of three normalized factors. Before passage to cube restrictions the difference is block diagonal and passage to those restrictions is unitary. Thus no factor of \(d\) is incurred. For the second bound use the \(5t_* q\) estimates in each \(3\times3\) matrix (I11). On the orthogonal complement of the range of \(W\), \(P_*\) has spectral distance at least \(g_*q/4=25\beta q\) from zero, by §6 of the I proof including the rescaling.

## 4. Selecting the count [proved]

In each cube \(j\) choose a number \(r_j\in\{0,1,2\}\), with \(\sum_j r_j=n_0d-n\), possible by (L2). Define the multiplication perturbation \(D\) on the supercell by using, in cube \(j\),
\[
 D_j=0,\quad 10\beta q\,{\bf e}_3{\bf e}_3^{\mathsf T},\quad
             10\beta q I
                      \qquad\text{for }r_j=0,1,2\text{ respectively}.
\]
The boundary planes can be ignored. Put \(D_f=(U\otimes I)^*\operatorname{diag}(D_j)(U\otimes I)\), for \(U\) the finite unitary of §2. Since these matrices are **diagonal**, \(DW_0=W_0D_f\), even though the component products differ between components. With \(P_W=WW^*\), put
\[
          D'=W D_f W^* + (I-P_W)D(I-P_W).
\]
By (L3), \(\|DW-WD_f\|\le20 C_0^{-16}\beta q\), giving \(\|D-D'\|\le100 C_0^{-16}\beta q\) by compression to the blocks. The perturbation \(D'\) is only used for a count comparison in a fixed fiber.

For \(P_*+D'\) the special block differs in norm by at most \(C_0^{-23}q\) from
\(I_d\otimes P_0+D_f\), which is unitarily equivalent to the direct sum of \(P_0+D_j\). By (I11)–(I12), for \(r_j=0,1\) their counts of negative eigenvalues are respectively 3 and 2, with distances at least \(\beta q/2\) from zero. For \(r_j=2\) the whole matrix is shifted by \(10\beta q\), leaving one negative and two positive with the same lower bound on distance. On the complementary subspace the distance stays at least \(15\beta q\), also along the path with \(t D'\), \(0\le t\le1\). It follows that \(P_*+D\) has inverse norm \(\le4/(\beta q)\) and that the change of low Schur negative inertia from \(P_*\) is exactly \(-\sum_j r_j\).

For the last inference, first use the path with \(tD'\). In the argument of (I16) use a threshold change \(|z|<\beta q/10\). The high block is still invertible by (35) since \(\|D'\|\le10\beta q\). The only kernel changes with \(z\) come from the finite special block and agree with those of its matrix. Thus the difference between low Schur inertia and negative inertia of this finite block is constant on that path by exactly the local constancy argument of (I16). The special block had \(3d\) negatives at \(t=0\). On the segment from \(D'\) to \(D\) there is no kernel by the norm bounds, so the low inertia at zero stays fixed. Consequently, subtracting one per low momentum as in (I16) leaves count \(n\) in every nonzero supercell phase.

Use the construction in §7 of the I proof with \(D\) in place of \(D_*\). Only the bound \(\|D\|\le10\beta q\le a^2\) enters the Schur expansion and comparison. In particular this matrix is added to the multiplication part of (39) and is never differentiated. Nor does it enter (49). The fast shifts still belong to the reciprocal lattice since they did so in the small cube. Thus (I14) applies, and the factor 4 in place of 3 in the auxiliary inverse norm still gives inverse norm \(< 40/(\beta q)\) after the two comparisons. This suffices for (I15) with \(b_*=\beta q/10^5\). The electric part of (I16) on the supercell gives the stated magnetic count.

For the scalar limit use §8.2 of the I proof on the union of the cubes, taking the box approximations separately inside each cube where all the multipliers are continuous up to the faces. These boxes give the periodic partition up to null sets. The Fourier and compactness arguments use frequencies of the supercell lattice in place of those of a cube. The norms \(|k+(L'J)^{-\mathsf T}2\pi m|\) still grow at least linearly with \(|m|\) outside a finite ball for a fixed cell, which suffices for compactness and the continuity argument. Keep the primitive-cell mixing step for after the change of lattice. We have obtained the interval (51) and count \(n\) with the supercell basis \(L'J\).


## 5. Transport to the prescribed lattice [proved]

Map physical space by \(T=HA J^{-1}\) and pull the scalar dielectric along with it, so the value at \(Tx\) is the old value at \(x\). At a fixed reduced quasi-momentum in material coordinates, each physical momentum \(p\) changes to \(p'=T^{-\mathsf T}p\). Write
\[
         e_*=\|T^{-\mathsf T}-I\|
                \le 4 K_A/H \le 8 C_0^{-40} q .
\]
For the first inequality use \(T^{-\mathsf T}=H^{-1}A^{-\mathsf T}J^{\mathsf T}\). For the second, \(q\ge n_0^{-1/3}\ge H/(2n^{1/3})\) by (L2). In particular \(e_*< b_*/100\).

For nonzero momenta use the rotation \(R_p\) taking the direction of \(p\) to that of \(p'\) through the smaller angle, with identity on the orthogonal line, and the identity for equal directions. Then for each transverse Fourier coefficient \(u\),
\[
 p'\times R_pu-p\times u
     =(|p'|R_p-|p|I)(\widehat p\times u),\qquad
           \||p'|R_p-|p|I\|=|p'-p|.
\]
The norm follows by taking the squared norm on the rotation plane and its orthogonal line. At zero momentum keep constants fixed. These maps together preserve the mass norm using normalized cell measure. Transferring the curl forms to the same reduced cell leaves the scalar weight unchanged. By Parseval and \(\varepsilon^{-1}\le1\), the square roots of the two forms on corresponding fields differ by at most \(e_*\) times the free curl norm, hence by at most \(2 e_*\) times the original form square root. Density of Fourier truncations and min–max transfer every squared-frequency eigenvalue with multiplicative factors between \(1-5e_*\) and \(1+5e_*\). This argument uses scalar coefficients in physical space throughout.

It follows that (51) still holds with radius \(b_*/3\) in place of \(b_*/2\). Mix in a proportion \(<b_*/100\) of the three-cosine marker of §8.2 of the I proof, using the reduced coordinates of this cell. The count \(n\) and the interval of radius \(b_*/4\) persist, and avoiding the three exceptional mixing values gives the full period group. The actual gap thus has relative width at least \(b_*/2\ge C_0^{-14}q\ge n^{-1/6}\), the last inequality by the lower bound on \(q\) above. Before the last dilation the midpoint is \(\le3\) by §9.1 of the notes. The basis lengths in the stipulated units are therefore bounded by
\[
             L' H K_A\le10^3 n_0^{1/3} H K_A
                         \le10^4 K_A n^{1/3}.
\]
Dilate by \(s_0/(L'H)\) to give exactly the requested period group. By a change of variables the squared frequencies scale by the inverse square of the dilation, preserving the index, relative width and normalized lengths. This proves (L1) and the assertion following it. \(\square\)

## 6. If only the lattice is specified [proved]

Take either cubic lower bound for Maxwell from (1) in the main notes or (F1) or (F26) in the phase supplement. Write \(w\) for the stated lower bound on width and \(P\) for the upper bound on the cubic side in midpoint wavelengths there. On the prescribed lattice with no index restriction we get
\[
    \text{relative width}\ \ge w/8,\qquad
    \text{basis lengths in midpoint wavelengths}\ \le
                                      2\cdot10^4 K_A^2 P/w .         \tag{L4}
\]
Indeed use \(H=10^4 K_A/w\) and the same rounding as in §2. Use the original medium on the resulting supercell with no modifications to the count. An interval of radius \(w/4\) times the old actual midpoint around that midpoint is excluded for all phases. By §9.1 of the notes nonzero phases have all eigenvalues in the full spectrum, and at zero every positive eigenvalue is a limit along a ray by the constant-plane argument in §8.2 of the I proof. Thus exclusion also holds after folding. By §5 here the eigenvalue transport costs at most \(5e_*\le.002w\) in relative change. Mix in the reduced-coordinate marker with proportion less than \(w/1000\), using \(\delta\) for the contrast. The excluded interval with radius \(w/16\) times the old midpoint persists, giving width at least \(w/8\). The new midpoint before dilation is within a factor of 2 of the old one by the gap ratio bound and containment of the old midpoint. Apply the same final dilation to obtain (L4). For (F1) one can start with the trigonometric polynomial of the T or M proof. The affine change and the marker then preserve finiteness of the Fourier support.

## 7. Verification and scope

**Numerical.** `scripts/test_lattice.py`, with output `output/test_lattice.txt`, compares normalized special eigenfunctions across the four tested boundary phases of a discrete chain, tests the finite character matrices and the local action on supercells of 4, 5 and 9 copies, and checks inertia at every residue from 0 to \(2d\) in finite perturbed blocks. It also checks the rotation formula, affine transport and the scale inequalities. I corrected a real-array assignment which initially discarded imaginary parts in the unitary mixing test, and simplified log-scale inequalities before evaluating them to avoid subtracting extremely large nearly equal quantities.

**Limitations.** The cubic proof uses the product structure of aligned axes. Here approximating lattice shape by the larger cell loses a factor in the index exponent. This proof does not give the conjectured index rate. Neither this extension nor the index construction is needed for the main lower bound.

