# Finite-volume estimate in neutral cubes

**Proved (written corollary).** The comparison can be made quantitative in the number of electrons as well as the density. Use actual populations \(N_+,N_-\), \(N=N_++N_-\ge1\), \(\zeta=(N_+-N_-)/N\), and use these data in the two radii in (S1). Write \(E_N\) for the Dirichlet ground energy with the physical background and density of the problem. Uniformly in \(N,N_+,N_-\) and sufficiently small \(g=\alpha r_s\), in Hartree units,
\[
 \left|\frac{E_N}{N}- e_{{\rm FS},*}-R_*-X-I_*\right|
   \le C \left(g+g^{-111} N^{-1/3}\right).                              \tag{N1}
\]
In particular, for **all** \(N\ge g^{-336}\) this gives the \(O(r_s)\) accuracy of (W2) with the actual spin fraction. For even \(N\) with equal populations, the same right side of (N1), with an enlarged constant, controls
\[
 \left|\frac{E_N}{N}-e_{\rm FS}-A\log r_s-C-\lambda_1 r_s\log r_s\right|.
\]
Here the \(C\) in the expansion denotes the constant in Section 1. Sending \(N\to\infty\) at fixed \(g\) recovers the order of limits in the problem. This additional estimate gives explicit powers for a sufficient box size for that accuracy, with large unoptimized exponents. The \(O(g)\) term is still present at fixed \(g\), so (N1) alone does not quantify convergence all the way to the exact thermodynamic energy.

## N1. Sizes and a crude bound

Work in the scaled units of U1 and L1. We will bound the error by \(C(g^3+g^{-109}N^{-1/3})\) in these units. Write \(L_N=(N/\rho_*)^{1/3}\) for the scaled side. The absolute scaled ground energy per electron is bounded by a constant at all populations and sizes for \(0<g\le1\). For the lower bound use (Z3) in [SECTORS.md](SECTORS.md) at density \(\rho_*\) and multiply the interaction by \(g\). For the upper bound take plane-wave Slater determinants of the two populations on this cube, with all momenta bounded by an absolute constant. This is possible by a momentum ball count, adjusting the constant for small \(N\). Warp them as in U10.2 with \(\epsilon=L_N^{-3/2}<1/2\). The kinetic energy per electron is bounded by the derivative estimate there. The connected Coulomb cost is nonpositive by exchange, and the discrepancy cost is \(O(g(\epsilon L_N)^2)\) by U10.3, proving the assertion. The absolute scaled comparison \(g^2(e_{{\rm FS},*}+R_*+X+I_*)\) is also uniformly bounded by (S1)–(S4). Thus in either estimate one can restrict attention to \(N^{1/3}\ge C_0 g^{-108}\) for any fixed \(C_0>0\), enlarging the final constant.

## N2. Lower bound

Use exactly (L1), with \(L=g^{-100}\), the population-dependent tangents in S4.1 and the pressure lower comparison established in W2–W7 of [UNIFORM.md](UNIFORM.md). There are no size limits in (L11), with the corresponding chemical potentials. They are bounded by \(C g^{-9}\) including when one spin is absent. In applying L3 at finite \(L_N\), the count of summands meeting the scaled cube divided by \(L_N^3\) is
\[
 D_{\rm cell}^{-3}(1+O(L/L_N)),\qquad D_{\rm cell}=L-6g^{-20}.
\]
Indeed the one-dimensional count is \(L_N/D_{\rm cell}+O(1)\). The interior and exterior counts differ by only a bounded number per coordinate. One can also include all cubes in the exterior count since (L11) holds in the vacuum. The total number in each spin is exact, and the two sea counts per cell divided by \(V\) differ from \(\rho_* N_\pm/N\) by \(O(h)\) by the uniform ball estimates. Consequently after division by \(N\) the change from the limiting count in the sea and tangent terms is at most
\[
 Cg^{-9}L/L_N\le C' g^{-109}N^{-1/3}.
\]
The cell error \(O(Vg^3)\) contributes \(O(g^3)\) since the ratio of the augmented volume to the physical volume is bounded. The kinetic and image bounds used in L3 hold at every size.

The other use of the size limit in L3 was in the self-energy of the short background. For the cube the intersection fraction lost at displacement \(x\) is bounded by \(\sum_{j=1}^3 |x_j|/L_N\), from the product of the three overlap fractions. Hence its effect per electron in scaled units is at most
\[
 \frac{C}{L_N}\int_{\mathbb R^3}|x| j_m(x)\,dx
  \le C' g m^{-3}/L_N=C'g^{-14}/L_N
\]
by changing variables in the erfc integral. The electron attraction uses the full mass as a bound at every size. This proves the required finite lower bound.

## N3. A smaller trial cell

Here we use U1–U10, S3 and W1 with the following upper parameters
\[
 h=g^{108},\quad L=2\pi/h,\quad V=L^3,\quad R=g^{-1/2},\qquad
 \lambda=g^8,\qquad \xi=g^{20} .                                       \tag{N2}
\]
Here \(\xi\) is the internal Coulomb clamp in U9.1 and \(\lambda\) is the trial gap floor. We give the power checks for this change. The adjustment of the cell to an arbitrary particle number comes in N4.

* For U2.2 the errors from counting, the reciprocal floor and its Lipschitz constant are now \(O(h(1+R\lambda^{-2}))=O(g^{91})\) in the bounded domain of the holes. This also suffices for (W4), where \(a\ge\sqrt g\). In U2.3 and the tail of the Laplace representation in U7.1 even the old allowances \(O(hg^{-44})\) suffice. For (W5) use \(h/a\le g^{107.5}\), floor \(\lambda/a^2\gtrsim g^8\), and \(g/a\gtrsim g\) for the rescaled lower transfer cutoff. On bounded rescaled domains the kernel Lipschitz bound of U2.3 is still \(O(g^{-44})\), and the errors when integrating logarithmic moments are \(O_j((h/a)g^{-21})\) for every fixed \(j\). The absolute floor after scaling is at most \(g^7\) for these radii up to constants. Thus (U7)–(U9), (W4)–(W5) hold with the same right sides. The cutoff argument in U4.1 needs only a polynomial cell volume and \(\lambda\) bounded below by a power. The operator, trace and shift estimates U5–U8 are unchanged. The \(r^2\) error allowance in the ray argument easily covers \(h\) for \(r\ge g\).
* For U9.1, clamping changes the inner insertion polarization at most by \(C g\xi\lambda^{-2}/(1+\omega)^2=Cg^5/(1+\omega)^2\). This uses the bounded volume of the signed support at each transfer and the reciprocal-gap bound. With \(W\le1\) and total outer weight \(O(gR)\) it suffices. The analogous exchange bound uses \(\lambda^{-1}\) in place of \(\lambda^{-2}\). The sea quadrature uses no gap. The inserted value at zero is included in the same allowances since \(h<\xi\).
* For the remaining cubature comparisons, here is a table of **upper powers** \(b\) in \(O(g^{-b})\) for size and change per \(h\) on cubes with unchanged memberships. Where indicated, multiply by \((1+\omega)^{-j}\). The last two rows include the internal integrations and the effects of exceptional strips on the change, just as in U9.1.
 
| factor | size | change per \(h\) | \(j\) |
|---|---:|---:|---:|
| outer Coulomb, active | 1 | 2 | 0 |
| clamped Coulomb | 39 | 59 | 0 |
| one resolvent or reciprocal gap sum | 8 | 17 | 1 for a resolvent, 0 for the sum |
| \(\varepsilon-1\) | 11 | 20 | 1 |
| \(\Pi_{1,\lambda}\) | 59 | 79 | 2 |

Indeed each gap has Lipschitz bound \(O(1+R)\), giving the third row by the resolvent identity. The domain volume allowance is \(g^{-2}\) per momentum, and a boundary strip has allowance \(C h g^{-2}\) in the variable in which it is a spherical strip. For \(\varepsilon-1\) add 2 to \(1+8\) and to \(\max(2+8,1+17)\), respectively. For \(\Pi_{1,\lambda}\) add 4 to \(39+16\) and to \(\max(59+16,39+8+17)\). These bounds include variations of the outer transfer within a cube when its membership is unchanged. A sign or membership change at an inner label uses the size bound on the strip. For the outer \(v W\Pi_{1,\lambda}\), use \(W\le1\) and the Lipschitz bound by the change in \(\varepsilon\). The total power for the change is at most \(2+\max(2+59,1+20+59,1+79)=82\) including the last integration. For the ring log use the product of the bounds on \(\varepsilon-1\) and its variation. This restores the second frequency decay factor as in U9.1. The outer strips use only the size bounds, with the log subtraction bounded by \((\varepsilon-1)^2/2\). For exchange, multiplying the separate upper bounds \(g^{-59},g^{-17},g^{-2}\) for size or change per \(h\), and a total volume power 6, already suffices. A factor \(\min(1,g/r^2)^2\) allows another power 2. All these errors are covered by \(C h g^{-100}=C g^8\).

* Removing the floor in the direct ring costs \(O(g R\lambda)\). The crossed integral has the \(O(a^3(\lambda/a^2)z)\) cost of W1.2 in the coefficient, before multiplying by \(g^2\). For the insertion the inner \(L^1(d\omega)\) difference in U9.3 costs \(O(g\sqrt\lambda g^{-1/2})\), and the change in \(W\) in supremum costs \(O(g^{-1}\sqrt\lambda g^{-1/2})\). Multiply the latter by \(O(g)\) for the frequency integral of the polarization. The total outer multiplier mass \(O(g^{1/2})\) thus gives a change at most \(O(g^4)\). These estimates use the bounded-radius slice bounds in W1.2 without any negative power of a spin radius. All tail and inactive-transfer estimates are the old ones.
* In U10.2 \(d=L^{-1/16}=O(g^{108/16})\). In (U45) the expression \(d^{-2}(\sqrt\epsilon+R\epsilon L)+d^{-5/2}L^{-1/2}\) is \(O(g^{37})\) by substitution. Including \(R^3\) and multiplying the whole bound by \(O(g^{1/2})\) using (U43) gives \(o(g^3)\). The kinetic and density corrections are also sufficient.

This proves that the regular warped cell of W1, before adjusting to other spins and particle numbers, has the required upper estimate with absolute error \(O(g^3)\) per particle in scaled units for the kinetic plus **connected** Coulomb energy. Here we use (S8), the sea computation in U10.4 and the missing-population estimates in W1.2. Its particle number \(n\) obeys \(n/V=\rho_*+O(h+g^{15})\). In particular \(n\asymp g^{-324}\). The upper bound used for comparison is itself bounded in absolute value.


## N4. Exact occupations without a divisibility condition

Suppose \(N\ge n\). Use \(m_0=\lfloor(N/n)^{1/3}\rfloor,\ D_0=N-m_0^3 n\) and divide into \(m_0^3\) cubes of side \(\ell=(N/(\rho_* m_0^3))^{1/3}\). Then
\[
 0\le D_0\le7n m_0^2,\qquad
 c_1\le \ell/L\le C_1,\qquad
 |\ell/L-1|\lesssim h+g^{15}+1/m_0 .
\]
Indeed \(m_0\le(N/n)^{1/3}<m_0+1\). The **base** in each cell has \(n\) particles. First assign all bases the regular counts \(n_+,n_-\).

If \(m_0^3 n_\sigma>N_\sigma\) for one spin, convert this surplus to the other spin in as few bases as possible. This produces at most
\[
 1+\frac{m_0^3 n_\sigma-N_\sigma}{n_\sigma}
\]
replacement bases, with none necessary if there is no surplus. At most one spin has a surplus. The fraction replaced is \(O(m_0^{-3}+h g^{-15}+g^{15})\). Indeed if both radii are at least \(g^5\), then \(n_\sigma\gtrsim n g^{15}\) and the surplus is at most \(C m_0^3 n h\) by the absolute lattice errors, since \(N\ge m_0^3 n\). If the smaller radius is less than \(g^5\) the base has just the majority spin and its possible surplus is at most \(m_0^3 n a_{\min}^3/2\). In either case take the replacement bases to be Slater determinants of the required numbers at bounded momenta as in S3.3.

Distribute the \(D_0\) extra particles in the path order of S3.3 with cell increments
\[
 d_j=\lfloor jD_0/m_0^3\rfloor-\lfloor (j-1)D_0/m_0^3\rfloor .
\]
Now these integers can exceed one, but \(0\le d_j\le7n\). The remaining spin counts are both nonnegative and sum to \(D_0\), so simply allocate those spins to the extra places. For the extra particles use an independent Slater determinant of plane waves in \(R+1<|p|\le 2R+2\), before the same warp and dilation. The shell has at least \(7n\) orbitals per spin for small \(g\) by its volume and the boundary strip count. These orbitals are orthogonal to all the base orbitals before and after the isometries. Combine them with the base using exterior multiplication within each spin. Each cell and the full state have the specified counts exactly.

Here is the connected energy calculation for this operation. If \(\Gamma_\sigma\) is the base one-body matrix and \(P_\sigma\) the added projection, the total density is the sum of the densities. The change in the connected ordered pair density in a cell is
\[
 -\sum_\sigma\left(|P_\sigma(x,y)|^2+
       2\Re[P_\sigma(x,y)\overline{\Gamma_\sigma(x,y)}]\right).            \tag{N3}
\]
To see this decompose each creation and annihilation field into its pieces in the two orthogonal subspaces and their complement. In the distinct-particle, normally ordered expression only equal numbers of creations and annihilations in each piece and spin can survive. The base-only terms are unchanged, and the added-only terms are the Slater formula. With one particle in each piece the direct terms give the two cross products of the densities. In equal spin the other two terms require one exchange of the annihilation operators, giving the second term of (N3) with the minus sign. The products of densities cancel on subtracting the total density product. The integral of (N3) against Coulomb is nonpositive. Indeed diagonalize \(\Gamma_\sigma\ge0\). For each base eigenfunction \(u\) and extra orbital \(v\) the integrated cross term before the negative factor is the positive Coulomb form of \(v\overline u\), by the Fourier identity in U10.2. No independence assumption on different particles of the base is used.

The extra kinetic cost is bounded by \(C R^2\) per added particle, by the warp derivative bound and bounded dilation. The connected part of a replacement base is nonpositive. For regular bases the change on dilation costs at most
\[
 C (1+R^2)(h+g^{15}+1/m_0)
\]
per base particle by U10.3. Indeed the absolute connected energy per electron before dilation is \(O(g^{1/2}R)+o(g^3)\). The mean density profile in every cell is the same warp times its own constant mean, even for the added orbitals. Its mean stays bounded by the particle count and the cell volume. As in S3.3 the additional constant discrepancy has integral \(d_j-D_0/m_0^3\) in cell \(j\). The fluxes \(\lfloor j D_0/m_0^3\rfloor-j D_0/m_0^3\) are in \((-1,0]\), so the proof there with the componentwise affine field still applies, including the two endpoints. The normalized squared field cost is \(O((\epsilon L)^2+\ell^{-4})\), yielding \(o(g^3)\) per electron after multiplication by the interaction. Cross-cell connected terms vanish as in U10.3.

Adding these bounds, using the replacement fraction, \(D_0/N\le 7/m_0\) and boundedness of the target scaled value, gives the upper error
\[
 O(g^3+g^{-1}/m_0)=O(g^3+g^{-109}N^{-1/3}).
\]
Use \(m_0\ge (N/n)^{1/3}/2\) and \(n^{1/3}\lesssim g^{-108}\). For \(N<n\) the crude estimate of N1 suffices. This completes the proof of (N1) after division by \(g^2\).

**Numerical.** [boxes.py](audit/boxes.py) checks the mesh powers, finite population adjustments, the background overlap estimate and the additional-orbital formula using an arbitrary two-electron vector in a four-dimensional orbital space and explicit exterior products. See [boxes.out](audit/boxes.out).

