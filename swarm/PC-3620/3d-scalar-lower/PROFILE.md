# A joint obstruction from low frequencies and backscattering

**Summary [proved].** In a family of arbitrary 3D scalar media, the power near zero and the power near twice the gap wavenumber must both be considered for a gap wider than quadratic by a power of the contrast. In particular I rule out every exponent below two if the power at nonzero lengths up to \(r\) is \(O(r)\) in midpoint-wavenumber units, regardless of the power near length 2. More generally the two power bounds can compensate one another, with an explicit exponent below. This extends RECURSION.md by controlling the subdivision of a momentum cube in terms of the actual small transfers. The argument clips eigenvalues of auxiliary compressed perturbations and pays a trace-norm cost using local Fourier power.

## 1. Statement [proved]

Let \(\Lambda\) be a gap midpoint, \(b\) its relative width. Use the rescaled transfer vectors \(q\in\Gamma^*/\sqrt\Lambda\) as in RECURSION.md and write \(\mu(q)=|\widehat V(q)|^2\) for the associated squared Fourier coefficients with this relabeling. Then \(\sum\mu(q)\le1\). Define, for positive \(r,h\),
\[
 U(r)=1+\sup_{y\ge r}\frac1y
                \sum_{0<|q|\le\min(y,.02)}\mu(q),\qquad
                x(h)=h\sqrt{U(x(h))}.                                  \tag{G1}
\]
The function \(U\) is nonincreasing and \(r U(r)\) is nondecreasing. Indeed in the supremum one can replace \(y\ge r\) by \(y>0\) and the denominator by \(\max(y,r)\). This also gives continuity, so \(x(h)\) exists uniquely and increases with \(h\). Put
\[
 L=1+\log(1/\delta),\qquad
 D=1+\left(\sum_{|q|\ge 1/16}
        \mu(q)\,U\big(x(\max(\delta,|\,|q|-2|))\big)\right)^{1/2}.
\]
For every \(0<\delta\le1/2\),
\[
                \boxed{\displaystyle b\le10^{162}L^{12}\delta^2 D.}     \tag{G2}
\]

**Consequence for families.** Suppose for \(0\le\alpha\le1,\ \beta\ge0,\ C_0,C_2\ge0\),
\[
  \sum_{0<|q|\le r}\mu(q)\le C_0 r^\alpha\quad(\delta\le r\le1),
  \qquad
  \sum_{|\,|q|-2|\le h}\mu(q)\le C_2 h^\beta
                                              \quad(\delta\le h\le1).
\]
Then one has
\[
 b\le10^{164}(3+C_0)^{1/(3-\alpha)}\sqrt{1+C_2}\,
 L^{25/2}\delta^{\,2-\max(0,(1-\alpha)/(3-\alpha)-\beta/2)}.             \tag{G3}
\]
In particular, if \(\beta\ge2(1-\alpha)/(3-\alpha)\), fixed constants of this type rule out every exponent below two. The conclusion for \(\alpha=1\) needs only the first condition as we can always take \(\beta=0,C_2=1\). The same is true with \(\alpha,\beta\) both zero for the exponent \(5/3\), though DETUNING.md gives a smaller logarithm there.

To deduce (G3), first \(h\le x(h)\) and \(x(h)^2\le h^2+h\) by \(U(x)\le1+1/x\). For \(\delta\le h\le2\), \(x=x(h)\le3\) and \(U(x)\le(3+C_0)x^{\alpha-1}\), using Parseval above 1. Hence
\[
             U(x(h))\le (3+C_0)^{2/(3-\alpha)}h^{-m},
                \qquad m=2(1-\alpha)/(3-\alpha).
\]
Bound the first group \(|\,|q|-2|\le\delta\), then the dyadic groups up to 1 by their upper endpoint power bound and the weight at their lower endpoint. Truncate the final group at 1. The sum of the bounds before the factor \((3+C_0)^{2/(3-\alpha)}\) is at most \(8L C_2 \delta^{\min(0,\beta-m)}\), since \(2^m\le2\) and there are at most \(4L\) groups. For larger radial distances use monotonicity and total power at most 1. This proves (G3).

## 2. Comparison at a prescribed mesh [proved]

We give the changes and the estimates to be used with [RECURSION.md](RECURSION.md), retaining (A1)–(A8) of [AVERAGING.md](AVERAGING.md). Normalize the midpoint to 1 and suppose \(\delta\le10^{-40}\). The elementary estimate \(b\le4\delta\) suffices for larger contrasts. Use the shift boxes \(Q_j\), integrals \(\langle\ \rangle_j\), \(H=\lceil 2L\rceil\) and notation for resolvents of RECURSION.md §§1–2.

Use the same class of direct sums \(D_0\) of matrices (A1) supported on small cubes of side .01. Each block has distinct momenta, and copies in different blocks are allowed. Require that within each block the perturbation have a constant diagonal \(c\), \(|c|\le\delta\), and off-diagonal part \(T\) satisfying in each row
\[
              \sum_{0<|p-p'|\le y}|T_{pp'}|^2\le\delta^2 y U(y)
                                 \qquad(y>0).                           \tag{G4}
\]
The perturbation \(cI+T\) has norm at most \(\delta\) by (A1). The compressions of our original potential satisfy (G4) since the diameter of each cube is less than .02, and all these requirements are inherited by further compressions and direct sums.

With the stacked smooth isometry \(C\) in (B7) and fine compression \(D_f\) of mesh \(r\), take \(N=\dim D_0,\ S_z(A)=z(A+\mathrm i z)^{-1}\), and
\[
             X_z=S_z(D_f) C-C S_z(D_0).
\]
Let \(A_j\) now denote the least constant at least one, uniform in all these systems, such that
\[
 \langle\|X_z\|_2^2\rangle_j \le A_j N\delta^2 U(r)
         \qquad(\delta^2\le r\le1,\ \delta^2\le z\le1).               \tag{G5}
\]
Matrix subscripts 2, 1 mean Hilbert-Schmidt and trace norms. One has \(A_j\le4/\delta^2\) by \(\|X_z\|\le2\). The objective of §§2–3 is
\[
                 A_j\le10^{40}L^7\sqrt{A_{j+1}},\qquad
                        A_0,A_1\le10^{82}L^{14}.                        \tag{G6}
\]

### 2.1 Truncation on auxiliary blocks

For (G5) at a mesh \(a\), allow a **modified** auxiliary matrix \(D_f^c\) obtained by clipping the eigenvalues of the off-diagonal part \(T_f\) of the fine perturbation on each piece to \([-a,a]\), retaining the scalar diagonal part separately. The clipping acts only on the constant perturbation, not on the free diagonal. We use \(D_f^c\) in place of \(D_f\) only inside auxiliary comparisons. It need not satisfy (G4). Its perturbation has norm at most \(3\delta\) since \(\|T_f\|\le2\delta\). Let \(Y=D_f^c-D_f\). Then
\[
                  \|Y\|_1\le\|T_f\|_2^2/a\le 32 N\delta^2 U(a),          \tag{G7}
\]
by the spectral theorem for a Hermitian matrix, (G4) with \(y=4a\) and \(\dim D_f\le8N\).

For either fine matrix \(M\), \(\int_{Q_j} S_z(M)^*S_z(M)\,dk\le 100z I\) by (A3) and dyadic summation (as after (A7)). This is also valid for the reversed product, by normality. The resolvent identity gives
\[
 \begin{split}
 \big\langle\|S_z(D_f^c)-S_z(D_f)\|_2^2\big\rangle_j
 &\le \tfrac2z\big\langle\|S_z(D_f^c)Y S_z(D_f)\|_1\big\rangle_j
 \le 200\|Y\|_1 .
 \end{split}
\]
The first step uses the operator bound 2 on the difference, and the second factors \(Y\) with \(|Y|^{1/2}\) on both sides of its sign and uses Cauchy-Schwarz. Thus (G5) holds with this modified auxiliary matrix at cost at most \(10^5 A_j\) in place of \(A_j\), by adding the unmodified comparison.

### 2.2 Coupling lemma

Consider two systems satisfying (G4), each of dimension at most \(N'\), and a fixed matrix \(W\) between them with zero entries at equal momenta. Use the subdivision of both with mesh \(a\ge\delta^2\) and either ordinary or modified auxiliary matrices. Suppose (R4) holds with these auxiliary matrices for \(s\le w\le1\) and constant \(K\ge1\). The matrix inserted between them is still \(W_f=C_1 W C_2^*\). Then, for \(\delta^2\le u\le v\le2\), the decomposition of (R5) reads
\[
 P_u(D_1) W P_v(D_2)=U_1+Y_1,\qquad
 \begin{split}
 \langle\|U_1\|_2^2\rangle_j &\le 10^{24} K H u\max(v,s) M(W),\\
 \langle\|Y_1\|_1\rangle_j &\le 10^{24}\sqrt K\, L H
          \sqrt{uv N'\delta^2 A_{j+1} U(a) M(W)} .
 \end{split}                                                          \tag{G8}
\]
Here \(M(W)=\sum |W_{pp'}|^2/|p-p'|\) over the nonzero entries. Indeed the only invocation of the comparison bound (R2) in that argument is to derive (R6). Its right side now uses \(10^5 A_{j+1}U(a)\) in place of \(A_{j+1}/a\), by (G5) and §2.1. All multiplier identities there remain valid with the modified fine matrix. In particular the free derivatives still intertwine with \(C\), and the perturbation of the auxiliary matrix is independent of \(k\), so the derivative formula for \(X_w\) and the estimate for the difference of the maps \(T_w\) still hold. The first term in (R5) uses (R4) directly. The second uses the square root of the (R6) bound. This proves (G8) with room.

For transfers between pieces with representative distances \(10^4a\le d\le .1\), \(a\le10^{-8}\), and both lying within a single original block, the **modified** choice gives (R4) with \(K=1,s=0\), even if \(a<\delta\). To check this, in AVERAGING.md §4 shift both center energy coordinates \(U,V\) there by the same \(c\), and the two free diagonals by \(c\) as well. The remaining perturbations have norm at most \(a\). For windows of at least that size use (A5) with \(a\) as perturbation bound. Its proof uses the free weights shifted by \(c\), leaving the Jacobian in (A6) unchanged, and all monotonicity estimates are unchanged. With both widths below \(a\), the shifted center energies have absolute value at most \(18a\) and their difference is unchanged, giving \(|z+d/2|\le18a/d\). Thus the narrow cylinder with \(\rho<1000a/d\) is empty for these windows since it would force \(|z|>.8\). The remaining area and frame arguments involve only differences and derivatives, unchanged by \(c\). This proves the claim by the same dyadic summation as (A8). Before applying this observation to a nonzero block of \(W_f\) the two scalar diagonals must be equal. That condition is why the original block is specified.

## 3. Recursion [proved]

For the comparison (G5) use the **ordinary** fine compression and set \(Z=D_f C-C D_0\). The two original matrices to be compared in (G8) will be \(D_f,D_0\), each a system satisfying (G4). Split \(Z\) at lengths \(q_*=10^{10}\delta^2\), then dyadically with upper limits \(q=2q_*,4q_*,\ldots\) up to the first at least .02. Here \(q\) is a length. Use (B7) and (G4) in each row of the original block, summing over the copies of a given momentum. For the first group \(Z_*\) and a subsequent group \(Z_q\) we have
\[
 \begin{split}
  \|Z_*\|_2^2 &\le100 N\delta^2 q_* U(q_*) \min(1,q_*^2/r^2),\\
        M(Z_q)&\le200 N\delta^2 U(q)\min(1,q^2/r^2).
 \end{split}                                                         \tag{G9}
\]
For example the weight of one entry in the second sum, apart from its squared modulus in the original perturbation, is at most \(200\min(1,q^2/r^2)/q\).

Take \(z\le u\le v\le2\). For the first group use (A3) on one side, giving
\[
 \langle\|P_u(D_f) Z_* P_v(D_0)\|_2^2\rangle_j
    \le 4u\|Z_*\|_2^2\le10^{13}uv N\delta^2 U(r).
\]
Here \(q_*\le10^{10}v\) and \(U(q)\min(1,q/r)\le U(r)\). For the other groups in (G9), use (G8) at \(a=10^{-10}q\ge\delta^2\), taking the modified auxiliary matrices and \(N'=8N\). Nonzero entries of the lifted \(Z_q\) connect pieces from the same original block for \(D_0\), and all copies inherit the same scalar diagonal. The representative distances are at least \(q/2-8a\) and at most .02. Therefore \(K=1,s=0\) apply. In particular, for **each group**, using \(U(a)\le10^{10} U(q)\), we obtain
\[
 \langle\|U_1\|_2^2\rangle_j\le10^{27}Huv N\delta^2 U(r),\qquad
 \langle\|Y_1\|_1\rangle_j\le10^{32}LH\sqrt{uv A_{j+1}} N\delta^2 U(r).
                                                                         \tag{G10}
\]
In the second bound the product \(U(q)\min(1,q/r)\) is essential. Take \(Y_1=0\) in the first group. The reversed windows have the same bounds by adjoints.

For the identity \(X_z=-S_z(D_f)Z S_z(D_0)/z\), use dyadic spectral blocks of endpoints \(z,2z,\ldots\) up to the first at least 1, as in RECURSION.md §3. All spectra in the shift boxes are contained in \([-1,1]\). At endpoints \(u,v\) the cost of the two multipliers combined is at most \(4z/(uv)\), and \(z/\sqrt{uv}\le1\). Restrict (G10) to each pair of blocks and sum at most \((4L)^3\) terms. By triangle inequalities in the two integrated norms, with \(H\le3L\), this gives a decomposition \(X_z=U_*+Y_*\) with
\[
 \langle\|U_*\|_2^2\rangle_j\le10^{34} L^7 N\delta^2 U(r),\qquad
 \langle\|Y_*\|_1\rangle_j\le10^{37} L^5\sqrt{A_{j+1}} N\delta^2 U(r).
\]
Pair against \(X_z\), using \(\|X_z\|\le2\), so \(\|X_z\|_2^2\le\|U_*\|_2^2+4\|Y_*\|_1\). This proves the first inequality of (G6). Iterating from \(A_H\le4/\delta^2\) proves the other two, since the geometric sum of exponents of the coefficient is below 2 and \((4/\delta^2)^{2^{1-H}}\le2\).

## 4. Applying the refined estimate [proved]

Use the plateau partition and matrices of RECURSION.md §5. In this section \(D\) means the scalar in (G2), and we write \(D_0\) for the direct sum of the initial compressions there. Their dimension is at most \(8N_0\), with \(N_0\) the number of original momenta in the annulus. They satisfy (G4). Use \(t\ge\delta^2 D\), \(t<.001\). As in §5.1 of that note, decompose \(P_u(D_0)W P_v(D_0)\) into two terms for every transfer group and every \(t\le u\le v\le2\).

For lengths below \(1/16\) the first two groups of the argument of (R13) already give bounds independent of the Fourier profile. To spell this out, at lengths up to \(10^{10}\delta\), (R12) gives \(M\le10^{56}N_0\delta^3\) for the group. Estimate (A5) at \(u,\max(v,\delta)\), with \(v\ge\delta^2\), gives the squared bound \(10^{66}uvN_0\delta^2\). For each subsequent group up to length \(1/16\) with dyadic upper scale \(q\), \(M\le10^{46}N_0\delta^2 q\) by (R12). Take mesh \(a=10^{-10}q\) as in (R13). Use (G8) with the ordinary auxiliary matrices and \(K=1,s=0\) since \(a\ge\delta\), the representative distances are at least \(10^4a\) and at most \(.1\), and (A8) has no narrow cylinder contribution at the small windows. Now \(q U(a)\le q+10^{10}\), so (G6) suffices here.

For lengths \(l\ge1/16\), take the group \(|l-2|\le\delta\) with \(h=\delta\), then the dyadic groups \(h/2<|l-2|\le h\), with \(h\le2\) as in RECURSION.md §5.1. Use the ordinary auxiliary matrices with
\[
     x=x(h),\qquad a=\max(\delta,10^{-10}x),\qquad
               s=a^2\delta^2/h^2,\qquad K=10^{16}.                      \tag{G11}
\]
Estimate (R4) holds for this choice by RECURSION.md §4. Indeed when \(h=\delta\) this is (A8). Otherwise the proof there needs \(\delta\le a\le10^{-8}\), \(1/16-8a\ge10^4a\), the specific \(s=a^2\delta^2/h^2\), and the two numerical inequalities
\[
      (h/10+(1004a)^2)/(1+.79)<.06h,\qquad
               .12h+(2008a)^2/1.5<h/2
\]
for (R10). All hold since \(x^2\le h^2+h\le3h\) and \(a^2/h\le\max(\delta,3\cdot10^{-20})\). The same one-coordinate integral (R11) then applies. No truncation of an auxiliary perturbation is needed in this part.

For the power \(m_h\) in such a group, \(m_h U(x(h))\le D^2\) by monotonicity. Consequently
\[
   M\le10^{46} N_0\delta^2 m_h,\qquad
   m_h U(a)\le10^{10}D^2,\qquad
              m_h s/v\le \delta^2 D^2/t\le D .                          \tag{G12}
\]
For the last inequality use \(a^2/h^2\le U(x(h))\), since \(h\ge\delta\). Apply (G8) and (G6), obtaining for each group, including the shorter transfers above,
\[
 \begin{split}
  \langle\|U_1\|_2^2\rangle_0&\le10^{90} L u v N_0\delta^2 D,\\
  \langle\|Y_1\|_1\rangle_0&\le10^{110} L^9\sqrt{uv}\,N_0\delta^2 D .
 \end{split}
\]
The reversed order of window widths is allowed by adjoints.

Form \(J W J\) as in (R13), \(J=(|D_0|+t)^{-1/2}\). The multiplier cost on a pair of dyadic blocks is at most \(2/\sqrt{uv}\). Sum over at most \(8L (4L)^2\) terms. The integrated squared Hilbert-Schmidt bound for the first sum is at most \(10^{98} L^7 N_0\delta^2 D\), and the integrated trace norm bound for the second is at most \(10^{114} L^{12}N_0\delta^2 D\). Thus for \(m\) the number of singular values above \(10^{-10}\), the same elementary rank comparison gives
\[
                 \langle m\rangle_0\le10^{130} L^{12} N_0\delta^2 D .
\]
Set \(t=10^{150}L^{12}\delta^2 D\). If \(t\ge.001\), (G2) is trivial. Otherwise the proof of (R14) and the subsequent lower count, with no changes, give the following implication. If \((1-\delta)b/2>2\cdot10^9t\), then on further integrating in the reciprocal cell and averaging the grid offset we must have \(\langle m\rangle\ge10^{-10}t\). This contradicts the upper bound since the cell integral of \(N_0\) is at most 9. Hence (G2) follows.

## 5. Checks and limitations

**Numerical.** The script scripts/power_profile.py and its .out file test the clipping trace bound, the resolvent comparison and its derivative, inheritance of the profile, transfer grouping, the scale equations, geometry with a nonzero scalar diagonal and the exponent arithmetic. For 5 and 8 starting momenta, the integrated squared norm of the resolvent difference of the two fine systems divided by the trace cost in the one-dimensional shift test was below .59. The common estimates are also tested by scripts/recursive.py and scripts/joint_frames.py.

**Dependencies [proved as used].** This argument uses the precise estimates of RECURSION.md and its dependencies specified above. There are no new published inputs.

**Limit [heuristic].** Significant power at small nonzero lengths can make \(U\) large. If such power occurs together with substantial power near length 2, (G3) can return to the exponent \(5/3\). The argument does not exclude this situation for bounded periodic potentials.
