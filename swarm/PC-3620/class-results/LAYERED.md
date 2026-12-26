# An arbitrary layered component plus a three-dimensional perturbation

**Theorem 4 (proved).** Use the normalization, notation and spectral realizations of §§1–2 in `NOTES.md`. This result applies both to scalar and to Maxwell. For any unit direction \(e\) parallel to a nonzero reciprocal vector, write \(q=(\mathbf Q,q_z)\) in transverse and axial coordinates, \(Q=|\mathbf Q|\), \(p=|q|\), and define
\[
 \mathcal J_e(V,\delta)=
  \sum_{\substack{0<Q\le4\\ |q_z|\le4}}
     \frac{|v_q|^2}{p}\left(1+
         \frac1{\sqrt{Q^2|1-p^2/4|+\delta(Q+\delta)}}\right).
                                                               \tag{L1}
\]
The whole axial profile, including the mean, is omitted. At \(0<\delta\le1/2\), any relative gap width satisfies
\[
        w\le 10^{20}\,\delta^2\log^5(2/\delta)\,(1+\mathcal J_e(V,\delta)).
                                                               \tag{L2}
\]
The numerical constant is deliberately loose. This covers classes with no Fourier summability requirement and an unrestricted bounded background varying in one direction. For example, take any fixed \(0<c_0\le1\). Allow arbitrarily many additional modes, of arbitrary phases and with no independence assumptions, for which \(Q\ge c_0\) and \(|1-p^2/4|\ge c_0\) in the box of (L1). Then \(\mathcal J_e\le c_0^{-1}(1+c_0^{-3/2})\) by Parseval. Arbitrary modes outside the box are allowed. All amplitudes together must respect the original pointwise bounds.

**Proved, further example.** If the modes in the box have \(Q\ge c_0\) and their Fourier power in \(|1-p^2/4|\le h\) is bounded by \(C_0\sqrt h\) for \(\delta\le h\le1\), then \(\mathcal J_e\le c_0^{-1}+c_0^{-2}[1+C_0(1+\sqrt2\lceil\log_2(1/\delta)\rceil)]\). Indeed the second weight in parentheses costs at most \(1/(c_0\sqrt{\delta})\) on the central slice and at most \(1/(c_0\sqrt{2^j\delta})\) on the next dyadic slices \(2^j\delta<|1-p^2/4|\le\min(1,2^{j+1}\delta)\). The portion beyond 1 costs at most \(1/c_0\).

**Scope.** This is a joint estimate. A layered part can have order-one amplitude in the normalized profile and arbitrarily many slow harmonics. An additional part with transverse frequencies can also have order-one amplitude and can depend on all three coordinates. Theorem 4 does not cover arbitrary such additions uniformly. For example, mass concentrating on \(p=2\) can make (L1) grow. All proofs below are **proved** statements, with numerical tests listed separately at the end. The counting idea is from seed C Lemma 1 and Theorem A. The finite matrix comparison needed here is proved below, with no reliance on the seed bounds.

## L.1. Low-frequency reduction

We can assume
\[
    w>4096\delta^2,\qquad t=w/64,\qquad Y=\log(2/\delta).
\]
Otherwise (L2) holds. By \(w\le4\delta\) from (4) of the notes we then have \(\delta<1/1024\), \(64\delta^2<t<1/32\), \(Y>7\).

In a quasi-periodic cell use Fourier modes with momenta \(\xi=k+q=(\mathbf u,z)\), \(q\) running over the reciprocal lattice. Write \(u=|\mathbf u|\) for a length. For every finite sum of such modes the lower residual inequality (4) applies by cutoff. Let \(\Pi\) select the finite cylinder \(u\le2, |z|\le2\), and \(L\) be the free scalar or electric operator there and on its complement. Set
\[
   M_0=\Pi(L-1)\Pi,\qquad V_R=\Pi V\Pi,\qquad M=M_0-\delta V_R
\]
on the cylinder. For a vector \(a\) there, add the outside correction
\[
    a'=\delta (L-1)_{\rm out}^{-1}(I-\Pi)Va .
\]
Its norm is at most \(\delta\|a\|\), since on the complement the free eigenvalues of \(L-1\) are above 3, or \(-1\) for longitudinal Maxwell vectors. All norms here are on the cell with normalized measure, or the identical coefficient norms. The full residual is \(Ma-\delta Va'\). This argument works first with finite truncations of \(a'\) and then in the limit, as \(a'\) and \((L-1)a'\) both converge in cell norm under Fourier truncation. Since \(a'\perp a\), (4) gives
\[
      \|Ma\|\ge (w/4-\delta^2)\|a\|.                              \tag{L3}
\]

Write \(U\) for the axial Fourier part of \(V\), i.e. all terms with \(Q=0\). This is a bounded conditional average. In detail, the primitive reciprocal vector along \(e\) is \(b e\) for some \(b>0\). It extends to a basis of the reciprocal lattice, by integer row operations (the Euclidean algorithm on the coordinates, whose gcd is 1). In the corresponding three angular coordinates on the physical torus average over the other two. This gives \(U\) with \(\|U\|_\infty\le1\), and \(W=V-U\) has \(\|W\|_\infty\le2\). For multiplication matrices on the cylinder a subscript \(R\) indicates compression.

For a fixed transverse momentum the axial momenta form a string \(z\in(\kappa+b\mathbb Z)\cap[-2,2]\), with phase \(\kappa\) defined modulo \(b\). Let \(D\) be the diagonal matrix of these \(z\), and write \(U_R\) also for its block on a string. In the scalar case use just the single species
\[
       H_1=D^2-\delta U_R,\qquad
       A=H_1+u^2-1,\qquad J=I .
\]
Here and below \(A\) denotes the direct sum over strings and species. The matrices \(H_i\) depend on the string, independently of the continuous transverse variable \(\mathbf u\).

For Maxwell put \(e_t=\mathbf u/u\) and \(e_s\) a transverse unit vector perpendicular to \(e_t\), completing with \(e\). Use any fixed frame at \(u=0\). Use two species of scalar coefficients, with
\[
 J(y_1,y_2)=e_s y_1+e_t D y_2-e\,u y_2,\qquad
 G=(I-\delta U_R)^{-1/2},\qquad B=\operatorname{diag}(I,G),
\]
\[
 H_1=D^2-\delta U_R,\qquad
 H_2=I+G(D^2-I-\delta D U_R D)G,\qquad
 A_i=H_i+u^2-1 .
                                                               \tag{L4}
\]
In both cases set \(K_*=A-\delta J^*W_R J\). We claim
\[
   \|H_i-D^2\|\le16\delta,\qquad \sigma(K_*)\cap(-t,t)=\varnothing
                                                              \tag{L5}
\]
at every phase. In the scalar case this follows at once from (L3). In Maxwell \(\|G-I\|\le\delta\) by the scalar function on \([-1,1]\) at these \(\delta\). Using \(\|D^2-I\|\le3,\ \|D\|\le2\) gives the first inequality of (L5).

For the second, take \(S=(D^2+u^2-1)I_2\) and \(P_m\) the projection onto the \((e_t,e)\)-plane separately at each momentum. The free electric symbol is \(|\xi|^2I-\xi\xi^{\mathsf T}\), so
\[
  M_0 J=J S,\qquad JJ^*=I+M_0P_m,\qquad \|J\|\le\sqrt8.
\]
Let \(K=S-\delta J^*V_R J\). The axial part of \(J^*V_R J\) is \(\operatorname{diag}(U_R,D U_R D+u^2U_R)\). Thus
\[
    BKB=A-\delta BJ^*W_R JB,\qquad \|BKB-K_*\|\le 50\delta^2 .
\]
Indeed \(\|J^*W_R J\|\le16\), and replacing the two \(B\)'s costs at most \((2+\delta)\delta\) times this norm. If \(K_*\) has a unit eigenvector \(f\) with eigenvalue in \((-t,t)\), take \(y=Bf\). Then
\[
   \|Ky\|\le 2(t+50\delta^2)\|y\|,\qquad
   \|Sy\|\le [2(t+50\delta^2)+8\delta]\|y\|\le\tfrac14\|y\|
\]
since \(\|B^{-1}\|^2\le1+\delta\). This implies \(\|Jy\|^2\ge(3/4)\|y\|^2\) by \(J^*J=\operatorname{diag}(I,I+S_{22})\). Put \(a=Jy-\delta P_m V_R Jy\). Direct multiplication gives
\[
    \|a\|\ge\tfrac34\|y\|,\qquad
    Ma=JKy+\delta^2 V_R P_m V_R Jy.
\]
By (L3), \(w\le32t+1620\delta^2\), contradicting \(t=w/64,\ w>4096\delta^2\). This proves (L5).

## L.2. Counting on the cylinder

For finite Hermitian \(A,D_1\) write \(T=|A|+t\), \(X=T^{-1/2}D_1T^{-1/2}\). If \(A+D_1\) has no eigenvalues in \((-t,t)\), then
\[
           N_A(-t/3,t/3)\le8\|X\|_{\rm HS}^2.                    \tag{L6}
\]
Indeed congruence by \(T^{-1/2}\) preserves inertia, by the maximal dimension characterization of subspaces with a given strict sign. Compare the negative count of \(A+D_1-t\) and the nonpositive count of \(A+D_1+t\). Their difference is zero. Removing the part of \(X\) with modulus above \(1/2\) changes each count by at most its rank \(r\), by intersecting subspaces with its kernel. The remaining term is bounded between \(\pm I/2\). The first count before this rank error is at least the number of \(a\in\sigma(A)\) with \((a-t)/(|a|+t)<-1/2\), or \(a<t/3\). The second is at most the number with \((a+t)/(|a|+t)\le 1/2\), or \(a\le-t/3\). Thus \(N_A\le2r\) on the indicated interval and \(r\le4\|X\|_{\rm HS}^2\).

Integrate (L6) for \(D_1=-\delta J^*W_R J\) over a reciprocal cell, with ordinary Lebesgue measure. Here is the unfolding for the possibly skew lattice. The two nonaxial basis vectors project to a basis of a planar lattice. Use a fundamental parallelogram of that planar lattice and a vertical interval \([0,b)\) as the cell. Translates by the full reciprocal lattice tile because the axial coordinate is free modulo \(b\) once the transverse translate is specified. Summing over input strings moves the transverse integration to \(|\mathbf u|\le2\) and the axial integration remains one full phase \(0\le\kappa<b\), by periodicity under string relabelling. An output string with displacement \(\mathbf Q\) then has variable \(\mathbf u+\mathbf Q\) and phase \(\kappa+q_z\pmod b\), determined by \(\mathbf Q\), since all lifts differ by multiples of \(b e\). This uses no lattice-dependent normalization constant.

The integrated left side is at least \(2\pi t/3\). Just use species 1. By (L5) each string has at least as many eigenvalues \(E\le1/2\) as there are axial momenta \(|z|\le1/2\), by restricting its quadratic form to their span. Each such eigenvalue is at least \(-16\delta\) and contributes the area \(2\pi t/3\) of the annulus \(|u^2+E-1|<t/3\) inside the disk. The integral of the number of these axial momenta over \(\kappa\) is 1.

For the right side only pairs of strings with \(0<Q\le4\) enter. Fix a pair. In their standard momentum bases put
\[
       (W_{\mathbf Q})_{z',z}=v_{(\mathbf Q,z'-z)} .
\]
Use one input and one output species with axial eigenvalues \(E,F\) and orthonormal eigenvectors \(a_E,a'_F\), respectively, counting multiplicities. By the formula for \(J\) the corresponding squared matrix entry of \(J^*W_R J\) is at most
\[
     32\sum_{M}\big|\langle a'_F,M a_E\rangle\big|^2,\qquad
     M=(D')^i W_{\mathbf Q} D^j,\quad i,j\in\{0,1\}.             \tag{L7}
\]
There are at most two terms for each fixed pair of species. A transverse dot product multiplies the term involving zero or one axial momentum per side and has magnitude at most 1. The axial dot product, present only for two species-2 vectors, contributes a coefficient \(u|\mathbf u+\mathbf Q|\le4\) on the term without axial momenta. This proves (L7). Crucially the matrices \(M\) and the axial operators do not depend on \(\mathbf u\) in the unfolded integral. All expressions used for sums over eigenspaces are independent of basis choices. The finite matrices are measurable, for instance by spectral calculus on the finitely many pieces with fixed strings.

## L.3. Transverse integration, including tangencies

With \(x=1-E,y=1-F\), both of magnitude at most \(3.5\), put
\[
    \Phi(x,y)=Q^2(x+y)/2-Q^4/4-(x-y)^2/4,\quad R_t=t(Q^2+t).
\]
The integral of the two weights in (L6) satisfies
\[
 I=\int_{u,|\mathbf u+\mathbf Q|\le2}
 \frac{d^2\mathbf u}{(|u^2-x|+t)(||\mathbf u+\mathbf Q|^2-y|+t)}
   \le\frac{35000\,Y^3}{\sqrt{|\Phi(x,y)|+R_t}}.               \tag{L8}
\]
For the proof use \(a=u^2-x, d=|\mathbf u+\mathbf Q|^2-y\). With \(\mathbf Q\) horizontal the squared vertical coordinate times \(Q^2\) equals \(\Phi(x+a,y+d)\). There are two branches and the absolute Jacobian from \(\mathbf u\) is \(4\sqrt\Phi\). We can thus work on \(|a|,|d|\le8\) with density \(\tfrac12 g(a,d)\), where \(g=1/\sqrt{\Phi(x+a,y+d)}\) if the discriminant is positive, zero otherwise.

Let \(t\le L,H\le16\), \(\ell=\log(1+2048/t^2)\). Write \(B_{LH}\) for the integral of \(g\) on \(|a|\le L,|d|\le H\) divided by \(LH\). We show
\[
   B_{LH}\le\min\left(40/t,\ 12/(Q\sqrt t),\
                     60\ell/\sqrt{|\Phi(x,y)|}\right) .          \tag{L9}
\]
A bound with zero denominator is interpreted as infinite.

1. At fixed \(d\), if there is a positive region, \(4\Phi(x+a,y+d)=(a-\alpha)(\beta-a)\) for real roots \(\alpha<\beta\). Then
\[
   \frac1L\int_{-L}^L g(a,d)\,da
    \le\frac{20}{\sqrt{(L+|\alpha|)(L+|\beta|)}}
    \le\frac{20}{\sqrt{L^2+4|\Phi(x,y+d)|}} .
\]
If both roots have absolute value at most \(2L\), integrate the full arcsine density (integral \(2\pi\)) to get the first bound. For each farther root \(r\), the corresponding distance is at least \((L+|r|)/3\). If just one root is near, integrate its inverse square root on the allowed side over length at most \(2L\), getting at most \(2\sqrt{2L}\) before the factor from the other root and the numerator 2. These cases give the stated 20. The first estimate of (L9) follows.
2. At fixed \(a-d\), use \((a+d)/2\) as the other variable, with unit Jacobian. The discriminant is affine with slope \(Q^2\). The length in the second variable is at most \(2\min(L,H)\), hence the integral there is at most \(2\sqrt{2\min(L,H)}/Q\). The first variable ranges over length \(2(L+H)\). This gives the second estimate.
3. In the first bound after integration in \(a\), factor \(4|\Phi(x,y+d)|=|d-\gamma|\,|d-\gamma'|\) with possibly complex roots \(x-y+Q^2\pm 2Q\sqrt{x}\). Each distance is at most 56 on our interval. Put \(h=t^2/128\). Then
\[
 (h+|d-\gamma|)(h+|d-\gamma'|)\le L^2+4|\Phi(x,y+d)|.
\]
For either root one has
\[
    \frac1H\int_{-H}^H\frac{dd}{h+|d-\gamma|}
         \le \frac{6\ell}{H+|\gamma|}.
\]
Indeed for \(|\gamma|>2H\) use the distance estimate of part 1. Otherwise drop the imaginary part and centre the interval at the singularity for an upper bound of \(2\log(1+H/h)/H\). Apply Cauchy–Schwarz in \(d\) and use \(|\gamma\gamma'|=4|\Phi(x,y)|\). This proves the third estimate in (L9).

It follows that \(B_{LH}\le80\ell/\sqrt{|\Phi|+R_t}\), by squaring the three bounds after multiplying by their denominators and adding. Partition each of the two coordinates dyadically with outer radii \(t,2t,\ldots,2^{\lceil\log_2(8/t)\rceil}t\). Each reciprocal weight is at most 2 divided by its outer radius. Each coordinate has at most \(\ell\) pieces and \(\ell\le6Y\) (use \(t\ge64\delta^2\)). Including the density factor \(1/2\) gives \(I\le160\ell^3/\sqrt{|\Phi|+R_t}\), proving (L8).

## L.4. Joint spectral comparison for the two axial variables

This is the step allowing arbitrarily slow axial structure. Fix \(\mathbf Q\ne0\), the phases of an input and output string as in L.2, one species on each, and one of the matrices \(M\) from (L7). Regard \(M\) as a vector in the Hilbert space of rectangular matrices with Hilbert–Schmidt norm. Denote by \(X,Z\) the commuting Hermitian operators of right multiplication by the input axial Hamiltonian and left multiplication by the output one. Write \(X_0,Z_0\) for the free versions (diagonal squared momenta), and set
\[
  \Delta=X-Z,\qquad
  \Psi=\Phi(1-X,1-Z)
     =Q^2(1-(X+Z)/2)-Q^4/4-\Delta^2/4 .
\]
Use subscripts 0 for the same expressions with free operators. The bounds (L5) hold also for \(X-X_0,Z-Z_0\). No commutation of perturbed with free operators is used.

For \(s\ge s_0=\delta(Q+\delta)\), let \(P_s=\mathbf1_{|\Psi|\le s}\), \(h=(Q^2+s)^{1/2}\). We claim the quadratic form estimate
\[
        P_s\le 3.2\cdot10^5\,\frac{s}{s+|\Psi_0|}.                  \tag{L10}
\]
First \(\|\Delta P_s\|\le3h\), by the formula for \(\Psi\) and \(X,Z\ge-16\delta\). Put \(F=h(h^2+\Delta_0^2)^{-1/2}\). Thus \(\|F\|\le1,\ \|F\Delta_0\|\le h\). Use
\[
   \Delta_0^2-\Delta^2=\Delta_0(\Delta_0-\Delta)+(\Delta_0-\Delta)\Delta .
\]
It follows that
\[
    \|F\Psi_0P_s\|\le s+16\delta Q^2+32\delta h\le129s
\]
since \(Q\le4\), \(\delta Q\le s\), \(\delta\sqrt s\le s\). For \(G=s^2+F^2\Psi_0^2\), this gives \(\|G^{1/2}P_s\|^2\le (1+129^2)s^2\). Factoring \(P_s=P_s G^{1/2}G^{-1/2}\) proves \(P_s\le(1+129^2)s^2G^{-1}\). In the free diagonal basis, \(\Delta_0^2\le4Q^2+4|\Psi_0|\), so \(F^{-2}\le5+4|\Psi_0|/s\). For \(v=|\Psi_0|/s\) we have \(s^2G^{-1}\le\min(1,(5+4v)/v^2)\le18/(1+v)\), by splitting at 1. This proves (L10).

Integrate \(\|P_s M\|_{\rm HS}^2\) in \(\kappa\in[0,b)\). In the free basis the squared entries of \(M\) are at most \(16|v_q|^2\). A fixed \(q_z\) connects \(z\) to \(z+q_z\), with both in \([-2,2]\). The sum on \(z\) unfolds in \(\kappa\) to an ordinary integral in \(z\), and
\[
    \Psi_0=Q^2(1-p^2/4)-p^2(z+q_z/2)^2 .
\]
Put \(a_q=Q^2(1-p^2/4)\). The change \(v=p(z+q_z/2)\) has \(|v|\le12\). We use
\[
     \int_{-12}^{12}\frac{s\,dv}{s+|a_q-v^2|}
        \le \frac{32Y s}{\sqrt{s+|a_q|}} .                       \tag{L11}
\]
For \(a_q\le0\) the whole-line integral equals \(\pi s/\sqrt{s+|a_q|}\). For \(0<a_q\le s\), split at \(|v|=\sqrt{2s}\), using \(2s/v^2\) outside and 1 inside, obtaining at most \(4\sqrt{2s}\). For \(a_q>s\), on the positive half use \(|a_q-v^2|\ge\sqrt{a_q}|v-\sqrt{a_q}|\), with \(\sqrt{a_q}\le4\). This gives at most \(4s\log(1+48/s)/\sqrt{a_q}\) on both halves. Now \(s\ge\delta^2\), which proves (L11). Hence
\[
  \int_0^b\|P_s M\|_{\rm HS}^2\,d\kappa
   \le 1.7\cdot10^8 Y
     \sum_{q\mapsto\mathbf Q}\frac{|v_q|^2}{p}\frac{s}{\sqrt{s+|a_q|}} .
                                                               \tag{L12}
\]
The sum here and below uses only lifts with \(|q_z|\le4\).

On \(|\Psi|\le s_0\) the factor \((|\Psi|+R_t)^{-1/2}\) costs at most \(1/s_0\) since \(t>64\delta^2\). On \(s/2<|\Psi|\le s\) it costs at most \(\sqrt{2/s}\). Use (L12) at \(s_0\) and at \(s=2^j s_0\), \(j\ge1\), up to the first such value at least 256. There are at most \(5Y\) levels because \(s_0\ge\delta^2\), and \(\|\Psi\|<256\) by the bounds on \(Q,X,Z\). We obtain
\[
 \int_0^b\langle M,(|\Psi|+R_t)^{-1/2}M\rangle_{\rm HS}\,d\kappa
 \le 1.4\cdot10^9 Y^2
   \sum_{q\mapsto\mathbf Q}\frac{|v_q|^2}{p}
          \left(1+\frac1{\sqrt{s_0+|a_q|}}\right).                 \tag{L13}
\]

## L.5. Conclusion and tests

**Proved.** In the joint eigenbasis of \(X,Z\), the left side of (L13) integrates precisely the sum of squared matrix entries divided by \(\sqrt{|\Phi(1-E,1-F)|+R_t}\). Use (L8) and (L7) in the integrated (L6). There are at most four ordered pairs of species and at most two terms per pair in (L7). Summing all displacements gives
\[
   \frac{2\pi t}{3}
      \le 8\delta^2\cdot 256\cdot 35000 Y^3\cdot
                1.4\cdot10^9 Y^2\,\mathcal J_e(V,\delta).
\]
Substituting \(w=64t\) and allowing the elementary case of L.1 proves (L2).

**Numerical.** `scripts/layer_matrix.py` checks the cylindrical reduction, both symbols, the electric trial identity and outside correction in finite Fourier models on 24 fibres of a skew lattice. The largest electric lift identity error was below \(1.1\cdot10^{-16}\). The same script tests (L6) on 1500 Hermitian pairs including 370 in which the count shrinks, and the noncommuting estimates through (L10) on pairs of finite matrices. `scripts/layer_geometry.py` checks (L8)–(L9), (L11), the free discriminant identity and the constants. These include exact transverse tangency, nearly coincident circles, and a transverse radius of zero. The largest ratio to the affine slicing bound in (L9) was below 0.45. Outputs have the matching stems under `output/`.

**Limitations.** The spectral comparison (L10) is applied at an axial broadening \(\delta(Q+\delta)\), compared with the transverse regularization \(t(Q^2+t)\). When the free discriminant has a double root the measure of a sublevel interval is of square-root order. This is the source of the factor involving \(|1-p^2/4|\). An estimate on the spectral mass of actual resonant pairs at a finer scale, or a different way of counting them, would be needed to use this proof uniformly on such data.
