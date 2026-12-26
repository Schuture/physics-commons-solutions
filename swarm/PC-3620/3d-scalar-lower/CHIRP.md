# No gaps at the quadratic period scale for finitely many smooth chirps

**Summary [proved].** In the additive construction, suppose two of the three axes use a bounded number of smooth chirps, with uniform bounds on the scaled phase derivatives and on the envelopes as specified below. The other axis may use an arbitrary bounded periodic profile. If the periods of the two controlled axes are at most \(K\delta^{-2}\) in wavelengths for fixed \(K\), this class cannot produce **any** gap at sufficiently small contrast. The proof works locally in energy. Away from finitely many resonances the line transfer approaches a rotation, while on a shrinking neighborhood of each resonance its norm stays bounded. A variation of the energy of order inverse period then inserts rotations between bounded matrices. The total angular velocities along the two axes can be made incommensurable. A winding argument puts both lines inside their allowed bands at once. The threshold in this obstruction is qualitative.

## 1. Class and statement [proved]

Use orthogonal coordinates and take
\[
  \rho=1+\delta(v_1(x_1)+v_2(x_2)+v_3(x_3)),\qquad
                 \left|\sum v_i\right|\le1.
\]
Assume real periodic profiles each bounded in absolute value by a fixed \(H\ge1\). On axes \(j=1,2\), write \(P=P_j>0\) for a period. On \(0\le s\le1\) use a fixed finite partition into subintervals, and on each piece take
\[
              v_j(Ps)=\sum_{l=1}^m c_l(s)e^{\mathrm i P\varphi_l(s)}.     \tag{Y1}
\]
Include conjugate terms in this notation. Allow a nonoscillatory term (phase zero). The envelopes may be complex, with \(\|c_l\|_{C^1}\le H\). The phases are real with \(\|\varphi_l'\|_{C^2}\le H\). The bounds hold up to the ends of each piece, and jumps at the joins or on periodization are allowed. The number \(m\) is bounded by a fixed integer. The functions and periods may depend on \(\delta\). There is no condition on the derivative being monotone or avoiding zero.

Fix \(0<\lambda_1<\lambda_2<\infty\) and \(K<\infty\). For **every** such class, there exists \(\delta_*>0\), depending only on these parameters and the fixed bounds and partitions, such that
\[
  P_1,P_2\le K\delta^{-2},\qquad 0<\delta<\delta_*
        \quad\Longrightarrow\quad
  [\lambda_1,\lambda_2]\subset\sigma(-\Delta,\rho).                     \tag{Y2}
\]
In particular normalize a putative gap midpoint to 1 by taking the new coordinates to be \(\sqrt{\lambda_{\rm mid}}\) times the old ones. Impose (Y1) in these coordinates. Then the periods in (Y2) divided by \(2\pi\) are the periods in the question's units. This gives the claimed gap obstruction with any fixed multiplier in those units.

We prove (Y2) by contradiction along a sequence \(\delta\to0\) and missing \(\lambda\in[\lambda_1,\lambda_2]\). Pass to a subsequence with \(\lambda\to\lambda_0>0\). At this \(\lambda\) put
\[
          H_j=-\partial^2-\lambda\delta v_j,\qquad j=1,2,3.
\]
If three spectral points of these operators sum to \(\lambda\), then \(\lambda\) belongs to the pencil spectrum. Indeed take products of unit approximate eigenvectors. Their residuals for \(-\Delta-\lambda\rho\) tend to zero, hence so do those for the self-adjoint pencil representative after multiplying the vectors by \(\sqrt\rho\) and normalizing. The domain of the representative consists of vectors \(f\) with \(\rho^{-1/2}f\in H^2\), by the bounded invertible factor argument in NOTES.md. This applies also to measurable profiles. For each line the spectrum has distance at most \(\lambda\delta H\) from each nonnegative number, by the free approximate eigenvector test. Choose in particular \(E_3\in\sigma(H_3)\) tending to 0.

For a real periodic line potential, a one-period transfer of determinant 1 and trace in \((-2,2)\) ensures membership of the energy in the spectrum. A unit-modulus eigenvalue gives a nonzero solution multiplied by that eigenvalue every period, with bounded function and derivative. Multiplying by a smooth expanding cutoff gives unit approximate eigenvectors after normalization. Indeed the squared norm before normalization grows at least linearly in the length of a plateau, by periodicity of the modulus, and the commutator with the cutoff has norm tending to zero. The determinant is 1 by the Wronskian.

If either controlled period has a bounded subsequence, pass further so it tends to \(p\ge0\). For \(p>0\) take a closed interval of positive length in \((0,\lambda_0/2)\) where \(|2\cos(p\sqrt E)|<2\). Uniform convergence of the transfer to the free one there follows from the integral equation and the potential bound. For \(p=0\) take any such interval within \((0,\lambda_0/2)\), using instead the expansion
\[
       \operatorname{tr}M(E)=2-P\int_0^P (E+\lambda\delta v_j(x))dx
                                 +O(P^4).
\]
This follows by iterating the first-order system for \((u,u')\) with coefficient matrix having off-diagonal entries \(1,-(E+\lambda\delta v_j)\) and zero diagonal. Odd products have zero trace, the second integral gives the stated term, and the terms of order \(l\) are bounded by \(2(CP)^l/l!\). Thus the line spectrum contains this whole fixed interval in either case. Choose the other controlled spectral point within \(\lambda\delta H\) of \(\lambda-E_3\) minus its center, obtaining the desired sum. Henceforth both periods tend to infinity.

## 2. Transfer on the long axes [proved]

Consider one controlled axis. We suppress the sequence index. Write the potential in \(H_j\) on a piece as \(P^{-1/2} W(s)\), with
\[
      W(s)=\sum_l a_l(s)e^{\mathrm iP\varphi_l(s)},\qquad
           a_l=-\lambda\delta\sqrt P\,c_l .
\]
The \(C^1\) norms of the \(a_l\) are uniformly bounded because of the period hypothesis. If necessary symmetrize the representation by averaging with its conjugate and include zero coefficients. Passing to a subsequence, the phase derivatives converge in \(C^1\) on each piece to functions \(f_l\). For this compactness, extract convergence on a countable dense set for the first two derivatives, use the uniform Lipschitz bounds to obtain uniform convergence, and integrate to identify the derivative of the limit.

For almost every \(k_0>0\), all equations
\[
                   f_l(s)=2k_0,\qquad f_l(s)+f_m(s)=2k_0                \tag{Y3}
\]
on each piece have only simple roots, none at its ends. Indeed for a \(C^1\) function the image of the set of vanishing derivative has length zero. Subdivide into equal intervals. On those meeting this set, the derivative is bounded by its modulus of continuity at the mesh size, so the sum of the lengths of their images tends to zero. Exclude also the finitely many endpoint values. The remaining roots are finite in number by compactness and simplicity.

Fix such \(k_0\), and allow **any** sequence \(k\to k_0\). Let \(0=s_0<\cdots<s_b=1\) be the distinct roots in (Y3) and the piece boundaries together. For the line energy \(k^2+t/P\), use as coordinates on the solution
\[
        u=b_++b_-,\qquad u'=\mathrm i k(b_+-b_-)
\]
with physical derivative \(u'\), using the same \(k\) for all \(t\). Let \(F_t(v,u_0)\) be the transfer in this basis from scaled point \(u_0\) to \(v\), and put
\[
        R(\theta)=\operatorname{diag}(e^{\mathrm i\theta},e^{-\mathrm i\theta}),
        \quad S=\operatorname{diag}(1,-1),\quad
        J=\begin{pmatrix}1&1\\-1&-1\end{pmatrix}.
\]
The transfers are of the form
\[
       \mathcal G=\left\{\begin{pmatrix}a&b\\\bar b&\bar a\end{pmatrix}:
                                |a|^2-|b|^2=1\right\}                   \tag{Y4}
\]
by the real equation and determinant. This is a group under multiplication. We will show that the \(F_0\) are bounded uniformly on all subintervals and, for \([u_0,v]=[s_{r-1},s_r]\) and its midpoint \(c\),
\[
 F_t(v,u_0)=F_0(v,c)\,
    R\left(\frac{(v-u_0)t}{2 k_0}\right) F_0(c,u_0)+o(1)                 \tag{Y5}
\]
uniformly on bounded \(t\) intervals. The fixed matrices flanking the rotation may depend on the sequence index, but both stay bounded. The proof allows that several roots of different equations in (Y3) coincide.

### 2.1 Away from a shrinking neighborhood

The equation in the above coordinates in scaled time is
\[
          b'=\left(\mathrm i P k S-\frac{\mathrm i\sqrt P}{2k} W J
                             +\frac{\mathrm i t}{2k}J\right)b.
\]
Here and in this section primes on systems or coefficients denote \(s\) derivatives. Take \(t=0\), \(w=R(-Pks)b\). Then
\[
             w'=\sqrt P(D+O)w,
\quad D=-\frac{\mathrm iW}{2k}S,\quad
        O_{12}=-\frac{\mathrm i W}{2k}e^{-2\mathrm i Pks},\quad
             O_{21}=\overline{O_{12}},\quad O_{11}=O_{22}=0.
\]
The diagonal \(D\) is skew-Hermitian and \(O\) is off-diagonal Hermitian, both uniformly bounded.

On each piece take the actual roots of (Y3) with \(f_l, k_0\) replaced by \(\varphi_l',k\). Each simple limiting root has a unique nearby root by \(C^1\) convergence and the lower bound on the slope. Outside fixed small neighborhoods all denominators stay separated from zero. Thus the number is bounded and, writing \(r(s)\) for the distance to the nearest actual root capped at 1 (or 1 if there are none), all denominators \(\varphi_l'-2k\) and \(\varphi_l'+\varphi_m'-2k\) have magnitude at least \(c_* r(s)\) for a sequence-independent \(c_*>0\). The distance is used only for estimates.

On \(r\ge P^{-1/2}\) perform two off-diagonal corrections together. Define \(X_1\) Hermitian off-diagonal by replacing each term \(d_l e^{\mathrm i P\psi_l}\) of \(O_{12}\), with \(d_l=-\mathrm i a_l/(2k),\ \psi_l=\varphi_l-2ks\), by
\[
             \frac{d_l}{\mathrm i\sqrt P\,\psi_l'}e^{\mathrm iP\psi_l}.
\]
Thus
\[
       \|X_1\|\le C/(\sqrt P r),\qquad
       X_1'=\sqrt P O+O_{\rm err}(1/(\sqrt P r^2)).
\]
Here \(O_{\rm err}(u)\) denotes a matrix of norm at most \(Cu\), with constants uniform along the sequence on each piece. The matrix \(\sqrt P[D,X_1]\) is also Hermitian off-diagonal. Its upper entry is a finite sum of terms \(d_{lm}e^{\mathrm iP(\varphi_l+\varphi_m-2ks)}\) with \(|d_{lm}|\le C/r\), \(|d_{lm}'|\le C/r^2\). Define \(X_2\) by dividing each such upper-entry term by \(\mathrm i P(\varphi_l'+\varphi_m'-2k)\), completing by conjugation. Then
\[
   \|X_2\|\le C/(P r^2),\qquad
     X_2'=\sqrt P[D,X_1]+O_{\rm err}(1/(P r^3)).
\]
All the bounds follow by differentiating once and using the denominator estimates.

Set \(X=X_1+X_2\), \(w=e^X y\). We have \(\|X\|\le C/(\sqrt P r)\le C\) and \(\|X'\|\le C\sqrt P\). The new equation is
\[
       y'=\left(\sqrt P D+\tfrac12\sqrt P[O,X_1]
                    +O_{\rm err}(1/(\sqrt P r^2))\right)y.              \tag{Y6}
\]
Indeed put \(A=\sqrt P(D+O)\). Expanding \(e^{-X}Ae^X\) to \(A+[A,X]\) costs at most \(C\|A\|\|X\|^2\). The differentiated exponential \(e^{-X}(e^X)'=\int_0^1e^{-uX}X'e^{uX}du\) equals \(X'+[X',X]/2\) up to \(C\|X'\|\|X\|^2\). Both facts follow by the convergent matrix series. Subtract to get (Y6), since \(1/(P r^3)\le1/(\sqrt P r^2)\) and the terms involving \(\sqrt P[D,X_1]\) cancel. The retained commutator is diagonal, traceless and skew-Hermitian since both entries in it are off-diagonal Hermitian.

The integral of \(1/(\sqrt P r^2)\) on the indicated region is uniformly bounded, using a constant plus the sum of the inverse squared distances from finitely many roots and integrating from \(P^{-1/2}\). The diagonal terms in (Y6) give rotations, so both the forward and backward transfers of \(y\) are bounded by the exponential of the integral of the error norm. This follows by differentiating squared lengths or iterating the integral equation in rotating coordinates. The matrices \(e^{\pm X}\) are bounded too. On the omitted region the length is \(O(P^{-1/2})\) and the original equation for \(w\) has generator of norm \(O(\sqrt P)\), again giving a bounded transfer. There are a bounded number of components on both regions, uniformly even when neighborhoods overlap. This proves the uniform bound for \(F_0\) and its inverses.

On any compact interval inside one \((s_{r-1},s_r)\) the error integral and \(X\) tend uniformly to zero. Thus for subintervals starting at any fixed \(u_0\) therein,
\[
    F_0(z,u_0)=R(Pk(z-u_0)+\gamma(z))+o(1),
                             \qquad |\gamma'|\le C\sqrt P .              \tag{Y7}
\]
The rotation correction is the integral of the diagonal part of (Y6), with angles read from its upper entry. All the approximations here are uniform also in the other endpoint \(z\).

### 2.2 Varying the energy

Set \(G_t(z)=F_0(z,u_0)^{-1}F_t(z,u_0)\). Its initial value is the identity and
\[
         G_t'=\frac{\mathrm i t}{2k}F_0(z,u_0)^{-1}J F_0(z,u_0)G_t.
\]
By the uniform bound already proved, over any interval of length \(l\) we have \(\|F_t-F_0\|\le C_T l\) for \(|t|\le T\), and \(F_t\) and \(G_t,G_t'\) are bounded there by a constant depending on \(T\). On an interior compact interval, by (Y7) the coefficient after removing \(\mathrm i t/(2k)\) is \(S\) plus a matrix whose primitive from the left has norm \(o(1)\) uniformly. For the off-diagonal terms integrate \(e^{\pm2\mathrm iPk(z-u_0)}\) once by parts. The remaining factor has norm one and derivative \(O(\sqrt P)\). This gives \(O(P^{-1/2})\) in addition to the uniform \(o(1)\) in (Y7). Integrating the error against \(G_t\) by parts now gives \(o(1)\) in its integral equation. Iterating the constant coefficient equation gives
\[
  F_t(z,u_0)=F_0(z,u_0)R\left(\frac{(z-u_0)t}{2k_0}\right)+o(1)
           =R\left(\frac{(z-u_0)t}{2k_0}\right) F_0(z,u_0)+o(1),
\]
the second order of factors following by (Y7).

For a whole segment \([s_{r-1},s_r]\), remove length \(\epsilon\) from either end. On the remaining two halves move the rotations towards their common midpoint by the last calculation. Replace the transfers on the omitted pieces by their values at zero shift, with errors \(\le C_T\epsilon\) by the first bound in this subsection. Restore the omitted length in the middle angle at cost \(O_T(\epsilon)\). All matrix factors are uniformly bounded, also as \(\epsilon\) decreases. First take the limsup along the sequence for fixed \(\epsilon\), then let \(\epsilon\downarrow0\). This proves (Y5).

## 3. Winding with a fixed sum of energies [proved]

Extract a further subsequence so \(P_2/P_1\to c\in[0,\infty]\), and interchange axes if necessary so that \(c\ge1\). First suppose \(c<\infty\). Choose \(E_1^0,E_2^0>0\) summing to \(\lambda_0\) such that \(k_j^0=\sqrt{E_j^0}\) are good as in (Y3), and
\[
                         c k_1^0/k_2^0\notin\mathbb Q .                 \tag{Y8}
\]
There is a choice with both energies in \([\lambda_0/4,3\lambda_0/4]\). The first exclusions are null sets also in energy by squaring on a bounded interval, and the last excludes only countably many points by strict monotonicity. Choose positive \(k_j\to k_j^0\) with \(k_1^2+k_2^2=\lambda-E_3\), for example by keeping the first energy fixed.

Apply (Y5) on both lines. Pass to a subsequence so all the bounded flanking matrices there converge to matrices in \(\mathcal G\). Consider the pair of energies
\[
                    k_1^2+t/P_1,\qquad k_2^2-t/P_1 .
\]
For each fixed real \(t\), the two full transfers converge to products of fixed matrices in \(\mathcal G\) and rotations. In the first product the rotations have angles \(t\beta_{1r}\), and in the second they have angles \(t\beta_{2r}\), where
\[
         \beta_{1r}=\frac{l_{1r}}{2 k_1^0},\qquad
         \beta_{2r}=-\frac{c l_{2r}}{2 k_2^0}.
\]
Here \(l_{jr}\) are the lengths of the scaled segments in (Y5), so \(\sum_r l_{jr}=1\) for each axis. In particular the two sums of the \(\beta\)'s are rationally independent by (Y8). No rational independence of individual segment lengths is required.

### 3.1 Simultaneous elliptic transfers

We give the argument for arbitrary two products of this kind with rationally independent sums. Choose a basis of the rational span of the finitely many \(\beta_{jr}\), dividing its members by a common positive integer to clear all coefficient denominators. Thus
\[
       \beta_{jr}=m_{jr}\cdot\xi,\quad m_{jr}\in\mathbb Z^q,
       \qquad 0\ne h\in\mathbb Z^q\ \Longrightarrow\ h\cdot\xi\ne0 .
\]
The line \(t\xi\) modulo \(2\pi\) is dense on the \(q\)-torus. Indeed each nonconstant character on the torus has time average zero there by direct integration. A nonnegative smooth periodic function supported in any given open set with strictly positive integral has absolutely convergent Fourier series by repeated integration by parts. Its time average equals its positive space average, proving the assertion.

Replace the angles by \(m_{jr}\cdot x\), \(x\in\mathbb R^q\). In each product the upper left entry is nonzero by (Y4), and has a continuous argument of the form
\[
           F_j(x)=M_j\cdot x+g_j(x),\qquad M_j=\sum_r m_{jr},
\]
where \(g_j\) is smooth and \(2\pi\)-periodic in every coordinate. To check this, multiplying matrices with upper rows \((a,b),(a',b')\) gives upper left entry \(aa'(1+b\overline{b'}/(aa'))\). The factor in parentheses lies in the open right half-plane, with a smooth single-valued argument. Start with arbitrary fixed arguments for the constant matrices and the given linear arguments for rotations. Induction proves the formula.

The integer rows \(M_1,M_2\) have rank two since their scalar products with \(\xi\) are rationally independent. Keep two coordinates with invertible integer minor \(A\), and set the rest to zero. The resulting map \(F(x)=Ax+g(x)\) takes some point modulo \(2\pi\) into the open set where both trace magnitudes are less than 2. In detail, the two upper entries have a common finite bound \(C\) in magnitude on the full torus. Choose a nonnegative smooth periodic test \(f\) with positive integral supported near \((\pi/2,\pi/2)\) where \(|\cos y_j|<1/(2C)\). For \(F_u=Ax+u g(x)\) one has
\[
    \int_{[0,2\pi]^2} f(F_u)\det D F_u\,dx
                          =\det A\int_{[0,2\pi]^2} f(y)\,dy.            \tag{Y9}
\]
At \(u=0\) this follows by Fourier expansion, since \(A^t h\ne0\) for every nonzero integer vector. The derivative of the integrand in \(u\) is the divergence in \(x\) of
\[
 \left(f(F_u)\det(g,\partial_2 F_u),\quad
          f(F_u)\det(\partial_1 F_u,g)\right).
\]
This follows by the product rule and cancellation of the mixed derivatives. The vector field is periodic because \(A\) is integer, so its divergence integrates to zero. This proves (Y9).

The right side is nonzero. Hence at some point both products have traces \(2\operatorname{Re} a_j\) with magnitude less than 1, and by continuity this holds in an open subset of the full torus. Density gives a **fixed finite** real \(t\) with the same strict bounds for the limiting products. For all sufficiently large sequence indices both actual transfers at the shifted energies have trace magnitude below 2. Their two energies still sum to \(\lambda-E_3\). This gives the contradiction of §1.

### 3.2 Unequal scales

If \(P_2/P_1\to\infty\), choose the two good limiting energies and \(k_j\) as above, omitting (Y8). First use (Y5) on the first axis and take a subsequential limit of its flanking matrices. Its upper-left argument along the parameter \(t\) is \(t/(2k_1^0)\) plus a bounded continuous function, by the multiplication argument of §3.1. Thus for some finite \(t\) the limiting trace vanishes. Take the first energy to be \(k_1^2+t/P_1\), and use \(k_2^2-t/P_1\) as the new reference energy on the second axis. It tends to \(E_2^0>0\). Apply (Y5) there and extract a further subsequence, finding a shift \(t'/P_2\) with limiting trace zero on that axis. Compensate with \(-t'/P_2\) on the first. The first parameter changes by \(-t'P_1/P_2=o(1)\), so (Y5), uniform for bounded parameters, still gives limiting trace zero. Again the two energies are in the line spectra and the sum is unchanged. This proves (Y2).

## 4. Checks, assumptions and limits

**Numerical.** scripts/chirp.py and scripts/chirp.out test the gauge and transformed generator in (Y6) by differentiating small matrix exponentials. They check the group invariant and (Y5) for a chirp of increasing instantaneous frequency plus a constant component, with \(P=128,512,2048,8192\). The norm error of the product of the limiting-form factors versus the transfer with changed energy decreased from about .0702 to .0129. Exact propagation for piecewise constant samples is used as quadrature for the smooth transfer. In a separate test at \(P=1026\), one of three traces had magnitude above 2 at the initial energy split. A change by \((.13,-1.5,1.37)/P\) put all three magnitudes below 1.87. The script also tests a coupled two-axis rotation family, the winding integral in an analogous three-coordinate example, and the small-period expansion. These numerical cases do not certify absence of gaps. The certificate is the analytic argument in §§1–3.

**Dependencies [proved as used].** The basic spectral facts are those of NOTES.md §7. The transfer estimates, density and winding calculations needed here are proved above. No general scattering or topological degree theorem is invoked.

**Scope [proved].** The result includes real finite sums of cosine gratings with fixed smooth scaled envelopes and piecewise polynomial phases of fixed degree and bounded scaled derivatives. It allows the slower profile and the oscillatory ones to coexist. The phase constants need no bounds. The result applies to periods at or below the scale in (Y2) and has no conclusion when the numbers of chirps or the scaled regularity bounds diverge. It therefore leaves open the quadratic lower bound for general additive media and for general scalar media.

**Failed route [heuristic].** Matching reflection locations to an energy grid can align some relative phases. It leaves the sum of the rotation lengths equal to the whole period on each axis. The argument above uses that surviving winding even in the presence of exact dependencies among the relative phases.

## 5. Discontinuous waveforms and varying duty cycle [proved]

The obstruction (Y2) also holds if on any piece of either controlled axis we replace (Y1) by
\[
        v_j(Ps)=A(s,P\varphi(s)),\qquad
          0<c_0\le |\varphi'(s)|,\qquad \|\varphi'\|_{C^2}\le H,         \tag{Y10}
\]
where \(A\) is \(2\pi\)-periodic in the second argument. Here \(c_0>0\) is fixed. Allow a sum of a fixed bounded number of terms of either type
\[
      a(s) F(\theta),\qquad
      a(s)\mathbf 1_{\{\alpha(s)<\theta\bmod 2\pi<\beta(s)\}},
          \qquad 0\le\alpha\le\beta\le2\pi ,
\]
with uniformly bounded \(C^1\) norms of \(a,\alpha,\beta\) and an **arbitrary** uniformly bounded measurable periodic function \(F\). Terms on a given piece use the same fast phase in (Y10). The profiles can again vary along the sequence. This includes binary gratings with varying duty cycle. The lower bound on \(|\varphi'|\) is only needed for this extension.

First work with smooth dependence on \(\theta\) and continuously differentiable dependence on \(s\) with
\[
      \sup_s\left(\|A(s,\cdot)\|_\infty+
                            \|\partial_s A(s,\cdot)\|_{L^1(0,2\pi)}\right)\le C.
                                                                         \tag{Y11}
\]
We prove the transfer bounds independently of the other norms. Write \(p=\varphi'\), extract a \(C^1\) limit \(p_0\), and use as limiting resonances all solutions
\[
                     m p_0(s)=2k_0,\qquad m\in\mathbb Z .
\]
Only boundedly many \(m\) are relevant since \(|p_0|\ge c_0\) and the energies are bounded. The same exclusion of a null set of \(k_0\) as at (Y3) gives simple roots in the interiors. With \(r\) defined using the actual equations \(mp=2k\), we have
\[
                         |1-e^{4\pi\mathrm i k/p}|\ge c_* r .
\]
Indeed the distance of \(2k/p\) to an integer is bounded below by a constant times \(r\) by the same derivative and compactness argument.

Use the periodic inverse \(U=\mathcal T f\) of \(p\partial_\theta-2\mathrm i k\) on the fast variable. Direct integration gives, with \(z=e^{4\pi\mathrm i k/p}\),
\[
    U(s,\theta)=\frac{e^{2\mathrm i k\theta/p}}p
       \left(\int_0^\theta e^{-2\mathrm i k v/p} f(s,v)\,dv
              +\frac{z}{1-z}\int_0^{2\pi}e^{-2\mathrm i k v/p} f(s,v)\,dv\right).
\]
For fixed \(s\) outside the core regions, differentiating this formula yields
\[
          \|U\|_\infty\le C\|f\|_1/r,\qquad
          \|\partial_s U\|_\infty
             \le C(\|f\|_1/r^2+\|\partial_s f\|_1/r).
\]
Only the partial derivative at fixed fast variable enters here. Set
\[
       d=-\frac{\mathrm i}{2k}(-\lambda\delta\sqrt P) A,
              \qquad U_1=\mathcal T d,\qquad U_2=\mathcal T(2d U_1).
\]
Thus \(\|U_l\|_\infty\le C/r^l\) and \(\|\partial_s U_l\|_\infty\le C/r^{l+1}\) for \(l=1,2\) by (Y11). Define \(X_l\) in §2.1 with upper entry
\[
              P^{-l/2}e^{-2\mathrm iP k s} U_l(s,P\varphi(s))
\]
and complete as Hermitian off-diagonal matrices. By the chain rule and the equations inverted by \(\mathcal T\), we get exactly the bounds there on \(X_1'-\sqrt P O\) and \(X_2'-\sqrt P[D,X_1]\). In fact the upper entry of the latter commutator before multiplication by \(\sqrt P\) is twice the first diagonal entry of \(D\) times the upper entry of \(X_1\). This gives (Y6), the uniform transfer bound and (Y5), with constants depending only on (Y11), the fixed bounds and the chosen good limiting energies. The proof of §3 applies unchanged.

Finally smooth the prescribed waveforms by convolution in the periodic variable with a nonnegative smooth kernel of integral one supported within distance \(\epsilon\) from 0. These approximants obey (Y11) uniformly. In the varying interval case the partial derivative with respect to \(s\) of the smoothed indicator equals the sum of two translated kernels times the signed endpoint derivatives. Their absolute integrals are bounded by \(|\alpha'|+|\beta'|\). For each sufficiently large **fixed** \(P\), the approximants evaluated along the fast phase converge in \(L^1(ds)\) to the intended coefficient. For \(F\) this follows from ordinary \(L^1\) convolution convergence and change of variables by the strictly monotone phase. For the moving indicator, both differences \(P\varphi-\alpha\) and \(P\varphi-\beta\) have strictly signed derivative of magnitude at least \(Pc_0/2\). Thus endpoint hits modulo \(2\pi\) form a finite set, and bounded convergence applies. The transfer matrices converge uniformly in both endpoints and on bounded \(t\) by their integral equations for fixed \(P\). Because the transfer bounds and errors in (Y5) were uniform in the smoothing, we obtain (Y5) also for these profiles. Equivalently one may choose the smoothing separately at each sequence index so the corresponding transfer errors on the parameter interval \([-j,j]\) at index \(j\) tend to zero. This proves the extension.

**Numerical.** scripts/chirp_binary.py and scripts/chirp_binary.out test the inverse with piecewise constant fast-variable samples and the weighted derivative estimates for smoothed intervals, then use the true locations of the binary layer boundaries to floating-point accuracy. The product approximation in (Y5) had norm error below .0008 at \(P=51200\). The binary calculation checks small examples and is unnecessary to the analytic proof.
