# Leading loss of spin memory from resonances

**Proved.** This appendix to NOTES gives a sharper result on a shorter stretched-exponential time window. I use Bo Chen's static PC-663 [submission #1916](https://github.com/bochencs/pc0663-heisenberg-mbl-prethermal-memory/blob/dd5b23ecf8503edce39fa899702db238e760146d/PROOF.md), in particular the ideas in its Eq. (1) and §§1, 4–5 of retaining a single signed direction and controlling a quadratic loss uniformly over averaging times. Here a second, matrix-valued iteration in a polynomial-size interval is needed. The single-spin Floquet response and all error bounds below are derived explicitly.

## A. Result — **proved**

Use Section 1 of NOTES, now with uniform positive kicks \(g_x=g\) and independent uniform fields on \([-\pi,\pi]\). The bonds may still be arbitrary as in that section. For \(N\ge1\) let
\[
 L_N=1-\frac1N\sum_{n=0}^{N-1} C_{\Lambda,j}(n),\qquad
 f_N(z)=1-\operatorname{Re}\frac1N\sum_{n=0}^{N-1}z^n\quad (|z|=1).
\]
For signs \(s\) set
\[
 \theta=h_j+J_{j-1}s_{j-1}+J_j s_{j+1},\quad
 \Omega=\arccos(\cos g\cos\theta),\quad
 w(\theta)=\frac{\sin^2g}{\sin^2\Omega},\qquad
 F_N=\tau_s\, w(\theta) f_N(e^{2i\Omega}),\quad A_j=\tau_s\,w(\theta).
\]
Omit missing neighbors. The average \(\tau_s\) is over independent equiprobable signs only. Then, uniformly in the volume and the tagged site, for all sufficiently small \(g\),
\[
 \boxed{\quad
    \mathbb E\sup_{1\le N\le\exp(g^{-1/500})}|L_N-F_N|
                         \le Cg^{1+1/50} .\quad}                  \tag{A1}
\]
The expectation includes the fields. This also holds for the thermodynamic limit taken first. For chains lying entirely within distance \(R=\lfloor g^{-1/500}\rfloor\) of the tagged site one can take all \(N\) and the Cesàro limit.

In particular, for the same \(N\),
\[
 \mathbb E L_N = g\,{\cal F}(Ng)+O(g^{1+1/50}),\qquad
 {\cal F}(y)=\frac1\pi\int_{\mathbb R}
 \frac{1-\operatorname{sinc}(2y\sqrt{1+x^2})}{1+x^2}\,dx ,          \tag{A2}
\]
where \(\operatorname{sinc} x=\sin(x)/x\), continuously extended at zero. Also
\[
 \mathbb E L_N=\sin g+O(g^{1+1/50}+N^{-1}),\qquad
                \mathbb E{\cal M}_j\le 1-\sin g+O(g^{1+1/50}).    \tag{A3}
\]
The last inequality is unconditional even in the infinite chain. It bounds how large the asymptotic memory can be. It does not assert that all heating stops at this plateau.

## B. Exterior normal form around one arbitrary interval — **proved**

We detail the matrix extension of the proof in NOTES §§2.1–2.5. This will only be used with one interval \(S\subseteq B=\Lambda\cap[j-R,j+R]\), of length at most \(\lfloor(\log(1/g))/80\rfloor\). Its fields can be fixed arbitrarily. Set \(D_S=2^{|S|}\) for its Hilbert dimension. In this section the letter \(s\) represents signs on \(B\setminus S\). Call those sites exterior sites and order them as a single line by removing \(S\). Mark the at most two sites adjacent to \(S\) in the original box. These form a set \(M_*\) of consecutive sites on the shortened line.

Retain the full evolution on \(S\) conditional on the exterior signs. Thus \(C(s)\) is the unitary made of the kicks in \(S\) and the diagonal terms within or crossing out of \(S\), with boundary fields from the marked signs. Write \(D_e\) for the diagonal scalar energy of terms entirely in the exterior. Initially
\[
   U_B=e^{-iV_0} R_0,\qquad R_0(s)=e^{-iD_e(s)}C(s),\qquad
   V_0=\sum_{x\in B\setminus S}g X_x .
\]
We use the notation \(R_k\) for block unitaries, distinct from the scalar radius \(R\). The representation at later steps is
\[
  e^{-iV_k}R_k,\qquad R_k(s)=e^{-iD_e(s)}e^{-iW_k(s)}C(s),
           \qquad W_0=0.                                          \tag{B1}
\]
Here \(W_k\) is Hermitian and diagonal in the exterior spins, with possibly noncommuting matrix entries on \(S\).

Use (6) of NOTES with cores \(I\) on the shortened line, flips of exterior sites, operator norm for matrix coefficients and field derivatives only in exterior fields. A term with \(I\cap M_*\ne\varnothing\) can act on \(S\) by an arbitrary matrix. All others act there as scalars. In all cases the exterior spin dependence lies in \(I^+\). Cores at distance greater than one still commute. In fact if both terms have matrix coefficients their cores are at distance at most one, and the remaining commutations follow from the diagonal neighborhoods. The product cost and connected logarithm estimates of NOTES therefore apply. When there are no exterior sites we simply take \(R_0=C\), with zero residual and no checks below.

### B.1. Statement of the matrix estimates

Choose \(a,d,c,b>0\) with
\[
 a<d,\quad 4a\log_2 b<c<1-a-d,\qquad
       q_*:=2^{1+4\varepsilon}(1+b)/b^2<1                          \tag{B2}
\]
for some fixed \(\varepsilon>0,\ b>1\). As in NOTES put \(t=\log(1/g)\), \(R=\lfloor g^{-a}\rfloor\), \(K=\lceil\log_2 R\rceil\), \(\rho=g^d,\ \lambda=\log b\), now with \(\kappa_k=ct-4k\lambda\). Except on a conditional event of probability at most
\[
                  C D_S^2(1+t)g^{d-a},                             \tag{B3}
\]
one has
\[
 \begin{split}
 P_B U_B P_B^\dagger&=e^{-iV_K} R_K,\qquad
 P_B=e^{iA_{K-1}}\cdots e^{iA_0},\\
 \sum_{k<K}\|A_k\|&\le C g^{1-a-d},\qquad
 \sum_{k<K}|A_k|_{\kappa_{k+1}}\le C g^{1-a-d-c},\\
 |W_K|_{\kappa_K}&\le C \rho^{-1}g^{2(1-a-c)},\qquad
 \sup_s\|W_K(s)\|\le C g^{2-2a-d},\\
 \|V_K\|&\le \exp[-(1-a-d-c-o(1))tR].
 \end{split}                                                     \tag{B4}
\]
Furthermore the spectra of \(R_K(s)\) and \(R_K(s')\), \(s\ne s'\), have mutual distance at least \(\rho b^{-2|B|}\). The constants do not depend on \(C(s)\), \(D_S\) or the values of the fields in \(S\). Bounds (B3)–(B4) hold for each fixed \(S\), before selecting a resonant interval.

### B.2. Matrix inversion and localization of its coefficients

At a step omit the index \(k\), suppose \(|W|_\kappa\le\rho/4\), and set \(\kappa'=\kappa-4\lambda\ge\lambda\). On terms of flip \(F\ne\varnothing\) solve the regularized version of
\[
           A-R_k A R_k^\dagger=(1-P)V,                             \tag{B5}
\]
where \(P\) retains the empty exterior flip. For fixed \(s,F\), conjugation acts on a matrix \(X\) by \(R_k(s) X R_k(s^F)^\dagger\). Its eigenvalues on matrices are the pairwise quotients of the two unitary spectra. The gap test is that every such pair has chord distance at least \(\eta=\rho b^{-m(I,F)}\) for every \(s,I,F\ne\varnothing\). As in NOTES, the equation will be exact when all the tests hold.

Use the function \(f_\eta\) of NOTES §2.2, now taking the sum defining \(p\) through degree **six**. If \(f_\eta(x)=\sum_n c_n e^{-inx}\) then
\[
            \sum_{n\in\mathbb Z}(1+|n|)^l |c_n|
               \le C_l \eta^{-1-l},\qquad 0\le l\le4.              \tag{B6}
\]
Here is a verification. The cutoff derivatives through order six satisfy (10) of NOTES with this extended range, by the chain rule. Away from the cutoff the \(k\)-th derivative is bounded by \(C_k |1-e^{-ix}|^{-1-k}\). Integration gives \(\|f_\eta\|_2\le C\eta^{-1/2}\) and \(\|f_\eta^{(6)}\|_1\le C\eta^{-6}\). For \(|n|\le1/\eta\) use Cauchy–Schwarz and the sum-of-squares bound from orthogonal projection on the exponentials. For the rest use six integrations by parts and sum \(C\eta^{-6}|n|^{l-6}\). This proves absolute convergence with (B6). For completeness the series is the specified function, since its Cesàro means are convolution with the normalized kernel \(N^{-1}|\sum_{k=0}^{N-1}e^{ikx}|^2\), of mass one and with mass outside any fixed neighborhood of zero tending to zero, by the geometric sum. The coefficients are real by reflection symmetry.

Split \(W=W^0+W^*\) into terms with unmarked and marked cores. The former are scalar. Put
\[
 d_s=\Delta_F(D_e+W^0)(s),\quad X_1=W^*(s),\quad X_2=W^*(s^F),\quad
 \mathcal L(Y)=e^{-id_s}e^{-iX_1} C(s) Y C(s^F)^\dagger e^{iX_2}.
\]
Define the multiplier \(G(d_s,X_1,X_2)=\sum_n c_n\mathcal L^n\). It gives the desired inverse in (B5) by diagonalizing the two unitaries separately. The action preserves the adjoint relation between \(s\) and \(s^F\) since \(c_n\) are real. The operator norm from matrix operator norm to matrix operator norm of any order-\(l\) derivative of \(G\) in these three arguments is at most \(C_l\eta^{-1-l}\) for \(0\le l\le4\), with argument norm the sum of their norms. Indeed \(\mathcal L^n\) is made of unitary multiplications. A derivative of a unitary exponential of a Hermitian matrix inserts a perturbation between unitaries integrated over the unit interval. This follows by differentiating the power series, or by the integral formula for the difference of exponentials. Iteration gives the sum over orders of insertions on a simplex of volume \(1/l!\), so each multilinear derivative has norm at most the product of the perturbation norms. Differentiating the entire word costs at most \(C_l(1+|n|)^l\), including negative \(n\). Equation (B6) gives the claimed derivative bounds without any power of \(D_S\).

We verify
\[
                      |A|_{\kappa'}\le C\rho^{-1}|V|_\kappa.        \tag{B7}
\]
The spatial argument matters here, as a distant **common** block rotation need not commute with a non-scalar coefficient.

* If \(I\) meets \(M_*\), then \(M_*\subset I^+\). Every core used in \(X_1,X_2\) meets \(I^+\), and so does every contributing core in \(\Delta_F W^0\). Apply the double differences of NOTES (11) to \(G\). All arguments before adding the small terms depend on signs in \(I^+\). The proof with scalar increments applies to vectors of Hermitian matrices and a real scalar, by replacing products of increments by evaluation of the corresponding multilinear derivatives. The bounds on the weighted sums of values and first derivatives are \(C\eta^{-1}(1+\rho/\eta)^2\) and \(C\eta^{-2}(1+\rho/\eta)^2\). This costs \(3\lambda\) of decay and a factor \(C/\rho\).
* Suppose \(I\) misses \(M_*\). The input is scalar and \(C(s)=C(s^F)\). At \(X_1=X_2\), \(G\) acting on the identity reduces to \(f_\eta(d_s){\bf1}\), independently of the common matrix. This piece obeys the original scalar estimate. For the difference write, on the identity,
\[
  \sum_J\int_0^1
    (\partial_1 G)\big(d_s,X_2+v(X_1-X_2),X_2\big)
                 [\,\Delta_F W^*_J(s)\,]\,({\bf1})\,dv ,             \tag{B8}
\]
where \(\partial_1\) differentiates in the first **matrix** argument. Each retained \(J\) touches \(M_*\) and meets \(I^+\), since its difference is nonzero. Thus \(I'=I\cup J\) is an interval touching the marked set. It can be used as the initial core of the double differences of \(\partial_1G\). The two \(C\)'s now depend only on signs in \((I')^+\) and are independent of the differentiated fields. Every increment core meets \((I')^+\). The same calculation as (11), with one extra derivative throughout, gives weighted bounds \(C\eta^{-2}(1+\rho/\eta)^2\) and \(C\eta^{-3}(1+\rho/\eta)^2\) on this multilinear multiplier and its first field derivatives. The estimates are uniform in \(v\). In applying (11), the weight is for the extra sites **beyond** \(I'\). The factor \(\Delta_F W^*_J\) is charged separately.

Explicitly the two last bounds are at most \(C\rho^{-2} e^{4\lambda m}\) and \(C\rho^{-3} e^{5\lambda m}\), with \(m=m(I,F)\), since the cutoff always uses the *original* flip term. The cost index at \(I'\) is at most \(m+2|J|\). In (6), \(\kappa'=\kappa-4\lambda\) pays the first exponential and the derivative weight \(\kappa'-\lambda\) pays the second. The product rule including derivatives on the input or \(\Delta_F W^*_J\) therefore costs at most
\(C\rho^{-2}|V_{I,F}|_\kappa |W^*_J|_\kappa\) for (B8). The sum over \(J\) uses \(|W|_\kappa\le\rho/4\), giving (B7). One can take Hermitian parts of individual terms after summation. This argument prevents a common rotation on \(S\) from producing an artificial interaction over the whole intervening distance.

### B.3. Quadratic update, smallness and gap probability

Use (12) of NOTES for \(V'\) and
\[
               W'=i\log(e^{-iPV}e^{-iW}).
\]
This gives \(R'=e^{-iPV}R_k\). The connected series proof of (14) gives \(|V'|_{\kappa'}\le C|V|_\kappa^2/\rho\) as before and \(|W'-W|_{\kappa'}\le C|V|_\kappa\), since in the second difference all pure \(W\) monomials cancel. The auxiliary update is global and is physical on the gap event by (B5). The induction in (15)–(18) works with \(4\lambda\) in place of \(3\lambda\), since (B2) gives a positive final decay budget. Here \(PV_0=0\), so the sum controlling \(W_K\) starts with \(v_1\), giving the weighted estimate in (B4). Every diagonal correction has nonempty core, hence cost at least two. Summing the unweighted increments starting at step 1 gives, with \(x_0=C_3v_0/\rho\) as in NOTES,
\[
 \sup_s\|W_K(s)\|
  \le C \rho e^{-2ct}\sum_{k=1}^{K-1} b^{8(k+1)}x_0^{2^k}
  \le C\rho e^{-2ct} x_0^2\le Cg^{2-2a-d}.
\]
Here \(x_0\to0\) so the first term bounds the series up to a constant. The other estimates in (B4) follow exactly as in (17)–(18).

For the probability, fix an interval \(I\) of length \(r\) on the shortened line. In all \(W\)'s retain only cores of length \(\le l=\lfloor\varepsilon r\rfloor\). A step changes each block unitary by at most \(|W|_{\kappa_k}e^{-2\kappa_k(l+1)}\) in doing this truncation, by the integral formula for a difference of unitary exponentials. The resulting change in a pairwise chord test is at most \(\eta\), by (16) and the normal spectral perturbation estimate in NOTES §2.5. We need the scalar difference \(d_s\), which depends on signs in an \(l+1\) enlargement of \(I\), and the two marked matrices, which depend on signs in an \(l+1\) enlargement of \(M_*\). This requires at most \(2^{r+4l+6}\) spin patterns.

For fixed signs each truncated small-matrix factor \(e^{-iW(s)}C(s)\) has derivative norm at most \(1/4\) in \(h_x\) for \(x\in F\), uniformly in the fields of \(S\). Its eigenvalues can be continuously enumerated by lifted real angles with Lipschitz constant \(1/4\). Here is a justification even at coincidences. Locally choose an angular cut missing the spectrum and sort the angles. Polynomial roots vary continuously as multisets, so this gives continuous ordered angles. At a given parameter every nearby eigenvalue is within the matrix norm change of an eigenvalue at that parameter by normality. For sufficiently small changes it belongs to the corresponding cluster of equal angles. Hence the upper local absolute difference quotient of each ordered angle is at most \(1/4\), since chord and arc length have ratio tending to one. A continuous real function with that bound at every point is \(1/4\)-Lipschitz. To see this, use \(1/4+\delta\) instead and extend a two-sided bound measured from a left endpoint up to the supremum of the interval on which it holds. Continuity and the local estimate extend it further unless at the right endpoint. Let \(\delta\downarrow0\). A finite subdivision with local cuts, matching equal endpoint values up to multiples of \(2\pi\), gives the claim.

The scalar energy difference contributes slope \(2s_x\), in absolute value two, so each total phase difference is monotone with absolute difference quotients between \(3/2\) and \(5/2\). The argument of (16) applies to every pair of eigenvalues, now at cost \(D_S^2\) and with \(q_*\) of (B2). This proves (B3), simultaneously through stage \(K\). Taking \(I\) to be the full shortened line proves the last spacing assertion. In particular (B3) is uniform conditional on all fields in \(S\) and all bonds, with no condition on another scheme's success.

### B.4. Embedding in the full evolution

On the event of (B4), let
\[
 L_N^{R}=\frac1{2N}\sum_{n=0}^{N-1}
           \|R_K^{-n} Z_j R_K^n-Z_j\|_{2,\tau_B}^2 .
\]
It is zero when \(j\notin S\). We claim for \(N\le \exp(g^{-a})\)
\[
             |\sqrt{L_N}-\sqrt{L_N^{R}}|\le C g^{1-a-d}.             \tag{B9}
\]
Use the identity (1) of NOTES in the direct sum of \(N\) tracial Hilbert spaces. Its triangle inequality shows that changing an observable by operator norm \(\delta\) changes the square root by at most \(\sqrt2\delta\). Conjugate the full evolution by \(P_B\), replacing the transformed observable by \(Z_j\) at cost \(O(g^{1-a-d})\) via (B4). The transformed evolution is
\[
       (e^{-iV_K}R_K\otimes U_{\Lambda\setminus B})\, E',
                  \qquad E'=P_B E P_B^\dagger ,
\]
with \(E\) the crossing gates. Omitting \(V_K\) costs at most \(2N\|V_K\|\) in observable norm by telescoping, smaller than every power of \(g\).

When \(j\notin S\), \([E',Z_j]\) has norm \(O(e^{-\kappa_K R/2})\) by the rooted word argument (20) applied to \(P_B^\dagger Z_jP_B\). Indeed the compressed path to a crossing edge has length at least \(R-|S|-1\), also when that edge touches \(S\) and the word must reach a marked core to act on \(S\). This is at least \(R/2\) for small \(g\). Since \(R_K\) preserves \(Z_j\), a telescoping estimate proves (B9).

When \(j\in S\), remove from \(W_K\) the marked terms with cores of length \(\ge R/4\). This changes \(R_K\) by at most \(C e^{-\kappa_K R/2}\), negligible for both evolutions in (B9). Denote the resulting unitary by \(\widehat R\). The ideal orbit \(Y_n=\widehat R^{-n}Z_j\widehat R^n\) is supported on \(S\) and exterior sites within distance \(R/4+2\) of \(S\), uniformly in \(n\). All scalar exterior phases commute with the whole block algebra of operators diagonal in the exterior, and the remaining marked terms have this support. Conjugate each crossing gate by \(P_B\), expanding in nested commutators as in (20), now starting at an endpoint with a crossing gate. A contributing word for the commutator with \(Y_n\) must reach within one site of this support or reach a marked core. Its cost is at least \(R/2\) for small \(g\), since \(|S|=O(t)\). The product of at most two gates therefore gives
\(\sup_n\|[E',Y_n]\|\le C e^{-\kappa_K R/2}\).
Telescoping the two orbits, using the norm isometry of unitary evolution, costs at most \(CN e^{-\kappa_K R/2}\). This proves (B9). Clipping the box at a physical end only removes a crossing gate.

## C. Selection of one interval — **proved**

Here are concrete exponents used in proving (A1):
\[
 a=1/500,\quad t=\log(1/g),\quad L_*=\lfloor t/80\rfloor,\quad
 d_0=.46,\quad d_1=.62,\quad \varepsilon=1/4 .
\]
All finite decimal exponents denote exact rationals. In the box of radius \(R=\lfloor g^{-a}\rfloor\) first use the scalar construction of NOTES, with \(d=d_0,\ c=.48,\ b=e^{50}\). It satisfies (2). On success, (5) gives \(L_N\le Cg^{2(1-a-d_0)}\). The initial singleton checks at \(j\) imply \(|\sin\theta|\ge g^{d_0}/(2b)\) for every neighbor sign, so \(F_N\le Cg^{2(1-d_0)}\). This case gives an error \(O(g^{1.076})\).

On failure, the probability that any failed check was on a core of length \(>L_*\) is at most
\[
 C(1+t)g^{d_0-a} q^{L_*},\qquad
           q=2^{1+2\varepsilon}(1+b)/b^2,                          \tag{C1}
\]
by the unsummed estimate of NOTES §2.4. This is \(O(g^{1.06})\). For shorter failures, take a failed interval \(S\), its flip and sign pattern. This implies a **bare** small chord
\[
         |1-e^{-i\Delta_F D_0(s)}|\le 2g^{d_0},
                   \qquad \varnothing\ne F\subseteq S,              \tag{C2}
\]
because the scalar corrections are bounded by \(\rho/4\) in that scheme. A trigger means one of the events (C2) with the interval, flip and pattern specified. Only signs on \(S^+\) are needed in (C2). Conditional on the bonds it depends on fields **only in \(S\)**. There are at most \(C R\,4^{L_*}\) triggers by summing over lengths, since each site in \(S\) contributes one sign and one flip choice. The probability sum of triggers is at most
\[
       C g^{p_0},\qquad p_0=d_0-a-(\log4)/80>.4406 .               \tag{C3}
\]

For each trigger use Section B on its \(S\), with \(d=d_1,\ c=.2,\ b=8\). These choices obey (B2). By conditioning on the fields in \(S\) in (B3), the probability of any trigger together with failure of its matrix procedure is at most
\[
       C(1+t) g^{p_0+d_1-a-(\log4)/80}=O(g^{1.04}).               \tag{C4}
\]
The exponent before absorbing \(1+t\) is greater than \(1.041\). No conditional independence of overlapping triggers is used.

Associate to (C2) the signed direction \(v_x=s_x{\bf1}_{x\in F}\), up to overall sign, with zero entries outside \(S\). A bare phase difference is \(2v\cdot h\) plus a bond shift. Also discard any trigger coinciding with a bare chord less than \(g^{d_1}\) in a **different** direction within \(S\), for any boundary signs, or for a flip of \(j\) alone if that is a different direction, whether inside or outside \(S\). Distinct directions are independent as real vectors, since their entries are \(0,\pm1\) and we identify opposites. A nonzero two-column minor has determinant of modulus at least one. Fixing the other fields, changing variables in these two coordinates to the two phase differences costs a bounded Jacobian and intersects only a bounded number of periods in each variable. Thus the joint probability per pair is at most \(C g^{d_0+d_1}\). Summing over an additional \(C4^{L_*}\) choices per trigger costs
\[
                       C g^{p_0+d_1-(\log4)/80}=O(g^{1.04}).
\]
Finally discard any \(S\) of allowed length on which two internal classical levels at any fixed boundary signs have chord distance less than \(g^{1.05}\). Here a single-field estimate and a union bound without conditioning give
\[
                         C g^{1.05-a-(\log4)/80}=O(g^{1.03}).
\]
The total discarded probability is \(O(g^{1.03})\). Both quantities in (A1) lie in \([0,2]\), so the discarded samples are affordable. On the remaining failure event choose any qualifying trigger. The estimates above hold simultaneously for all qualifying choices, and the probability of needing one is \(O(g^{p_0})\).

If \(j\notin S\), (B9) gives \(L_N=O(g^{2(1-a-d_1)})\). The extra singleton check gives \(F_N=O(g^{2(1-d_1)})\). Multiplication by (C3) gives exponent greater than \(1.19\). It remains to consider a trigger with \(j\in S\).

## D. Spectral comparison inside the interval — **proved**

Fix exterior signs. In the classical basis inside \(S\), group configurations whose difference divided by two equals \(\pm v\). Each group has at most two members, since a given binary configuration can move in at most one of the two directions along \(v\). All pairs of levels in different groups have bare chord distance at least \(g^{d_1}\). Divide out the common exterior phase in (B1).

Let \(U_0\) retain all the internal diagonal gates, including the fixed boundary fields, and only the kick at \(x\) if \(v=\pm e_x\). For any other direction retain no kick. Then \(U_0\) preserves the groups, and
\[
    U_{\rm eff}=e^{-iW_K(s)}e^{-iV}U_0,\qquad
    \|V\|\le |S|g,\quad P_\ell V P_\ell=0
\]
for the projections \(P_\ell\) onto all groups. Indeed \(V\) is the sum of the omitted transverse kick generators, each joining distinct groups. Distinct groups of \(U_0\) have chord separation at least \(g^{d_1}-2g\). Within a retained single-spin pair the two eigenvalues have separation \(2\sqrt{1-\cos^2g\cos^2\theta_x}\ge 2\sin g\), where \(\theta_x\) includes both neighbors as in Section A. Other nonsingleton groups have gap at least \(g^{1.05}\) by the last discard. Thus the least chord gap of \(U_0\) is at least \(g^{1.05}\) for sufficiently small \(g\).

We verify the following bounds, pairing each effective eigenvalue \(\lambda\) and unit eigenvector \(\psi\) with their reference data \(\lambda_0,\psi_0\), after phase adjustment:
\[
  |\lambda-\lambda_0|\le Cg^{2-2a-d_1},\qquad
  \|\psi-\psi_0\|\le Cg^\nu,\qquad
                \nu=1-2a-d_1-.05=.326 .                           \tag{D1}
\]
First insert a parameter \(u\in[0,1]\) multiplying \(W_K(s)\) and \(V\) in the two exponentials. The perturbation has norm \(\delta\le C|S|g\) and differs from \(-iuVU_0\) by at most \(C(g^{2-2a-d_1}+|S|^2g^2)\), by (B4) and the unitary Taylor remainder. Every perturbed eigenvalue is within \(\delta\) of a unique **group**, since \(\delta=o(g^{d_1})\). For a corresponding normalized eigenvector, its component outside that group has norm at most \(C\delta/g^{d_1}\), by the eigenvalue equation in the normal reference eigenbasis. Projecting the same equation onto the group gives
\[
  \|(U_0-\lambda)P_\ell\psi\|
    \le C\big(g^{2-2a-d_1}+|S|^2g^2+\delta^2/g^{d_1}\big)
    \le C' g^{2-2a-d_1},
\]
because the linear term has no intragroup block and \(|S|^2=O(t^2)=O(g^{-2a})\). Since \(\|P_\ell\psi\|\ge1/2\), the eigenvalue lies this close up to a constant to a reference eigenvalue in the group. These disks are disjoint for small \(g\). Continuity from \(u=0\) therefore gives one eigenvalue per disk. The off-partner component *inside* the group is bounded by the last residual divided by \(g^{1.05}/2\). Including the exterior-of-group component and choosing the phase proves (D1). These estimates are uniform in exterior signs.

For a normal unitary with eigenvalues \(\lambda_i\), the averaged quadratic loss of a Hermitian observable \(Z\) is
\[
 \frac1{2N}\sum_{n=0}^{N-1}\|\alpha^n Z-Z\|_{2,\tau}^2
   = \frac{1}{D}\sum_{i,l} |Z_{il}|^2 f_N(\lambda_l/\lambda_i),    \tag{D2}
\]
in its orthonormal eigenbasis, with \(D\) the dimension. This is direct expansion. Match the eigenvector columns using (D1). The normalized Hilbert–Schmidt distance of the two basis matrices is at most \(Cg^\nu\), by averaging the squared column errors. Thus the two representations of \(Z_j\) have distance at most \(2Cg^\nu\) in this norm, by the product rule and \(\|Z_j\|=1\). These statements persist after the direct sum over exterior signs. Since \(0\le f_N\le2\), replacing matrix elements in (D2) changes the square root of the loss by \(O(g^\nu)\).

For the remaining phase error use, for \(|z|=|z'|=1,\ z\ne1\),
\[
          |f_N(z')-f_N(z)|\le\frac{2|z-z'|}{|1-z|} .               \tag{D3}
\]
Multiply the difference of the two geometric averages by \(1-z\), use \(|z^N-(z')^N|\le N|z-z'|\), and bound the remaining average by one. Thus every nondiagonal reference weight incurs at most \(Cg^\nu\) error in the multiplier, using the lower gap \(g^{1.05}\) and (D1). Only intragroup entries of the reference observable occur, and the diagonal weights have zero error.

For \(v=\pm e_j\), each pair is the spin \(e^{-igX} e^{-i\theta Z}\) up to a scalar. Its eigenphases are \(\pm\Omega\) up to the common phase. The \(Z\) component of its unit rotation axis is \(\cos g\sin\theta/\sin\Omega\), by multiplying the Pauli matrices. The normalized squared off-diagonal mass of \(Z\) in the eigenbasis is therefore
\(1-(\cos g\sin\theta/\sin\Omega)^2=w(\theta)\).
Averaging over the other signs gives \(A_j\), and the reference loss is \(F_N\). If \(v\ne\pm e_j\) then the reference observable is diagonal and both reference quantities vanish.

Consequently for \(v=\pm e_j\), after changing only phases in the reference loss the error is at most \(Cg^\nu A_j\) and the loss is still at most \(2A_j\). Changing the matrix elements and using (B9) gives
\[
          |L_N-F_N|\le C\big(g^{2\nu}+g^\nu\sqrt{A_j}\big) .         \tag{D4}
\]
Here \(1-a-d_1>\nu\). For \(v\ne\pm e_j\), \(L_N\le Cg^{2\nu}\) and \(F_N\le Cg^{2(1-d_1)}\) by the single-flip check. All bounds are uniform in \(N\) in the given window.

The integral of \(w\) over a uniform period is \(\sin g\), as also shown below. Hence by Cauchy–Schwarz and (C3), the expectation of the right side of (D4) on the trigger event is bounded by
\[
                  C\big(g^{p_0+2\nu}
                        +g^{(p_0+1)/2+\nu}\big)=O(g^{1.04}).
\]
Together with Section C this proves (A1), including the time supremum inside the expectation.

If \(\Lambda=B\), there is no boundary error. In the matrix case (D1) also bounds the minimum effective internal gap below by \(g^{1.05}/2\). For \(j\notin S\) the same internal spectral argument applies since the two internal discards in Section C did not use \(j\in S\). Combining with the last test in Section B gives a full gap at least
\(\min(g^{1.05}/2,\rho b^{-2|B|})\) before including \(V_K\) (omit a condition for an absent pair of levels). Equation (19) of NOTES absorbs \(V_K\) by a change of basis smaller than any power of \(g\). Eigenvalue changes are at most \(\|V_K\|\), so (D3) divided by that full gap also costs less than any power of \(g\), uniformly in \(N\). The full-box scalar case already has exact conservation of the dressed spins. This proves the all-\(N\) assertion for short chains.

## E. Averaging, crossover and the infinite-time upper bound — **proved**

By periodicity of \(w\) and the cosine averages we can integrate \(\theta\) uniformly on \([-\pi/2,\pi/2]\), regardless of the bonds and neighbor signs. With \(x=\tan\theta/\sin g\) one has
\[
 w(\theta)d\theta=\sin g\,\frac{dx}{1+x^2},\qquad
       \Omega=\arctan(\tan g\,\sqrt{1+x^2}).
\]
This proves \(\mathbb E A_j=\sin g\). The geometric average of \(e^{2i\Omega}\) has modulus at most \(1/(N\sin\Omega)\le1/(N\sin g)\), giving the first estimate of (A3).

For (A2), put \(y=g\sqrt{1+x^2}\). Uniformly in \(N\ge1\),
\[
 \left|\frac1N\sum_{n=0}^{N-1}\cos(2n\Omega)
                   -\operatorname{sinc}(2Ny)\right|
                          \le C\min(1,y).
\]
For \(y\ge1\) boundedness suffices. For \(0<y<1\), \(\Omega/y=1+O(y^2)\) and is bounded away from zero. This uses \(\tan g/g=1+O(g^2)\) and the expansion of the arctangent at zero, with a bounded remainder up to the indicated range. The discrete average differs from \(\int_0^1\cos(2N\Omega u)\,du\) by at most \(2\Omega\) by integrating over each mesh interval. Finally \(|v\,\operatorname{sinc}'v|\le2\) gives the replacement of \(\Omega\) by \(y\) at cost \(O(y^2)\). Integrating the error against \(\sin g/(\pi(1+x^2))\), splitting at \(|x|=1/g\), costs \(O(g^2(1+t))\). This and (A1) prove (A2).

For the last part of (A3) let \(B_N=N^{-1}\sum_{n=0}^{N-1}\alpha^n(Z_j)\) on the infinite chain. Projection onto the invariant subspace gives \({\cal M}_j\le\tau(B_N^2)\). By counting pairs of time indices,
\[
  \tau(B_N^2)=\frac{2}{N^2}\sum_{k=1}^N k(1-L_k)-\frac1N .
\]
Indeed the coefficient of \(C_j(n)\) for \(1\le n<N\) is \(2(N-n)/N^2\) and that of \(C_j(0)=1\) is \(1/N\). Take expectations using the first part of (A3) and \(N=\lceil g^{-2}\rceil\), eventually within the window. This gives the upper bound on infinite-time memory without taking any large-time limit inside a finite-time estimate.
