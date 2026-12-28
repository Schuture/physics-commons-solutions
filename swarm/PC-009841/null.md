# Locating the photons in the fitted modes by differentiation

**Proved analytically.** This argument uses both vacuum constraints of the physical problem and works throughout fixed $\beta>1$. The conclusion concerns an amplitude under the true joint experiment. It will let us remove sectors far from the fitted count without having to upper bound their separate Haar means by a global saddle. We use real analytic functions of complex matrices, and complexify their real derivatives by linear extension.

## 1. Statement

Use the fixed-parameter field of [field.md](field.md), in the unscaled coordinates of [packet.md](packet.md). Allow the number parameter $a$ to vary in a sufficiently small fixed interval about its target, with the constant $c=1-z$ of the filter held fixed as in (1) of [alignment.md](alignment.md). We use $a,t=1-a$ for the actual parameters unless taking a limit. Write $U$ for the full unitary, $D_{\rm vac}$ for projection on the unclicked coordinates and $P_{\rm in}$ for projection onto the output image of the inactive inputs. The long vectors are
\[
         M,\quad A,\quad C=tA+aM=\mathcal K M,\quad
         Z=P_{\rm in} M,\quad B=M-cA,\quad V_0=D_{\rm vac} A.
\]
Here $V_0$ is a vector, distinct from the Haar completion $V$. Use $[v,u]=v^\dagger u/m$. The columns $e_1,e_2,e_3$ of an orthonormal frame for the matched space $P_0$ can be taken by Gram orthogonalization of $A,M,Z$. Indeed $Z$ supplies the inactive direction, and $C,M-Z$ span the active two directions by Section 1 of packet.md. In particular $\mu=[M,C]$.

For a mask $S$ let $P_S$ be the physical pattern projection, and write
\[
         f_n(U,S)=P_S\psi_n(U),\qquad
         \psi_n(U)=\Gamma(U)\psi_{n,\mathrm{in}},
\]
where the input sector includes its physical normalization. Hence $\sum_{n,S}\|f_n\|^2=1$ for each circuit. We only use $n\le K m$ with a fixed $K$. At a root $A$, write $N_0=d\Gamma(P_0)$ for the number operator on these three modes, where $d\Gamma(E)=\sum E_{ij}a_i^\dagger a_j$. The annihilators $a_i$ have site indices.

We will integrate on local branches of regular roots over Haar $U$ and sum over masks and roots as on the left in (3) of [transfer.md](transfer.md). Here no determinant weighting is added to this left side. Allow the following **localization conditions**, all with slack at the data to which the conclusion is applied.
* Require the inverse and sparse compression bounds of (5) of field.md with fixed constants giving local uniqueness in a fixed normalized ball. Require the root to lie within a sufficiently small fixed fraction of that radius of one of the two signs of a fixed pilot of Section 1 of transfer.md with a fixed spectral gap and normalization bounds. Require fixed bounds on normalized field norm and inverse Gram pivots of the above finite list used to form the matched frame.
* We use one additional open condition on a finite number of scalar divergences in (6) below, with fixed slack. We prove in Section 3 that it is satisfied with arbitrarily high accuracy on typical records under conditional completion, with exponentially small exceptions. The statement remains true with any sufficiently small fixed empirical and number-parameter tolerances. [localize.md](localize.md) details the transfer to the actual sampled masks.

For every fixed $\varepsilon>0$ sufficiently small, with the last divergence tolerances sufficiently small, there is a smooth scalar $\omega$ on the branches with $|\omega-\mu|<\varepsilon$ such that for each fixed integer $k\ge1$,
\[
  \sum_{S,n\le K m}\int dU\sum_{\rm localized\ roots}
       \left\|P_S (N_0/m-\omega)^k\psi_n(U)\right\|^2
                                        \le C_k m^{-k/2}.        \tag{1}
\]
The scalar can be complex. The power in (1) is taken at the given frozen frame and scalar. In particular it is inside the mask projection. None of the vectors after projecting onto a matched count need be orthogonal after applying $P_S$.

## 2. The null derivatives

On the unitary group let $\partial_E$ be the complexified derivative for left multiplication, with infinitesimal change $\delta U=E U$, $\delta U^\dagger=-U^\dagger E$. It is defined first for skew-Hermitian matrices and extended complex linearly to all matrices. Write $L_E=\partial_E/m$. With $E$ depending on $U$ the differentiation acts on the function to its right only. Thus
\[
           L_E f_n=m^{-1}P_S d\Gamma(E)\psi_n,\qquad
           L_E^*=L_{E^\dagger}+\mathrm{div}(\partial_{E^\dagger})/m .
                                                                    \tag{2}
\]
The adjoint formula is for the Haar integral, since conjugation on the complexified Lie algebra sends $E$ to $-E^\dagger$, and fixed fields have zero divergence. Divergence for variable fields is $\sum_{ij}\partial_{ij} E_{ij}$, with $\partial_{ij}=\partial_{|i\rangle\langle j|}$ acting on the entry. It is the trace of differentiation in the left trivialization. On the regular root manifold use the pulled back volume in local charts over $U$, so (2) includes the implicit field derivative.

For any column $e$, the two fields
\[
              E=e Z^\dagger/\sqrt m,\qquad E=V_0 e^\dagger/\sqrt m
\]
annihilate $f_n$ under $L_E$. The first annihilates in an inactive input mode and the second creates in a mode required to be vacuum. This works identically on a whole branch. Thus for
\[
            E=Z e^\dagger/\sqrt m,\quad
                 e V_0^\dagger/\sqrt m,\quad Z V_0^\dagger/m
\]
the difference $L_E-\eta(E)$ is the adjoint of a null derivative, with
\[
                         \eta(E)=-\mathrm{div}(\partial_E)/m.    \tag{3}
\]
For the remainder of the proof use $e=e_i$ in this list. Denote the fields here in order by $E_{Zi},E_{iV},E_{ZV}$. Write $E_{ij}=e_i e_j^\dagger$ for the three-frame matrix units when using indices in this frame.

Here are estimates for multiplying these identities. Put $\delta=m^{-1/2}$. A bounded scalar coefficient in this argument has derivatives of order $r$ bounded by $C_r m^{r/2}$ along fixed left fields of Frobenius norm at most one. A bounded column has norm at most a constant and derivatives of orders $r\ge1$ of norm at most $C_r m^{(r-1)/2}$. We use finitely many such bounds for each fixed argument. In particular these are valid for $A,M,Z,V_0$ divided by $\sqrt m$ and for the three columns. For $A$ use the implicit equation (1) of alignment.md. A first derivative has unscaled norm $O(\sqrt m)$ since the inverse is bounded. Each higher derivative has unscaled norm $O_r(m^{r/2})$ by induction, the bounded operator derivatives of the filter and bounded site derivatives of all fixed positive orders of $M$. Products of site increments in Euclidean norm are bounded by the product of their Euclidean norms. Orthogonalization uses bounded denominators. The divergence divided by $m$ for a column outer product is a bounded scalar. To check this, for the first column variation sum first with the second fixed, using $m$ directions $|i\rangle\langle e|$ of bounded Frobenius norm and selecting coordinate $i$ in each derivative. The second variation is identical with the roles exchanged. Higher derivatives use the same argument and the product rule.

Allow as ordinary operators scalar multiplications of this type and $L_E$ for column outer products. We use words of bounded length. Two ordinary operators commute modulo $\delta$ times sums of such words with boundedly many terms. Indeed a normalized derivative of a scalar is $\delta$ times a bounded scalar. For vector fields the constant bracket has the extra $1/m$ and the other terms differentiate one column. The derivative of a bounded column along another column outer product, divided by $\sqrt m$, satisfies the column bounds just given by the product rule. This proves the assertion, also for adjoints by (2). All such words on $f_n$ have bounded integrated squared norm on a localization set. To see this expand by differentiation of coefficients. A frozen product of matrix derivatives of order $l$ has pointwise norm bounded by the tensor norm of all derivatives of that order divided by $m^l$, times bounded factors, by Cauchy–Schwarz. Sum over $S$ after this estimate and use bounded root multiplicity. For fixed left coordinate fields the sum of squared norms of the first unscaled derivatives on the full $n$-particle sector is $n(n+m-1)$ times the squared norm, by $\sum_{ij}(a_i^\dagger a_j)^\dagger(a_i^\dagger a_j)=N(N+m-1)$. Repeat for each further frozen derivative, since a fixed product gives an ordered product of these operators, with the order reversed for left differentiation. Sum over $n$ with the physical weights.

We give the precise improvement for a word with $l$ designated factors that are null operators or their adjoints. Its integrated norm (square root) is $O(\delta^{l/2})$ on a slightly smaller localization set. In using this bound, finitely many increasingly weak margins are available with the same bounded multiplicity. Use nested Lipschitz cutoffs on the branches between them, identically one on the inner sets, with derivatives bounded by $C\sqrt m$ in Frobenius metric. Indeed the inverse and sparse bounds are maxima of locally Lipschitz operator norms with that bound by the unscaled derivative estimate, including maxima over all site sets. The pilot is locally Lipschitz up to sign at the gap, and distances can use the better sign. The scalar tests of Section 3 have the same Lipschitz bound. Fixed margins ensure compact support away from branch singularities. Integration by parts with a Lipschitz cutoff follows by local smoothing or weak differentiation in charts, and a normalized derivative on a cutoff costs $O(\delta)$. No second derivative of a cutoff will be needed. The support multiplicity is at most two by local uniqueness and the two signed pilot values.

Prove the word estimate by induction in $l$, starting from the ordinary bound. A designated null operator can be commuted to the right until it annihilates $f_n$. Each commutator costs $\delta$ and removes at most two designated factors, as needed (use zero as the lower bound on their number). With only adjoints designated, commute one to the left, paying such terms, and write the result as $Q^* g$ for a null $Q$ and a word $g$ with $l-1$ designated factors on $f_n$. On a cutoff $\chi$ integrate by parts using $QQ^*=Q^*Q+[Q,Q^*]$. This gives
\[
 \|\chi Q^*g\|^2\le \|\chi Qg\|^2+
   |\langle\chi g,\chi[Q,Q^*]g\rangle|
       + C\delta\|g\|_{\rm outer}
                     (\|\chi Qg\|+\|\chi Q^*g\|).
\]
The null-on-the-right argument already bounds $\|\chi Qg\|$ by $O(\delta^{l/2})$. The commutator term is $O(\delta^l)$ by induction applied to $g$ and the ordinary commutator words times $g$. Absorb the last term by the elementary square inequality. This proves the improvement for every fixed word.

A second identity uses boson symmetry. On $f_n$, for $1\le i,j\le3$,
\[
          L_{E_{ZV}}L_{E_{ij}}-
                L_{E_{Zj}} L_{E_{iV}}=O(\delta)                 \tag{4}
\]
in the following sense. The difference can be replaced by $\delta$ times bounded sums of ordinary words on $f_n$, also when followed by any other word on it. For frozen fields this follows by commuting a creator and annihilator in the product, so that the two normally ordered terms agree and the one-body terms cost $1/m$ on the normalized scale. When other operators intervene on the right, move (4) to the right by commutators first. Terms differentiating one of its coefficients have the ordinary $\delta$ bound too.

Assuming $|\eta(E_{ZV})|$ bounded below by a fixed positive constant, form
\[
       \omega'=\sum_{i=1}^3
                      \eta(E_{Zi})\eta(E_{iV})/\eta(E_{ZV}).      \tag{5}
\]
All are bounded scalar coefficients. It follows that $(\sum_i L_{E_{ii}}-\omega')^k f_n$ has integrated norm $O_k(\delta^{k/2})$. Indeed replace each difference $L_{E_{ii}}-\eta(E_{Zi})\eta(E_{iV})/\eta(E_{ZV})$ by adjoint and ordinary words using (4), (3) and the pivot inverse. Each replacement gives at least one designated factor or one explicit $\delta$. For detail, first subtract $L_{E_{ZV}}L_{E_{ii}}$ from $\eta(E_{ZV})L_{E_{ii}}$, then replace the former by $L_{E_{Zi}}L_{E_{iV}}$, then subtract the product of their two scalar parts. A relation (4) moved through the remaining factors costs $\delta$ per commutator and can consume at most one more designated difference. Equivalently expand into products before moving relations, counting each occurrence of (4) as one designated factor. Commute such a relation to the right by the product rule, leaving ordinary words in place of the commuted pair and paying $\delta$. At the end use (4) on $f_n$. This reduces to the word estimate above, including the cost of all commutations.

To freeze the coefficients, use the same rule on products of first-order differences. In the product rule a derivative hitting a coefficient of another factor costs $\delta$ and leaves at most two fewer differences to estimate. More explicitly a frozen product of $k$ factors $L_E-b$ (acting only on $f_n$) equals the unfrozen product plus terms with derivatives joining two or more factors. A joined component of $j\ge2$ factors costs $\delta^{j-1}$ times ordinary coefficients and derivatives, by repeated use of the column and scalar bounds. This follows by expanding the product rule with each differentiating factor assigned to a later coefficient or the final $f_n$, leaving untouched singleton factors as differences. In the frozen expansion the order of any coordinate derivatives can be interchanged at cost $1/m$ per bracket of two first-order derivatives. Alternatively undo the product rule on the remaining singleton differences, again paying for joined factors. This finite triangular expansion terminates since each joining reduces the number of operators. It uses at most two lost differences per $\delta$. Consequently the same estimate holds with coefficients frozen, giving (1) with $\omega'$ in place of $\omega$. We use this complex value as $\omega$.


## 3. Computing the divergences

We show that up to arbitrarily small fixed errors,
\[
       \eta(u v^\dagger/m)=[M,u][v,C]                            \tag{6}
\]
for $u=Z$ and $v$ any of $A,M,Z,V_0$, and for $v=V_0$ and $u$ any of $A,M,Z$. Thus it holds by combination with $u$ or $v$ also equal to $\sqrt m e_i$ on the appropriate side. This is under conditional Haar completion of a sufficiently typical record with failure at most $e^{-c_0 m}$, for each fixed small error. The order is to fix the physical parameters first. We use the actual field, at zero source. In (6) the right side for the pivot has strictly positive limit, since $[M,Z]=[Z,Z]$ and $[V_0,C]=t[V_0,V_0]$. Consequently the right side of (5) is within any prescribed fixed accuracy of $\sum_i[M,\sqrt m e_i][\sqrt m e_i,C]=\mu$ by making errors sufficiently small.

Write $H=H_a$, $D=M'_a-cI$ and $R=J^{-1}=(I-HD)^{-1}$. For left derivatives on the branch we have
\[
            \dot A=R(E A-H E B),\qquad
       \dot Z= E Z-P_{\rm in}E M+P_{\rm in} M'_a\dot A .          \tag{7}
\]
For real skew-Hermitian $E$ this follows by differentiation. On complexification $E$ acts as $-E^t$ on the conjugate coordinates. If $\dot u$ contains a term $T(Eh)$ for a real-linear map $T$, its contribution to the normalized divergence of $\partial_{u v^\dagger/m}$ is
\[
             \operatorname{tr}_+(T)[v,h]+O(m^{-1})
\]
where $\operatorname{tr}_+$ is the complex trace divided by $m$ of the complex-linear part. Indeed for the derivative at $E=|i\rangle\langle j|$ the ordinary variation has entry $\delta_{si}h_j$ in coordinate $s$ and the conjugate variation $-\delta_{sj}\bar h_i$. The latter contributes only one bilinear form divided by $m^2$, hence the error by bounded operator norms and bounded normalized vector norms. The variation of the second column gives minus the conjugate coefficient with columns reversed. Scalar factors from Gram orthogonalization have first derivatives of size $O(1)$ and act along bounded-norm matrix directions, costing $O(1/m)$ in the normalized divergence. This proves the stated combination rule.

Here are the trace facts used in applying (7). In limits of vanishing tolerances, with the error convention in (6), $R$ has the trace effect of $I$ and $R H$ of zero when tested on the left against any one of the output multipliers $I,M'_a,D_{\rm vac}$. When tested against $P_{\rm in} M'_a$, the two limits are respectively
\[
                      (1-\alpha)c,\qquad (1-\alpha)c l_0 ,
       \qquad l_0=-a/(t+ac) .
\]
For justification remove the finite matched blocks as in Section 4 of field.md using bounded rank for the difference of inverses on their good event. On the complement approximate $R$ by fixed partial sums of $(H D)^i$ by stability.md with arbitrarily small operator error. At nonzero trace errors first center and then perturb back. The normalized traces in fixed words satisfy the alternating centered rule of Section 2 of stability.md also for $P_{\rm in}$ as an input multiplier carried by the same rotation. The imaginary part of $\operatorname{tr}_+$ vanishes in the limit for the words here. One way to check this is to restore full diagonal models up to bounded rank on both sides, as in Section 4 there. Output phase gauges make the site matrices real diagonal in the two quadratures, and the input multipliers are also real diagonal. Complex conjugation preserves their law under the random isometry, changing the sign of the imaginary part of the complex-linear trace. For the compression, first use the diagonalizing coordinates on the full space, then move the removed modes onto coordinate axes by a bounded-rank change. The bounded-rank errors have vanishing normalized trace. Fixed word traces concentrate by Haar concentration. For the real trace, expand $M'_a=cI+D$. For example in $P_{\rm in}D(H D)^i H$ the adjacent last $H$ and initial $P_{\rm in}$ can be combined by cyclicity, after which the centered rule gives zero. In $P_{\rm in}(H D)^i H$ with $i\ge1$ combine the two end input factors, leaving a word with centered output factors at both ends after removing any scalar input term. The centered rule again gives zero. For $i=0$ use the inactive multiplier $l_0$. The other words follow by the same centering, using the zero first moments of $H,D$ and the real trace mean $c$ of $M'_a$. This proves the trace facts with the required failure estimates by the inverse and fixed-word bounds in stability.md. These calculations also apply uniformly after any common phase rotation of the complementary isometry if desired, by a sufficiently fine fixed net in that phase and the inverse perturbation identity.

Thus the first-column contributions in (7) are $[v,\Lambda_u]$, and the second-column contributions are $-[\Lambda_v,u]$, up to arbitrarily small errors, where
\[
 \begin{array}{ll}
     \Lambda_A=A,\quad \Lambda_M=cA,\quad
     \Lambda_{V_0}=d A,\quad
     \Lambda_Z=Z-bB,\qquad b=(1-\alpha)t/(t+ac).
 \end{array}
\]
Use now limiting data, with $g=\ell/t=q/d$, $Z_0=[Z,Z]$ and $\gamma=1-q$. The needed Gram entries are
\[
 \begin{array}{lll}
    [A,A]=[A,M]=g,& [M,M]=g+z/t,& [A,Z]=-u_* Z_0,\\
    [Z,M]= Z_0=bz,& [V_0,A]=[V_0,V_0]=d\gamma g,&[V_0,M]=0,\\
    [Z,V_0]=-d\gamma Z_0(u_*+g/z),&&u_*=a/t .
 \end{array}
\]
The first three entries use the scalar law and $[C,Z]=0$. For the inactive norm use (4) of field.md with the inactive multiplier $1+c l_0$ for converting $B$ to $M$ and divide by $d$ for the unscaled norm. For $[V_0,V_0]$ use $\mathbb E[|A|^2 R_i]$. For $[Z,V_0]$ project $Z$ onto the orthogonal pair $A,M-A$, with squared norms divided by $m$ equal to $g,z/t$. Its remaining direction has zero limiting overlap with $V_0$ by the extra-column condition of packet.md. Substitution gives
\[
              [v,\Lambda_u]-[\Lambda_v,u]=-[M,u][v,C]
\]
for all listed pairs. For instance at the pivot the left side is $[V_0,Z]+bc[V_0,A]-d[A,Z]=-t Z_0[V_0,V_0]$. This proves (6) with the sign of (3), and completes (1).

The divergence result needs only the regular field and trial matched data. In particular it does not require the count alignment to order $1/m$. We use it below on a finite or polynomially growing grid.

