# Level counts, mean velocities and a dilute limit

**Proved.** This section gives results for the separated-site model (F1) of [Theorem S](fractional.md), with its bounds on the material and its background gap. We will specify where the smallness test (F2) is needed. In particular the *expected* Thouless number used for the numerical study admits a window-uniform exponential upper bound under that test. This addresses a limitation of inferring a transport scaling law from eigenfunction tails alone.

Use tori of side $P=AN$ with $N$ sites along each axis, $P\ge3$, and an arbitrary twist $\theta$ in **cycles**. All constants below are uniform in $N,\theta$ and $f\in J$. Recall that $e_i$ is the activation indicator, of mean $p$, $t_i$ is uniform on $[0,1]$, and the dielectric added at the site is $e_i t_i v_i$ with $0\le v_i\le V$. Write $n_P(I)$ for the number of positive frequencies in an open interval $I\subset J^\circ$. Use (1), (9)–(11), (18) of [Theorem L](localization.md) and (F5)–(F15) of Theorem S. All the finite-box proofs there work at each fixed twist for the full torus. In particular the reference gap holds at every twist, the count and the local low-mode tests are unchanged, and exponential conjugation uses real periodic distance functions. Local boxes lying inside the torus use their own untwisted identifications in probabilistic tests, as in [(20)](twist.md).

## 1. A count proportional to volume and interval length

For any $0\le p\le1$, **without (F2)**, there exists a finite constant $C$ depending only on $A,w,V,F,d$ such that
$$
      P^{-3}\mathbb E n_P(I)\ \le C p |I|,
      \qquad \mathcal N(I)\le C p |I|.                              \tag{D1}
$$
The second estimate is on the infinite volume measure defined as in (F4). Thus where (F4) or (S2) supplies a lower bound, the bulk spectral measure per volume has a Lebesgue density bounded above and bounded away from zero almost everywhere on that interval. This concerns the averaged density. Almost every individual spectral measure on the localization interval is atomic.

**Two-site averaging.** Fix the activation set, regular $f$ in the sense of almost sure invertibility at that fixed value by (11), and two distinct active indices $j,k$. The matrix elements of the inverse $Z$ of (F6) satisfy
$$
          \mathbb E_t|\langle u,Z_{jk} v\rangle|^s
                         \le 2 C_s\|u\|^s\|v\|^s.                    \tag{D2}
$$
Here $s=3/4$ as in (F2). For $j=k$ use (F8) with $C_s$. For $j\ne k$ condition on the other variables. The block on the two remaining sites is the inverse of $\operatorname{diag}(\eta_j,\eta_k)-L$, where $L$ is bounded self-adjoint independent of the two variables by elimination as in (F7). In either ordering, set $r=\min(\eta_j,\eta_k)$ and $u'=|\eta_j-\eta_k|$. The density in this region is $r^{-2}(r+u')^{-2}$ on $r\ge1,u'\ge0$, at most $r^{-2}(1+u')^{-2}$. For almost every $u'$ the operator to invert has the form $rI-L_{u'}$, invertible for a.e. $r\ge1$ by Fubini and positivity of the density. Apply (F8) with the two vectors embedded in the two-site space, then integrate $(1+u')^{-2}$. Addition of the two orderings gives (D2). This proof is uniform over the choice of remaining sites. No norm averaging of an unbounded-rank random block is involved.

**A diagonal count bound.** The on-site block $K_{ii}=f U_i G_0 U_i^*$ of (F6) satisfies
$$
 K_{ii}\le H_i+\tfrac18 I,\qquad H_i\ge0,\qquad
 \operatorname{tr}H_i\le T_0=\frac{F V}{4d}\,2 A^3 C_{16F},          \tag{D3}
$$
where $C_{16F}$ is (18) with upper frequency $16F$. Indeed after the two factors $W_*^{-1/2}$ the multiplier is $f/(T_*-f)$. On electric inputs the sign symmetry of (1) replaces it by its even part $f^2/(x^2-f^2)$ on spectral values $x$. Its contribution for $|x|<f$ is nonpositive, and the contribution for $|x|>16F$ after multiplication by the two site factors costs at most $16/255<1/8$. On $f<|x|\le16F$ the multiplier is at most $F/(4d)$ by the gap. Keep this last positive part in $H_i$ and apply (18) to the two signs on the site cube, using $W_*\ge I$. For $P=3$ or for local restrictions across twisted faces, use a translated fundamental domain at the cutoff in (18). A local field may always be lifted to the required cube. This proves (D3).

**Counting crossings through one mark.** Condition on activation with site $i$ active, and let $B$ denote the other active sites. Use (F7) for $L_i=K_{ii}+R_i$ with $R_i=K_{iB}Z_B K_{Bi}$. This is a compact correction by (F9). There is a finite constant
$$
 W_0=\sup_{P,\theta,f,i}\sum_{j\ne i}W_{ij}<\infty
$$
by the shell sum (F9), without using $p$ or (F2). Here we use the **actual** singular-value sums of (F9), upper bounded by its right side. By singular expansions of both outside factors, $R_i$ is a sum of rank-one terms $a_l u_l v_l^*$ with unit vectors, satisfying
$$
     \mathbb E_t\sum_l |a_l|^s\le 2 C_s W_0^2 .                        \tag{D4}
$$
Indeed for a term from sites $j,k$ the coefficient is the product of the two singular values and the intervening matrix element of $(Z_B)_{jk}$. Apply (D2) to the deterministic singular vectors. Sums are absolutely convergent almost surely by the finite $s$-sum, and they give the stated block by norm convergence of the singular expansions. These estimates at fixed parameters may use any singular bases. Alternatively all sums of singular powers are measurable from the ordered approximation numbers, obtained by countably dense finite-rank tests on a separable Hilbert space.

For $n_i=\dim 1_{[1,\infty)}(L_i)$ one has
$$
             n_i\le 2T_0+3\sum_l |a_l|^s.                           \tag{D5}
$$
To prove this take any finite-dimensional trial in this spectral subspace. Impose orthogonality to the ranges of the terms with $|a_l|>1$, at cost at most $\sum |a_l|^s$ dimensions. Trace on the remaining $n'$ dimensions gives
$n'\le T_0+n'/8+\sum_{|a_l|\le1}|a_l|$
by (D3) and Cauchy–Schwarz on each rank-one term. This proves (D5). The same reasoning with threshold $1/2$ also proves finiteness of that spectral subspace. In particular these high spectral values are eigenvalues of finite multiplicity.

By (F6)–(F7), almost surely in the other marks, all $t_i\in(0,1]$ putting $f$ in the spectrum correspond to eigenvalues $1/t_i$ of $L_i$, with equal kernel dimension by elimination. The deleted-site pencil is invertible at $f$. Thus the number of crossings with multiplicity is at most $n_i$. For an explicit measurable count, use the number of ordered levels with $f_j(1)\le f< f_j(0)$ at fixed other variables. A plateau at $f$ is impossible here since there are only finitely many admissible values of $t_i$. For each crossing the level at $t_i=0$ is above $f$ by monotonicity and invertibility there. This also shows directly why the count bounds the response integrated over that coordinate.

**Integration.** For any nonnegative Borel $h(f)$ that can depend on all variables other than $t_i$, and each ordered positive frequency, we have
$$
 \int_0^1(-\partial_i f_j)1_I(f_j)h(f_j)\,dt_i
       =\int_{I\cap[f_j(1),f_j(0)]} h(f)\,df .                       \tag{D6}
$$
The levels are nonincreasing and Lipschitz by relative form comparison. For interval indicators the identity follows by clipping and the fundamental theorem for Lipschitz functions, then by measure uniqueness for all such $h$. Sum over ranks (a deterministic finite cutoff suffices by (9)). Integrating over other marks, (D5) bounds the right side for $h=1$ by $(2T_0+6 C_s W_0^2)|I|$. At almost every parameter, summing the partial decreases over sites and the indices of any cluster at $f\in I$ gives at least
$$
      v\cdot\text{multiplicity},\qquad v=d^3/(1024F^2),
$$
by (10) for the active profiles. At multiple eigenvalues use the trace argument in Theorem D, Section 6, since the trace of the response form is independent of the chosen basis of the cluster. Every site is active with probability $p$. This proves (D1) with
$C=(2T_0+6C_sW_0^2)/(A^3 v)$.
The limit follows by uniform trace convergence for continuous filters on $J^\circ$ in the sense of Section 7 of Theorem D (the error of the finite-rank approximation is uniform in the volumes), then increasing continuous approximation on $I$. No ergodic convergence rate is required. The measure bounds on open intervals imply domination on Borel sets by open coverings and regularity, hence the density assertion by the usual measure representation, or differentiate the Lipschitz cumulative count.

## 2. The mean Thouless number at any frequency resolution

Assume **(F2)** for this section. Let $A_l=\partial_{\theta_l}T(\theta)$ on the periodic representation, a bounded self-adjoint perturbation of norm at most $1/P$. At a positive eigenfrequency $f$ let $\Pi_f$ be its weighted eigenspace projection and put
$$
 \nu(f)=\left(\sum_{l=1}^3\|\Pi_f A_l\Pi_f\|^2\right)^{1/2},
 \qquad
 \overline g(P,I)=\frac{1}{2\pi\sqrt3\, |I|}
       \mathbb E\sum_{f_j\in I}\nu(f_j).                             \tag{D7}
$$
At simple levels $\nu$ is the Euclidean norm of the twist gradient by the tested eigenvector identity of (20). With multiplicity this definition bounds the coordinate velocities without assuming differentiability at crossings. It is measurable by the contour argument in (20), or by taking continuous approximate spectral indicators about each measured level. The sum counts multiplicity. The factor $2\pi$ converts cycles to radians and $\sqrt3$ makes this the root mean square over axes at each level. This is the spectral-count-weighted mean velocity times $\mathbb E n_P(I)/|I|$, the inverse of an ensemble mean spacing. It is defined by the sum also when some individual samples have empty windows.

There is a finite $C'$ independent of $p$ satisfying (F2), $P,\theta,I$ such that
$$
             \overline g(P,I)\ \le C' p P^{16}e^{-\alpha P/24}.
                                                                         \tag{D8}
$$
In particular the bound is uniform even for shrinking intervals. It holds for the frequency density almost everywhere by differentiation. A fixed-frequency version for the tagged estimator is given below. All estimates are asymptotic upper bounds. Neither the onset size nor a fitted decay constant from small system sizes is implied.

For $N\ge16$ fix a site $i$. In each coordinate take the layer of $A$-cells with index opposite $i$ (add $\lfloor N/2\rfloor$ modulo $N$), and in it a single layer of conventional unit cells perpendicular to that axis. Test at most $3N^2$ local boxes centered on the $A$-cells of these layers, of index radius $r=\lfloor N/8\rfloor\ge N/16$. **None contains $i$.** They use their own periodic conditions. Call the cuts good at a fixed $f\in J$ when every test is regular with bound $e^{-\alpha Ar/3}$ as in Section 5 of Theorem S.

At each fixed $f$ the probability of a bad cut is at most
$$
               C_1 P^{11} e^{-3\alpha P/64} .                        \tag{D9}
$$
Here and below constants with subscripts are finite and independent of the same parameters as $C'$. At a single tested box apply (F15) and Markov, summing over at most $P^3$ cells of its shell. The weighted resolvent costs at most 16 times the unweighted pencil norm and the volume factor in (F15) costs at most $P^6$. The exponent is $-(1-s/3)\alpha Ar\le-3\alpha P/64$. Union over the boxes proves (D9). The constants in (F15) may be used uniformly by $\Lambda\le1/2$, $p\le1$, and the deterministic bound on the number of available sites. The event and probability are independent of $e_i,t_i$. Dependence among different cuts is immaterial.

At a good cut and an eigenfrequency $f$ of the full torus, every normalized eigenvector has norm at most $e^{-\alpha Ar/3}$ on each tested central cell by (15). A twist on the full torus is removed by the local scalar gauge on the test. Move the twist derivatives, one component at a time, to the unit layers on these cuts. The expectation in each eigenvector is unchanged by the periodic gauge argument of (20). Each component multiplier there has norm at most one and is supported on its layer. Therefore for **every** eigenvector at this frequency
$$
     \nu(f)\le\sqrt3 P^2 e^{-2\alpha Ar/3}
                     \le\sqrt3 P^2 e^{-\alpha P/24}.
$$
Indeed the norm of a self-adjoint eigenspace compression is the supremum of the absolute diagonal elements over unit vectors. At a bad cut retain the elementary $\nu(f)\le\sqrt3/P$. Write $h_i(f)$ for these two upper bounds chosen according to the test, defined whether or not the full torus has $f$ as an eigenfrequency.

Multiply the cluster response lower bound before (D6) was summed by $\nu(f)$. On the upper side use the separate bounds $h_i$ in the nonnegative terms of this sum over active $i$. The key is that the upper bounds depend on $f$ and the other variables only. Integrate (D6) with $h=h_i$. Even replacing the number of eligible ranks on the right by $C_2 P^3$ deterministically, (D9) gives
$$
 v\,\mathbb E\sum_{j:f_j\in I}\nu(f_j)
 \le p N^3 C_2 P^3 |I|\sqrt3
      \left(P^2 e^{-\alpha P/24}+C_1 P^{10} e^{-3\alpha P/64}\right).
$$
This proves (D8) since $3/64>1/24$. For the finitely many smaller sides enlarge the constant using (D1) and the elementary velocity bound. No independence between an eigenfrequency and a box in its own sample was assumed. A high-probability estimate on all levels alone would have left an error not proportional to the width of $I$.

## 3. Tagged spectral averaging at a fixed frequency

This explains the particular estimator in the transport study. Use the whole active-site column $U$ of (F6), and $K=fUG_0 U^*$ on the active set. The twist is in the periodic representation. At a level $f$ the maps
$$
      a_i=t_i U_i\Psi,\qquad
      \Psi=fG_0 U^* a
$$
identify the joint eigenspace with the kernel of $\operatorname{diag}(\eta_i)-K$, $\eta_i=1/t_i$, ignoring zero marks of probability zero. The use of $a$ for the vector in this section is local. Normalize $\|a\|=1$ in the ordinary sum of the site spaces. Write
$$
    A(a)=\langle a,K_f a\rangle,\qquad b_l(a)=\langle a,K_{\theta_l}a\rangle,
$$
where subscripts denote derivatives. Then
$$
 A(a)=\|\Psi\|_W^2/f>0,\qquad b_l(a)=-\langle\Psi,W A_l\Psi\rangle/f .
                                                                         \tag{D10}
$$
In the first equation, differentiating $f G_0$ gives $G_0+fG_0 W_* G_0$. The first term contributes $f^{-1}\sum_i\eta_i\|a_i\|^2=f^{-1}\sum_i t_i\|U_i\Psi\|^2$ by the kernel equation, and the second contributes $f^{-1}\|\Psi\|_*^2$. For the twist use the derivative of the inverse with $(D-fW_*)_{\theta_l}=W A_l$. This also proves
$$
    A(a)\le A_{\max}:= V\big((4d)^{-1}+ F(4d)^{-2}\big)
$$
by the weighted resolvent and $\|U\|\le\sqrt V$. Additional smooth changes of phase convention on the site space leave the restricted derivative expressions unchanged if they commute with $\operatorname{diag}(\eta_i)$. The extra commutator has zero compression by the kernel equation.

At simple levels the two derivatives of the level are
$$
        -\partial_i f=\|a_i\|^2/(t_i^2 A(a)),
          \qquad \partial_{\theta_l} f=-b_l(a)/A(a).                \tag{D11}
$$
These follow at once by the tested pencil identity of (10) for $v_i$ and its analogue for a twist in (20). Thus the masses $\|a_i\|^2$, which sum to one, give an averaging rule **without a small denominator from a weakly visited site**. Integrate out $t_i$ on each crossing. In the resulting sum at fixed $f$, the tag contributes $A(a)/\eta_i^2$ for the count and $\|b(a)\|/\eta_i^2$ for the sum of velocities.

Here is a precise version also at degeneracies. Given $i$ active and all other variables, solve for all $t_i\in(0,1)$ giving frequency $f$, by the eigenvalues of $L_i$ in (F7) greater than one. For each crossing take any orthonormal basis $a$ of **the full site kernel** constructed above. Form
$$
   Y_i(f)=\sum_{\text{crossings}}\sum_a t_i^2 A(a),\qquad
   Z_i(f)=\sum_{\text{crossings}}\nu(f)\sum_a t_i^2 A(a) .             \tag{D12}
$$
Here $\nu(f)$ refers to that crossing. Sums are zero when no crossing occurs. Exceptional cases where the deleted-site resolvent fails may be set to zero. The total expected density functions are
$$
       Y_P(f)=p\sum_i\mathbb E_{-i}Y_i(f),\qquad
       Z_P(f)=p\sum_i\mathbb E_{-i}Z_i(f) .
$$
The expectation is over all sites other than $i$. For any open $I\subset J^\circ$,
$$
 \int_I Y_P(f)\,df=\mathbb E n_P(I),\qquad
 \int_I Z_P(f)\,df=2\pi\sqrt3\,|I|\,\overline g(P,I).
                                                                         \tag{D13}
$$
Moreover, (D1) for $Y_P/P^3$ and (D8) for $Z_P/(2\pi\sqrt3)$ hold with suitably enlarged constants in density form **at every fixed $f\in J^\circ$** for these definitions, regardless of possible exceptional sets when differentiating an integrated measure.

To prove the identities, fix any activation pattern. At almost every parameter all the relevant ordered levels have partial derivatives in all coordinates by the Lipschitz property and Fubini. Within a cluster all such derivatives in a given coordinate agree, since adjacent differences are nonnegative and vanish there. Also the form $f\langle U_i\Psi,U_i\Psi\rangle$ is then $-\partial_i f$ times the mass form on the whole cluster. For detail, along a sequence of increments take convergent subsequences of the corresponding orthonormal eigenbases of the cluster as in (10). Test their equations against **every** original eigenvector at $f$. This shows that the limiting basis diagonalizes the response form with the partial decreases on its diagonal. Since these are equal the form is scalar. In particular $A(a)$ is constant on that cluster's site unit sphere, since
$$
             1=\sum_i t_i^2\|U_i\Psi\|^2
                      = A(a)\sum_i t_i^2(-\partial_i f).
$$
Thus one may insert this sum as a partition of one in each level count, including a factor $\nu(f)$ for the velocity count.

In (D6) on each monotone line allow the extra weight $t_i^2 A(a)$, taking the average of $A(a)$ over a site orthonormal basis at general parameters. This average is a trace divided by dimension. It is measurable, using the eigenspace projection and the inverse of the finite-dimensional positive Gram matrix of the source map in (D10). For instance a measurable basis is obtained by projecting a countable dense list and orthonormalizing the first independent vectors. To justify the substitution with a parameter-dependent weight, nonunique inverse values of one monotone level correspond to constant intervals, at most countably many values. On their preimages its derivative vanishes a.e. The inverse elsewhere is measurable by monotonicity (one may take the leftmost preimage). Thus the weight for that rank may be read as a function of frequency and the fixed other parameters in (D6), evaluating at the inverse. The exceptional deleted spectra have zero frequency measure for each such torus. This proves (D13) by summing and integrating, including the multiplicity convention. For the pointwise bounds, $Y_i(f)\le A_{\max}n_i$ where the count uses (D5), and $Z_i(f)\le A_{\max} C_2 P^3 h_i(f)$ by (9) and Section 2. Taking expectations gives the assertions. This argument does not assume simplicity of the random Maxwell spectrum.

For the ellipsoids the code uses $u_i=8t_i$ uniform on $[0,8]$ and factors only $\sqrt{\psi}$ out of the material. The site matrix, its derivatives and $\eta_i$ in that convention are divided by eight. Hence the count and velocity summands at simple levels in the code convention are respectively
$$
 \frac{A_{\rm code}}{8\eta_{\rm code}^2},\qquad
 \frac{\|b_{\rm code}\|}{8\eta_{\rm code}^2}.
$$
Use a single tagged site by translation invariance, multiplying its averages by $pP^3$ since $A=1$ for that model. Equations (D10)–(D13) are also exact finite-matrix identities for the analogous discretized pencil wherever the background inverse exists and the indicated crossings are simple. The continuum smallness estimates are separate from these algebraic identities.

## 4. Dilute expansion with a remainder uniform in volume

There is also a comparison with a true one-impurity quantity. For $f\in J$ let
$$
       M_P(f)=\sum_{\lambda>1}\left(1-\frac1\lambda\right),
       \qquad \lambda\in\sigma(K_{ii}(f))
$$
counting multiplicities of the clean on-site operator. Translation invariance makes the choice of site immaterial. $M_\infty$ uses the infinite-volume on-site block. For $I=(f_1,f_2)\subset J^\circ$, with both ends in $J$, and any $p\in[0,1]$,
$$
 \left|P^{-3}\mathbb E n_P(I)-
        \frac{p}{A^3}\big(M_P(f_2)-M_P(f_1)\big)\right|
              \le C_3\, p^2/A^3 .                                   \tag{D14}
$$
The same bound holds with $\mathcal N(I)$ and $M_\infty$. This estimate concerns integrated spectral counts. Its error does not include an interval-length factor. In particular it cannot be differentiated to infer an $O(p^2)$ error on a pointwise density.

For proof take the positive index $n(f)$ of $K_{\mathcal A}(f)-\operatorname{diag}\eta$ on all active sites. It is finite, and zero when present as an eigenvalue is isolated and of finite multiplicity. Indeed the diagonal blocks are bounded above by a finite-rank term minus $7/8$ after subtracting $\eta$, by (D3), and the off-diagonal blocks are compact. Approximating the latter in norm by finite rank bounds the dimension of the entire spectral subspace above $-1/4$. As $f$ varies through the gap the family is norm differentiable and nondecreasing in form order by the even multiplier in (D3). At a zero the derivative on the kernel is positive definite by (D10). The index therefore jumps up by the kernel dimension on passage through this value. One elementary verification uses a small contour about zero and the converging eigenvector test as in (20). Difference quotients of the small eigenvalues have all limit points bounded below by the strictly positive least derivative on the kernel unit sphere. There are finitely many such crossings by the torus count (9), and they coincide with the torus levels with equal multiplicity by (F6). At fixed endpoints no crossing occurs almost surely by (11). Hence $n_P(I)=n(f_2)-n(f_1)$ almost surely. With all off-diagonal entries omitted, the expected index at one endpoint is $N^3p M_P(f)$ by direct integration of the independent densities $\eta_i^{-2}$ on $[1,\infty)$.

At the fixed endpoint let $c_{ij}=(1+\rho(i,j))^{-6}/100$ for distinct sites. The full row sum is at most
$26\sum_{r\ge1}(r+1)^{-4}/100<1/4$, by integration from one. Split each active off-diagonal block at singular value $c_{ij}$, treating a pair and its adjoint together. The sum of the larger pieces has rank at most $\sum_{i\ne j\ {\rm active}}W_{ij}/c_{ij}^s$ over ordered pairs and changes the index by at most that number, by imposing its kernel on a positive trial space in either direction. The remaining links in absolute form are bounded by the site diagonal with entries $r_i=\sum_{j\ne i\ {\rm active}} c_{ij}$. This follows by twice the product of norms being bounded by the sum of their squares. Thus the further change of index in absolute value costs at most the number of diagonal eigenvalues $\lambda$ with $|\lambda-\eta_i|\le r_i$ at their respective sites. Only $\lambda>3/4$ can contribute, at most $2 T_0$ per site by (D3). Conditioned on activation, the expected cost at $i$ is at most $4T_0 r_i$ by the bounded density. Both error sums run over pairs of **distinct** active sites. This proves (D14) with
$$
       C_3=2\sup_{P,\theta,f,i}\sum_{j\ne i}
                (W_{ij}/c_{ij}^s+4 T_0 c_{ij})<\infty
$$
by (F9).

To pass to infinite volume, identify the on-site space in a local gauge. Its block on the torus converges in norm to the infinite one, uniformly in $f$. Indeed sum the translated clean resolvent responses of a source on this site with their unit twist phases, as in [the single-defect test, Section 5](../cert/single.md). The exponential bound before (F10) costs at most $B_* e^{-\gamma(Pr-w)}$ per image at index distance $r$ and the shell sum converges. Local convergence of fields and the distributional equation give the required torus solution. This argument uses the gap estimate, with no computer input. By (D3) the number of eigenvalues above $1/2$ is uniformly bounded. A slightly enlarged threshold, e.g. $2/3$, has the same uniform finiteness in the limit by norm approximation. By the elementary variational characterization of the top levels (take the supremum of the infimum over finite-dimensional subspaces), values above this threshold change by at most the norm error when matched in order, allowing a small threshold margin. Hence $M_P\to M_\infty$, since $(1-1/\lambda)_+$ on $\lambda\ge2/3$ is Lipschitz and vanishes up to one. The proof of (D1) gives convergence of expectations against continuous filters. Its interval bound, also valid on any slightly extended interval still in the gap with decreased clearance, gives convergence on intervals by approximating at both ends. This finishes (D14).

**Numerical.** [spectral_average.py](../code/spectral_average.py) and [its output](../data/spectral_average.log) check finite-dimensional moment, index and crossing estimates, the velocity and Jacobian laws, and the cut exponents. The tests use artificial matrices. The physical grid experiments are separate.
