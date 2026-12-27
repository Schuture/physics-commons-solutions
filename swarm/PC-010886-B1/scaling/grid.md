# A joint series for a local temperature change and spin tests

**Proved.** The grid and the cancellation below come from [D. Goel, Proposition 4.2 and §§4.3–4.9, especially (4.6)–(4.8) and (4.13)](https://hexagonmath.org/pdf/2612.07009v1). We give a version uniform on **both** sides for a finite perturbation of the infinite lattice. It uses only (A1), (A1+), (A2), (A7) for the estimates. The two inequalities $2\ell+k>3$ and $\ell+3-p_+/2>3$ allow a simpler induction, with only two types of series. We also bound the near-diagonal error by a power, with no restriction on the order in the convergent series.

## J1. Statement

Fix finite $K,S>0$. Start with the infinite critical lattice. Change the couplings on bonds in $Q_{\lfloor KR\rfloor}$ by arbitrary real numbers bounded by $S/v_R$ in absolute value, keeping zero field. Denote the resulting law by $\mu$. This is a bounded local tilt at each $R$, and we take $R$ large enough to keep couplings positive. Include all bonds and sites in the box, called atoms. Put $O_e=B_e$, $O_x=\sigma_x$. With a variable $z_a$ at each atom set
\[
 V=\sum_a z_a O_a,\qquad
 L(z)=\log\mu(e^V)-\log\mu(e^V)|_{z_x=0\ \text{for sites}}.
\]
Write $L_{\mathbf i}$ for a Taylor coefficient indexed by a multiset of atoms (ordinary coefficients with factorial denominators). There are $\lambda_*,c,C>0$, independent of the perturbation and $R$, such that with radii $r_e=\lambda_*/v_R,\ r_x=\lambda_*/W_R$,
\[
 \sum_{\mathbf i}|L_{\mathbf i}|r^{\mathbf i}\le C,\qquad
 \sum_{\mathbf i\ \text{near}}|L_{\mathbf i}|r^{\mathbf i}
              \le C\eta^c\quad (0<\eta<1,\ R\ge1/\eta). \tag{J1}
\]
Here “near” means having two entries, counting repetitions, at max distance $\le\eta R$ (use the smallest distance between endpoints). Formal logarithms suffice. In particular no estimate of the variance of a thermal sum in units $v_R$ is required.

## J2. Shifted grids and integration on cells

Fix $1<u<\ell$ and $1<k<3$ reducing the exponent in (A7) if necessary. Put $w=3-p_+/2$, so $w>2$, and choose $u<w$. Choose $\rho_n=2^n$, $1\le n\le n_*$, with $\rho_{n_*}\asymp R$ sufficiently small compared with $R$ that (A2), (A7) apply locally up to this top scale. This is possible by $v_{\rho_{n_*}}/v_R\le C(\rho_{n_*}/R)^\ell$. For a shift modulo $\rho_{n_*}$ in each coordinate set
$\Gamma_n=\{x:\text{some coordinate agrees with the shift modulo }\rho_n\}$,
including $\Gamma_0=\mathbb Z^3$. The connected components off $\Gamma_n$ are open grid cells of scale $n$. Each has eight children at scale $n-1$ if $n>1$. An atom belongs to a cell if it contains a site of that cell. No bond belongs to two cells at one scale. Only finitely many cells with atoms are needed.

Use $m_n=1+n_*-n$ and $D_n(a)=\max(1,\operatorname{dist}_\infty(a,\Gamma_n))$. Until the last averaging step give atoms radii
\[
 r_{n,a}=\frac{\lambda}{N_a}\prod_{i=1}^n\theta_i(a),\qquad
 \theta_i(a)=\min\{1,(m_i^2D_i(a)/\rho_i)^3\},
 \quad N_e=v_R,\quad N_x=W_R .
\]
For any series with coefficients depending on spins use the norm $\|F\|_n=\sum_{\mathbf i}\sup|F_{\mathbf i}| r_n^{\mathbf i}$. This norm is submultiplicative, nonincreasing in $n$, and contracts under averaging the coefficients. All arguments can first be made for bounded total degrees and then passed to all degrees. Let $F^0$ denote the part with **no** site variable and $F^1$ the rest. At type 0 all coefficients below are even functions of spins by spin reversal. Define
\[
          M_n=(\rho_n/R)^u,\quad N_n=(\rho_n/R)^w,\qquad
                  G_n^0=M_n,\quad G_n^1=N_n .
\]
The subscript $n$ in $N_n$ here denotes a scale, distinct from the atom denominator $N_a$.

For a cell $P$ denote conditioning on its exterior by $\mu_P$ and centering under $\mu$ by a bar. Split the logarithm for the atoms in $P$ into its scalar and centered parts,
\[
     \log\mu_P(e^{V_P})=c_P+u_P,\qquad \mu u_P=0 .
\]
The boundary dependence is through the adjacent exterior sites. New atoms in $P$ are those in no child. Define
\[
 Y_P=V_P^{\rm new}+\sum_{Q\text{ child of }P}u_Q,\qquad
 E_P=\log\mu_P(e^{Y_P})-\mu_P Y_P .
\]
Then for the descendants $A$ of $P$, including $P$ itself,
\[
 \begin{aligned}
 u_P&=\sum_{a\in P} z_a\,\mu_P\overline{O_a}
                    +\sum_{A\subseteq P}\mu_P \overline{E_A},\\
 c_P&=\sum_{a\in P}z_a\,\mu O_a
                    +\sum_{A\subseteq P}\mu E_A . 
 \end{aligned}                                                   \tag{J2}
\]
Indeed, conditioning on $\Gamma_{n-1}$ and the exterior separates the children of $P$ at scale $n$. Their scalar terms add, the new atoms are then fixed, and averaging the remaining exponential gives the displayed logarithmic remainder. Split into mean and centered part and iterate by the tower property. Even if a bond reaches outside a cell its variable occurs just once. The nonlinear expression $E_P$ is a sum of terms with at least two factors of $Y_P$, majorized in norm by
\[
                 B(x)=-\log(2-e^x)-x,\qquad x=\|Y_P\|_n .
\]
Expand the exponential and the logarithm and take absolute series after removing the linear term. This majorant has nonnegative Taylor coefficients and bounded first and second derivatives for $0\le x\le1/4$. In particular a required factor of a specified type and another unrestricted factor cost at most a constant times their norm product. Two specified factors, in distinct occurrences of $Y_P$, have the analogous bound. This follows by marking slots in the series, using $B'(x)\le Cx$ and $B''(x)\le C$.

## J3. Prediction and the unmarked bounds

An atom in a scale-$n$ cell obeys
\[
   r_{n,a}\|\mu_P\overline{O_a}\|_\infty
         \le C\lambda m_n^6\rho_n^{-3} G_n^i                 \tag{J3}
\]
for type $i=0$ on a bond, $i=1$ on a site. Indeed the unweighted prediction costs $C d_D$ or $C\sqrt{g_D}$ at $D=D_n(a)$ by (A2) in a cube of comparable radius, using the bounded estimate at bounded $D$. Use $\theta_n(a)\le m_n^6(D/\rho_n)^3$ and (A1), (A1+).

If a type-$i$ series $F$ depends on spins only on the adjacent boundary of a scale-$j$ descendant $A$, and each monomial contains an atom in $A$, then
\[
 \|\mu_P\overline F\|_n
       \le C m_n^6 (\rho_j/\rho_n)^{k_i} \|F\|_j,\qquad k_0=k,\quad k_1=0.       \tag{J4}
\]
For $i=1$ use the trivial bound. For $i=0$ use evenness. At distance
$D'=\operatorname{dist}(A,P^c)+\rho_j$ the oscillation of an exterior prediction of each coefficient costs at most $C(\rho_j/D')^k$ times the supremum. If $D'\gg\rho_j$ this follows from (A7) in a concentric lattice cube of radius comparable to $D'$ inside $P$, enclosing the support well within an inner layer of radius $O(\rho_j)$. For an arbitrary outer assignment, an even inner test has the same conditional expectation as given its reversal orbit in that free cube. Sum the estimate for each inner orbit and use conditioning on the inner shell as in [R1](../response.md). Otherwise the bound is trivial. When $j<n$, the weight of the specified atom gains a factor at most $C m_n^6(D'/\rho_n)^3$. Since $k<3$, this gives (J4). For $j=n$ use the trivial bound. These estimates apply also after retaining just selected monomials.

For both types, for some fixed $A_0$ and sufficiently small $\lambda>0$,
\[
 \|u_P^i\|_n\le A_0\lambda m_n^6 G_n^i,\qquad
 \|E_P^i\|_n\le C A_0^2\lambda^2 m_n^{12} M_n G_n^i .          \tag{J5}
\]
Here is the induction. Assuming the first bound on children gives it up to a fixed factor for $Y_P^i$. At most $C\rho_n^2$ new atoms occur, each lying in $\Gamma_{n-1}$ when $n>1$. Their weight has the factor $\theta_{n-1}\le C m_n^6\rho_n^{-3}$. This suffices since $1/v_R\le C R^{-u}$ and $1/W_R\le C R^{-w}$. For $n=1$ only boundedly many atoms occur. As $N_n\le M_n$ and $\sup_n m_n^b M_n\le C_b$ for each fixed $b$, choose $\lambda$ small to make $\|Y_P\|_n\le1/4$. The majorant proves the second bound in (J5), since type 1 needs at least one factor of type 1. 

For the first bound at $n$, the linear terms of (J2) are handled by (J3). At scale $j\le n$ the sum of the remaining costs by (J4)–(J5), counting the $(\rho_n/\rho_j)^3$ descendants, is at most
\[
 C A_0^2\lambda^2 m_n^6 M_n G_n^i\,m_j^{12}
                   (\rho_j/\rho_n)^{b_i},
 \qquad b_0=2u+k-3>0,\quad b_1=u+w-3>0 .                      \tag{J6}
\]
The sum of $m_j^{12}2^{-b_i(n-j)}$ is at most $C m_n^{12}$. Thus these terms fit by taking $A_0$ large and then $\lambda$ small. This proves (J5).


## J4. A mark and a collision

Fix a scale $\nu$ and put
$\delta_j=\min(1,\rho_\nu/\rho_j)$. First mark one cell $P_0$ of scale $\nu$. For a cell of scale $j\ge\nu$, retain monomials containing at least one atom in $P_0$. Then **both** bounds in (J5) hold with an additional factor $\delta_j^3$ and possibly enlarged fixed constants. Disjoint cells give zero.

To check the induction, at $j=\nu$ take the unmarked bounds. Above that scale only the ancestor of the marked cell can contribute at each scale. Its new atoms cannot be in the marked cell, so a marked $Y$ has the bound on the marked child with only a fixed factor for neighbouring scales. For $E$ require a marked factor. If type 1 is required as well, the mark and type can be on the same or on different factors. The majorant in J2 gives the claimed bound for $E$ in either case. In (J2) only $C\rho_\nu^3$ linear terms are marked in a scale-$n$ ancestor. At scales $j\le\nu$ use the unmarked bound for $E$ with at most $(\rho_\nu/\rho_j)^3$ descendants instead of $(\rho_n/\rho_j)^3$. For $j>\nu$ only one cell contributes, with factor $\delta_j^3$. Thus (J6) gains $\delta_n^3$ throughout. To track constants, take the target constant in the marked $u$ bound to be $A_1\ge A_0$. The marked $E$ costs a constant times $A_0 A_1$ in place of $A_0^2$. Enlarge $A_1$ for the linear bound and then decrease $\lambda$ in the summation as before.

Next retain monomials with two atoms, counting multiplicity, in **some common** scale-$\nu$ cell. Call them colliding. For any
\[
                 0<\tau<\min(3,b_0,b_1)
\]
both bounds in (J5) for the colliding part hold with an additional $\delta_j^\tau$ and fixed constants. Indeed below and at $\nu$ take (J5). Above it, a collision in a nonlinear term either lies in one occurrence of $Y$ or has a mark in each of two distinct occurrences for the same $P_0$. In the first case use induction on the child, since the new terms in $Y$ are linear. In the second case sum the two marked costs over at most $\delta_j^{-3}$ such cells. This yields $\delta_j^3\le\delta_j^\tau$. If type 1 is required, one of the two marked factors may be of type 1, or require a further factor of type 1. The latter bound is no larger up to a fixed factor, since $\lambda m_j^6 M_j$ is bounded and $B$ also has bounded third derivative there. Thus for a target $A_2$ for the colliding $u$, the corresponding $E$ bound costs a constant times $A_0 A_2 + A_1^2$ with $A_0,A_1$ fixed. The linear terms of (J2) do not collide. In (J6) sum with
\[
        \delta_j^\tau\le \delta_n^\tau (\rho_n/\rho_j)^\tau ;
\]
the geometric sum still converges by the choice of $\tau$. Fix $A_2$ sufficiently large and then $\lambda$ small. This closes the induction, with no dependence on $\nu$.

## J5. Last integration and averaging over the shift

Let $T$ sum the $u_P$ at the top scale and the remaining linear terms in $V$ on $\Gamma_{n_*}$. There are $O_{K,S}(1)$ top cells. The at most $C R^2$ remaining atoms each receive a factor $O(R^{-3})$ from $\theta_{n_*}$. In the norm of the top scale, $T$ has size at most $C\lambda$, its part marked in any one $P_0$ at most $C\lambda\delta_{n_*}^3$, and its colliding part at most $C\lambda\delta_{n_*}^\tau$. The linear terms on $\Gamma_{n_*}$ have no such mark. By independence conditional on $\Gamma_{n_*}$,
\[
   L=\sum_{P\ \text{all scales}}\mu(E_P^1)
                     +\log\mu(e^T)-\log\mu(e^{T^0}).          \tag{J7}
\]
All the possibly large pure bond constants cancel by (J2), and the linear spin means are zero. The norm of the scalar sum is bounded by
$C\sum_{j\le n_*} m_j^{12}(\rho_j/R)^{u+w-3}\le C$.
With collisions the same expression gains $\delta_{n_*}^\tau$ after summing. The logarithms satisfy the same unmarked and colliding bounds using the expansion of J2 with its linear term included. For collisions split into one colliding factor or two marks in a common cell as in J4, now with at most $C\delta_{n_*}^{-3}$ cells in the box. Thus the weighted norm of $L$ is bounded uniformly for every shift, and for its colliding part the bound is $C(\rho_\nu/R)^\tau$.

For a uniform shift and one atom, $\Pr(D_j(a)<y)\le 12y/\rho_j$ by counting residues, with zero probability for $y\le1$. In fact a unit bond excludes at most $2\lceil y\rceil$ residues in each coordinate, since the coordinates of its endpoints differ by at most one. Consequently
\[
   \mathbb E_{\rm shift}\log(1/\theta_j(a))\le36/m_j^2,
   \qquad
   \sum_j\mathbb E_{\rm shift}\log(1/\theta_j(a))\le 60 .
\]
Integrate the tail at $y=\rho_j e^{-s}/m_j^2$ for the first estimate, and use $36\sum_{m\ge1}m^{-2}<60$. Jensen therefore removes the weights at a cost at most $e^{60}$ per atom. For the near part of (J1), for sufficiently small $\eta$ choose $\sqrt\eta R\le\rho_\nu<2\sqrt\eta R$ (decrease the threshold depending on $n_*$'s fixed ratio to $R$). For each near monomial choose one close pair. The event that both are in a common cell at this scale has probability at least $1-C(\eta R+3)/\rho_\nu\ge1/2$, since the grid need only avoid their bounding box. On this event conditional Jensen costs at most $e^{120}$ per atom, and the monomial is colliding. Average the colliding bound over shifts. The coefficients of $L$ do not depend on the shift. This proves (J1) with, for instance, $\lambda_*=\lambda e^{-120}$ and $c=\tau/2$. The remaining $\eta$ use the unmarked bound.

## J6. Localized scaling

For a fixed bounded box $D$ and real $s$, put couplings $\beta_c+s/v_R$ on its lattice bonds and leave the other couplings critical. Denote this measure by $\mu_{R,s,D}$. A bond is included when both its endpoints divided by $R$ are in $D$. For a bounded compactly supported Riemann-integrable function $f$ set $X_R(f)=\sum_x f(x/R)\sigma_x/W_R$. Then
\[
         \mu_{R,s,D}\!\left(\exp\sum_{i=1}^m t_i X_R(f_i)\right)
                                 \quad\text{has a limit}.       \tag{J8}
\]
The convergence is uniform for real $s$ in compact sets and complex $t_i$ in compact sets, with convergence of all spin moments. Each limiting spin moment is real analytic in $s$.

Here are the details. At $s=0$, substitute a common bond variable $z/v_R$ on $D$ and the linear combination of the spin tests in $L$. At each fixed degree (J1) bounds the contribution of close positions by $C_{\rm degree}\eta^c$. Away from these, the coefficient is a sum of mixed cumulants in the normalized spin and bond variables of (V4), each entry with the additional Riemann weight $R^{-3}$. Indeed a derivative of a log moment generating function gives the joint cumulant by its defining series. Terms without a spin are absent. At degree at least two one can center each bond since adding constants affects only linear terms. Mixed cumulants are finite sums of products of sublist expectations, with fixed factorial coefficients. By (V6) the integrands away from collisions tend uniformly to continuous functions before applying the bounded deterministic tests. For bonds sum the three positive orientations. Replacing the minimum distance by the distance of initial endpoints changes the exclusion by a layer of width $O(1/R)$ in scaled coordinates, which has vanishing relative volume. Thus the sums outside the cutoff converge by Riemann integration. Let $\eta\downarrow0$ to obtain convergence at each coefficient.

At every real $s$ in a compact interval the same substitution in the shifted law gives the joint Taylor series for the log spin transform in a perturbation of $s$ and in the spin parameters. The polydisc of bounded absolute norm has a common positive radius by (J1). This is a genuine local Taylor series since the finite perturbation is a quotient of finite exponential sums with positive real normalization. The germ extends throughout the small polydisc by its series, agreeing along real parameters by uniqueness. Exponentiation and extraction of any fixed spin moment yield locally bounded analytic functions on a common complex neighbourhood of the real interval. Their analytic extensions agree on overlapping discs by agreement on real intervals. Convergence of the coefficients at zero therefore gives convergence throughout, uniformly on compact subsets. Equivalently, repeatedly extract on a countable cover of smaller discs using the coefficient bounds and identify the limit by uniqueness of analytic continuation. 

Finally, on any such real interval, $\mu$ has uniformly bounded even moments of each spin smear in absolute-value test units by Gaussian moments. Indeed for two sites at distance $l$ use disjoint conditioning cubes of radius a small multiple of $\min(l,R)$ and (A2) to bound the pair by $C g_{\min(l,R)}$, with the trivial bound for a repeated site. Sum with (A1+), then use Wick domination in the zero-field law. The latter follows by taking finite free exhaustion with the localized perturbation. This Gaussian bound sums the spin Taylor series for arbitrary fixed $t_i$, proving (J8).

**Computer-assisted (certified) on a chain and numerical for weights.** [grid.py](../tests/grid.py) and [output](../tests/grid.txt) check the log recursion and cancellation exactly through degree five with nonconstant bond and spin coefficients. They also test the shift averaging including repeated labels and the summation in (J6) with a collision factor.

