# 4I. A fixed law with any prescribed even leading order above four

**Proved.** For each integer $r\ge3$ and either points or layers one can choose an exactly stealthy stationary ergodic law, **independent of the strength sent to zero**, with a positive leading term of order $2r$ in a subinterval of the first-order protected band. In particular the quartic coefficient can vanish throughout an interval in a genuinely random law without all higher orders vanishing. The example is separate from the exact controlled band of 4H. Here we use finite Taylor coefficients to construct the *law*, then estimate the true Lyapunov exponent after the infinite-length limit.

Use $m=2r$ positions in a unit cell, spacing parameter $d=1/(3m)$, $b=0$ for points or any fixed $0<b\le d/2$. Use (2.1) with the new decorated comb, writing $W$ for the integrated strength in both cases. In the slab case $W=-b\lambda k^2$. There are $K>0$ and an interval $I$ with closure inside $(0,K/2)$ on which
$$
     \boxed{\displaystyle
       \gamma(k^2)=\frac{|W|^{2r}}2
                  \big(\mathcal S_{b_*(2k)}(2k)+o(1)\big),
               \qquad \mathcal S_{b_*(t)}(t)\ge a^2/12 .}       \tag{4I.1}
$$
The error is uniform on $I$, and $a>0$ is the input half-width. The coefficient $b_*(t)$ below is a bounded rapidly local cell function, unrelated to the multiplier name in (4G.1), with the spectral convention (2.11). The law depends on $r$, on the inclusion shape and on the frequency interval. The construction permits Bragg peaks outside the gap. Section 4F implies in particular that the marked spectrum in (4F.4) vanishes on the doubled interval for this law: divide the nonnegative window formula there by the quartic strength and take the limit.

## I1. A periodic geometry and the independent scattering responses

Start with centers in the cell at
$$
                  l_i=\tfrac12+d\,(i-(m-1)/2),\qquad 0\le i<m .
$$
Let $Y_{j,i}$ be small displacements of zero sum in each cell, and add a further common shift $c_j$ by (1.2) with $\chi_K=\chi(\cdot/K)$, replacing the moments by
$m^{-1}\sum_i(l_i-1/2+Y_{j,i}+c_j)^n$.
For small $K$ this is a uniform contraction by (14.5), with right-hand side and fixed-order derivatives $O(K)$. The common shift vanishes for every constant-in-cell-index input, since each multiplier vanishes at zero. Restrict displacements enough to keep the prescribed separations. All the rapid derivative bounds of Section 1 apply. This enforces the exact centered gap for all inputs by (1.6).

For $t>0$ small, choose the host $k=k(t,W)$ so the **base** period matrix has multipliers $e^{\pm it/2}$. Thus $k(t,0)=t/2$. This is analytic in real $W$ on each compact subinterval away from zero by the trace equation and its nonzero $k$ derivative there. At $W=0$ one obtains
$$
           \partial_W k(t,0)=m/(2k(t,0)).
$$
Indeed the derivative of the angle of a free interval of length one under potential $W\nu_b$ is $-m/(2k)$ by the first variation (the diagonal traveling entry from each inclusion before multiplying by the free propagation is $1/(2ik)$). Both statements can equivalently be checked by differentiating the product of interval matrices. Use a fixed-in-space traveling Bloch basis for that base cell, depending smoothly on $t,W$ and agreeing with the host traveling basis at $W=0$. The columns $(1,\pm i\mu)$ of (B3) work by symmetry. All cell transfers $M_j(t,W)$ in this basis are transfers in the sense of G1. At zero displacement they are exactly $D(t)$ independent of $W$. At $W=0$ they are $D(t)$ regardless of the displacements. Values at negative $t$ below are prescribed by conjugation.

At base positions define a row vector $g_s(t)$ indexed by the points $i$ by differentiating $e^{it/2}(M_j)_{12}$ with respect to the individual point positions in this cell, **before** any constraints, and taking the coefficient of $W^s$, for $1\le s\le r$. Then
$$
          g_1(t)\ \text{is proportional to }
                   (e^{-it l_i})_i,\qquad
          \operatorname{rank}\begin{pmatrix}g_1\\\vdots\\g_r\end{pmatrix}=r .
                                                               \tag{4I.2}
$$
Here the proportionality is nonzero for all small positive $t$. To verify it directly, the first-order upper term before point differentiation in host coordinates is proportional to $\operatorname{sinc}(kb)\sum_i e^{-2ik l_i}$ by (2.2), with $k=t/2$. Differentiation of the free term due to the basis change or the new $k$ is independent of positions.

For the rank, the physical cell matrix is
$$
 P((1-md)/2)\ D_1^m\ P((1-md)/2),\qquad
 D_1=P((d-b)/2) U P((d-b)/2)
$$
with host propagation $P$ and one inclusion $U$ in physical coordinates. Moving inclusion $i$ differentiates its factor to $D_1 A-A D_1$ for the host generator $A$ in B2. In the basis diagonalizing $D_1$ to $\operatorname{diag}(e^{i\alpha},e^{-i\alpha})$ the commutator is off-diagonal. This basis can be chosen analytic in $W$ since $\alpha(t,0)=kd$ is strictly between zero and $\pi$, and equals the host basis there. Include the powers $D_1^{m-1-i},D_1^i$ and the two end factors, and convert to the base-cell Bloch basis. With $\mathrm i=\sqrt{-1}$ to distinguish it from the point index, the full derivative of the scalar entry in question has the form
$$
 W\left[A_1(t,W)e^{-2\mathrm i i\alpha(t,W)}
             +A_2(t,W)e^{2\mathrm i i\alpha(t,W)}\right] .
$$
The coefficients are analytic in $W$, independent of the index. The factor $W$ follows from the vanishing commutator at zero strength. All end changes are diagonal there in host coordinates, so $A_2(t,0)=0$ and $A_1(t,0)\ne0$ by the first-order formula. Moreover,
$$
      \alpha_W(t,0)=d\,m/(2k)-1/(2k)\ne0
$$
by the same free first variation now with one inclusion. Thus for $z=e^{-2\mathrm i k d}$ the $s$th row is $z^i$ times a polynomial of degree $s-1$ with nonzero leading coefficient, plus $z^{-i}$ times one of degree at most $s-2$. The $2r$ sequences $i^j z^{\pm i}$, $0\le j<r$, are independent on these $2r$ indices. Indeed they satisfy the order-$2r$ recurrence with characteristic polynomial $(X-z)^r(X-z^{-1})^r$, so vanishing there implies vanishing on all nonnegative indices. Applying the $r$th power of one shift factor kills one family and acts invertibly on the other polynomial space by $z\ne z^{-1}$. This proves (4I.2).

With the common shift recomputed, the Fourier response at spatial frequency $t$ to a zero-sum vector $v$ of displacements is
$$
                  J(t)v=v-\mathbf1\,\frac{g_1(t)v}{g_1(t)\mathbf1}.
                                                               \tag{4I.3}
$$
This follows by differentiating the multiplier equation in the gap at constant positions, or the vanishing gap amplitude. The denominator is nonzero for $|t|<K$ by smallness. This is an isomorphism from the zero-sum space onto $\ker g_1(t)$ by its one-dimensional projection along constants. By (4I.2) the $r-1$ rows $g_s(t)J(t)$ for $2\le s\le r$ therefore have a smooth right inverse on compact subarcs in $(0,K)$; use the adjoint times the inverse of the row Gram matrix.

## I2. Imposing the cancellations on an interval

Choose a small open arc away from zero with closure in $(0,K)$, plus its negative. We restrict to sufficiently small positive frequencies as specified by the sign check in I3. Use a real even smooth cutoff $\zeta$ supported inside these arcs, equal to one on a pair of smaller open arcs. On a neighborhood of the support use the right inverse above, extended to negative arguments by conjugation. Let $Z(t)$ consist of the first $r-2$ columns, $v(t)$ the last. Multiply by a smooth cutoff which is one near the support of $\zeta$, supported in the larger arcs. Extend $v$ additionally near zero by a smooth even bump with
$$
                     v_i(0)=i-(m-1)/2 .
$$
Here again $i$ denotes the point index. The bump is disjoint from the support of $\zeta$. All are zero-sum-vector valued. Use
$$
         Y=v(D)A+Z(D)B,\qquad A_j\ \text{iid uniform on }[-a,a],
                                                               \tag{4I.4}
$$
where $B$ is an $(r-2)$-component real sequence of controls $B_{s,j}$, $2\le s\le r-1$. All multipliers are smooth. One may and will take the support arcs of the columns at least as large as the closed smaller arcs used for the conclusion. The rule for $B$ follows. The construction uses only finitely many Taylor coefficients in the dummy variable $W$.

Use $P^0=\mathcal P_0$ and $X_0$ of (4G.4)–(4G.6) at $\phi=0$. Directly from the frequency cut at $-1$ in G2,
$$
            (\mathcal D_0 X_0 f)_j=f_j-(P^0 f)_j,\qquad
            (\mathcal D_0 x)_j=e^{it}x_j-x_{j+1}.              \tag{4I.5}
$$
Indeed $[P_+,e^{it}]$ puts the $-1$ coefficient into the constant term, and the two projections have opposite commutators. Recall $(P^0 f)_j=\sum_l(f_l)_{l-j}$ with the subscript a Fourier coefficient in the angle variable.

Start the gauge $Q_j=1$. For $s=1,\ldots,r-1$ perform in order the steps
$$
 \begin{split}
 f_{s,j}(t)&=[W^s]\,e^{it/2}(Q_{j+1}^{-1} M_j Q_j)_{12},\\
 F_s&=\zeta f_s+(1-\zeta) B_s,\qquad B_1=0,\\
 x_s&=-X_0 F_s,\qquad Q_j\ \leftarrow\ Q_j\exp X(W^s x_{s,j}).
 \end{split}                                                  \tag{4I.6}
$$
Outside the original arcs use only the second term in $F_s$. The first obstruction $P^0 F_1$ is identically zero. Indeed the position-dependent first coefficient before gauging, relative to the base, is the cell exponential sum difference at $t$ times a smooth common factor as in I1. For any $j$ the projected sum tests its lattice Fourier transform against $\zeta(t)e^{ijt}$ times that factor, up to the common normalization $1/(2\pi)$. It vanishes by the exact gap including for the base. In particular the use of this identity is legitimate on arbitrary bounded input sequences.

Impose the remaining real equations
$$
                           P^0 F_s=0,\qquad 2\le s<r .         \tag{4I.7}
$$
Equations (4I.5)–(4I.6) then eliminate the upper terms through degree $r-1$ simultaneously wherever $\zeta=1$. These equations have a small solution $B=B(A)$ with $B(0)=0$, $D B(0)=0$. To prove it, linearize at zero input and zero controls. All gauges are then identity. The variation of any earlier gauge of order $l<s$ contributes **only at degree $l$** because the undisturbed matrix is precisely $D(t)$ for all $W$. Thus the linearized $f_s$ is the physical derivative $g_s(t)$ times the displacement with the linearized common shift. Applying $P^0$ evaluates the spatial symbol at the same $t$ by the calculation in G3. By (4I.3)–(4I.4) the control derivative of (4I.7) is the identity multiplier $\zeta 1+(1-\zeta)1$, and the free derivative is zero.

For clarity the nonlinear estimates here can be taken on ordinary bounded sequences. At each of the finitely many stages products, exponentials to finite Taylor degree and analytic cell formulas have uniformly bounded derivatives through order two in the sequences, with all fixed numbers of angle derivatives on the arcs. For locality take absolute derivative majorants as in Section 1, also taking absolute sums over both inputs in a second derivative. The operators $P^0,X_0$ preserve these estimates and rapid decay: integration by parts in $t$ in (4G.4) or (4I.5) gives an arbitrary inverse power of the input cell distance at the cost of a fixed finite number of extra angle derivatives. For second derivatives with two sites use weights $(1+|j-l|)^p$ on either input path, preserved under convolution by the triangle inequality in multiplicative form. These bounds are uniform before solving (4I.7), for small $A,B$. Hence the equations minus $B$ have a control derivative with a summable absolute kernel majorant of mass $O(\|A\|_\infty+\|B\|_\infty)$ by integrating the second derivatives from zero. The negative of this nonlinear remainder is a contraction on a ball of size $C a^2$ for small enough $a$. Its fixed point supplies the claimed solution, with uniform rapid kernels for the derivatives by the convolution series in 1.2. This also proves the assertions for periodically repeated labels. In particular no inverse of an undamped infinite transfer is used in specifying this law.

## I3. The surviving coefficient and the real-axis estimate

After the last update in (4I.6) put $T_j=Q_{j+1}^{-1} M_j Q_j$ and
$$
              b_{*,j}(t)=[W^r]e^{-it/2}(T_j)_{12}.              \tag{4I.8}
$$
At $A=0$ its derivative in $A$ has spatial symbol at frequency $t$ equal to $e^{-it}$ on the smaller arcs. Indeed the calculation of the linearization above now gives the last row $g_r$ applied to $Jv$, with the changed prefactor and $D B(0)=0$. The absolute derivative kernel stays within $O(a)$ in $\ell^1$ of this linearization with summable coordinatewise majorants, by the two-derivative proof just given. Project as in Section 2.4 onto the centered iid labels of variance $a^2/3$. For small $a$ the modulus of the projected response at $t$ is at least $1/2$, so
$$
                 \mathcal S_{b_*(t)}(t)\ \ge\ a^2/12.          \tag{4I.9}
$$
The position law after uniform translation modulo one is stationary ergodic as in Section 1. It is aperiodic almost surely. For example the within-group centered offsets $Y$ are nonconstant as random variables since the derivative at the all-zero input is $v(D)\ne0$ and the input has full support. They are recoverable from the positions by the large gaps between groups and subtracting each group mean. Their shift process is mixing since it is a factor of the iid shift (approximate events by finite-coordinate events). The event of a given integer group period is invariant, and if it had probability one the covariance of any nonconstant bounded observable of $Y_0$ would recur at multiples of the period, contrary to mixing. A spatial period would give some such group shift.

We verify spectral transversality as $W\to0$ at positive $t$ in the chosen arcs. It suffices to do it for the all-zero background first. For the uniform shift of the free labels the position derivatives there are exactly $v_i(0)=i-(m-1)/2$ and the common correction does not vary. Thus the infinitesimal change increases $d$ in I1. In the constant environment denote the Bloch angle near $t/2$ by $\theta$. At fixed $k=k(t,W)$,
$$
       [W^2]\,\partial_d\theta\ =
        \frac1{2k(t,0)}\partial_d\int F^2+O(1)
                     \qquad(t\downarrow0),                    \tag{4I.10}
$$
where the $k$ used in the derivative is held fixed at the **old** geometry. To see this set $p^2=k^2-mW$ and use (2.2) at the constant shifted geometry. The first upper entry $x$ is $O(p)$ as $p\downarrow0$ by zero mass and centroid, also in the $d$ derivative. The constant solution of (2.4) is therefore $O(1)$ with that derivative. The angle is $p+W^2 g_j(p)/p+O_p(W^3)$ since after (2.6) the first diagonal correction changes the simple multiplier by $iW^2 g_j/p$ in relative units; here $g_j$ is as in (2.7) for $m$ points. Equation (15.2) or its sine integral gives $g_j=\tfrac12\int F^2+O(p)$ with the derivative as well. Extracting the $W^2$ coefficient gives (4I.10). By (4J.4) for $m$ points,
$$
                 \partial_d\int F^2
                 =2(md-1)\sum_i(i-(m-1)/2)^2<0 .
$$
Thus choose the arcs in I2 sufficiently near zero and then fixed away from it, so the derivative coefficient is strictly negative uniformly. This sign check uses only the value of $v$ at zero, so it can indeed be used in choosing the arcs.

In a general environment the first diagonal coefficient of $T_j$ still vanishes, by equal total mass and its vanishing for the reference cell. Changes of the gauge at first order contribute only off-diagonal entries. At constant inputs the zero-input derivative of the angle of the top diagonal entry agrees with the derivative of the Bloch angle, since the gauged transfer is then diagonal at zero input and has simple multipliers. By the uniform derivative continuity above, reducing $a$ and $|W|$ if necessary, the derivative in the common direction of all free labels of that top angle in each cell is at most $-c W^2$ for **every** allowed sequence, also on a period. The upper off-diagonal and its derivative are $O(|W|^r)$ by (4I.6)–(4I.7). On a fixed closed subarc inside $\zeta=1$ all bounds hold with slack for twisting energies. As in (4.4) the derivative of the twist-$i$ eigenvalues is therefore at least $c' W^2$: the diagonal contribution to the crossing form is positive of this size times the sum of squared data norms, and all reflected derivative terms are $O(|W|^r)$ times that sum, with $r\ge3$. One can normalize the physical Bloch basis by a positive scalar so that in real coordinates the determinant of the change is one. Use fixed physical scales during a label derivative; these changes are bounded on this compact band. The energy form denominator is bounded above by a constant times that same sum by (3.4).

Use a smaller closed interval of $k$ with $2k$ inside the positive subarc, and vary the strength at zero. For each such $k$ use $t=t(k,W)$ by inversion, so $t\to2k$ uniformly. For the spectral estimate in energy at any one strength use $W$ constant for points and $W=-b\lambda E$ with $\lambda$ constant for layers. The sizes of $W$ are comparable throughout a sufficiently small energy neighborhood. All the arguments in Sections 3 and 4.1 now apply with $\varepsilon=|W|^r$. Indeed there is a uniform host interval at each cut, the physical transfer derivatives are bounded, the position sensitivities have the common rapid tails proved in I2, and the eigenvalue estimate just proved replaces (4.3). Thus (4.6) and the log integral give
$$
      \gamma(E+i\eta)-\gamma(E)=o(\varepsilon^2),
                     \qquad \eta=\varepsilon^{12}.             \tag{4I.11}
$$
Here $W^{-2}\sqrt\eta=o(\varepsilon^2)$. This argument is for positive fixed frequency ranges with constants allowed to depend on $r$ and the interval.

## I4. Unequal sizes of phase and reflection

This step matters because a diagonal noise of order $W^2$ can be much larger than the residual reflected entry of order $\varepsilon$. We show that the latter still gives (4I.1). Use the real matrices just constructed, with $t=t(k,W)$. A constant conjugation of size $1+O(\varepsilon)$ can be used to make the mean upper off-diagonal zero. To verify, write the mean as a matrix with first row $(\alpha,\beta)$ in traveling coordinates. It has conjugate symmetry; $|\operatorname{Im}\alpha|$ is bounded away from zero and $\beta=O(\varepsilon)$. An eigenvector of its lower multiplier
$\bar\mu=\operatorname{Re}\alpha-i\sqrt{(\operatorname{Im}\alpha)^2-|\beta|^2}$
is $(z,1)$ with $z=-\beta/(\alpha-\bar\mu)=O(\varepsilon)$ (the positive arc has $\operatorname{Im}\alpha>0$). Take this and the interchanged conjugate as second and first columns, dividing by $\sqrt{1-|z|^2}$. This change is a transfer in the sense of G1.

In the new coordinates write each real step as
$$
   D(t+2\delta_j)
       \begin{pmatrix}
         (1+\varepsilon^2|b_j|^2)^{1/2}&\varepsilon b_j\\
         \varepsilon\bar b_j&(1+\varepsilon^2|b_j|^2)^{1/2}
       \end{pmatrix}.
$$
Then $\delta_j=O(|W|)$ and
$$
          b_j=\operatorname{sgn}(W)^r
                 (b_{*,j}(t)-\mathbb E b_{*,j}(t))+O(|W|).
                                                               \tag{4I.12}
$$
Indeed the conjugation changes the order-$r$ upper coefficient by a common constant which cancels its mean. The factor from removing the extra phase is $1+O(|W|)$. All estimates on $\delta_j/|W|,b_j$ include uniform rapid locality by I2. In particular $\mathbb E b_j=O(|W|)$.

Transport the damped stationary direction $w_j$ of Section 4.3 to this basis, using the real gauges at the real energy. The matrix error for evaluating the physical step at $E+i\eta$ is $O(\eta)$ here. The remote-past approximation of 4.3 works at $L=\lceil |W|^{-1/8}\rceil$ to error $O(|W|^P)$ for any fixed $P$, since $\eta$ is still a fixed power and the locality bounds are rapid. More generally $w_{j-M}$ can be approximated using only labels through $j-M+\lfloor L/2\rfloor$ with that error for any $M\ge L$: telescope in the unscaled physical disk as in 4.3 and use locality of its last real coordinate change. Set $\xi=e^{it}$. The stretch and direction formulas become
$$
 \begin{split}
 w_{j+1}
     &=\xi e^{2i\delta_j}(w_j+\varepsilon(b_j-\bar b_j w_j^2))
                                                    +O(\varepsilon^2),\\
 G_j&=\varepsilon\operatorname{Re}(\bar b_j w_j)
     +\tfrac{\varepsilon^2}2(|b_j|^2-\operatorname{Re}(\bar b_j^2 w_j^2))
                                                    +O(\varepsilon^3).
 \end{split}                                                  \tag{4I.13}
$$
These follow by the division in (4.11) after taking the full varying rotation outside the step.

We provide a bound for expectations with a remote phase factor. For $m'=1,2$ let $\mu=\mathbb E w_j^{m'}$, and for each fixed integer $c\ge1$ write
$$
    H_c=\sup_{|F|\le1}|\mathbb E(F w_j^{m'})|,
$$
over functions of the labels in $[j-cL,j+cL]$. Then $H_c=O_c(\varepsilon L)$ and $\mu=O(\varepsilon)$. To prove this, iterate the first equation in (4I.13) backward in the index by $M=(c+2)L$ steps, retaining the product of the phases but ignoring reflection at cost $C_c\varepsilon L$. The remote power $w_{j-M}^{m'}$ factors from $F$ up to error $O(|W|^P)$. Truncating each phase to label radius $L$ costs the same arbitrary accuracy after increasing the truncation exponent. The product of the extra phases minus one is $O_c(|W| L)$ and depends after truncation only on labels within distance $(3c+6)L$ of $j-M$, including the dependence of $F$ in the product. Hence
$$
        H_c\le|\mu|+C_c\varepsilon L+C_c |W| L\, H_{3c+6}
$$
for small $W$, absorbing arbitrarily small errors. Iterate a **fixed** number $2r+3$ of times and use $H_{c'}\le1$ at the end. Since $(|W| L)^{2r+3}=o(\varepsilon)$, this yields $H_c\le C_c(|\mu|+\varepsilon L)$. Taking stationary expectation in the first equation of (4I.13) to power $m'$ gives
$$
       |1-\xi^{m'}|\,|\mu|\le C |W| H_1+C\varepsilon ,
$$
again truncating the extra phase. The left factor is bounded below on our compact band. Absorbing the small term proves both bounds.

Finally expand $w_j$ in the term $\mathbb E\bar b_j w_j$ over the last $L$ steps to first order in $\varepsilon$. The zeroth term with all extra phases removed contributes $\xi^L\mathbb E\bar b_j\,\mu+O(|W|^P)=o(\varepsilon)$ by independence at distance $L$ (truncate $b_j$ to radius $L/4$). The extra-phase correction to this term costs $C |W| L H_3+O(|W|^P)=o(\varepsilon)$ by the preceding bound and truncation about $j-L$. In the first-order terms use the unperturbed rotations inside: this costs $O(\varepsilon |W| L^2+\varepsilon^2 L^2)=o(\varepsilon)$ by (4I.13) and bounded derivatives on the disk. The terms with $w_{j-L}^2$ then cost $C\varepsilon L H_3+O(|W|^P)=o(\varepsilon)$. Thus
$$
           \mathbb E\bar b_j w_j
             =\varepsilon\sum_{l=1}^L \xi^l
                         \mathbb E\bar b_j b_{j-l}+o(\varepsilon).
$$
Center the covariance sum at cost $O(\varepsilon L|W|^2)$ and extend it by the rapid tails. The oscillatory quadratic term in the log stretch is negligible by $H_1$. Equation (4I.13) gives the mean rate $\varepsilon^2\mathcal S_b(t)/2+o(\varepsilon^2)$. Apply (4I.11) and (4I.12), and use continuity in $t$ with uniform covariance tails to obtain (4I.1). This completes the proof.

**Numerical.** [check_jets.py](../scripts/check_jets.py) checks the rank mechanism up to $r=5$ by interpolation at a fixed total Bloch angle, including (4I.10), and tests the different rotation and reflection scales on finite products. See [output](../data/check_jets.txt). The interpolation uses high precision and does not certify the rank or the infinite-product estimate.
