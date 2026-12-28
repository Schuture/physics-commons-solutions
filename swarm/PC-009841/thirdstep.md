# A further polynomial sampler after resolving two modes

**Proved, with the first integer certificate through the original high-spin bound.** Suppose the physical ratios tend to a positive critical point as in [window.md](window.md). For every fixed $\xi>0$ the full TV sampling conclusion holds whenever
\[
                         (\Delta_m)_+=O(m^{-1/6-\xi}).            \tag{1}
\]
This is an asymptotic algorithm with vanishing Haar mean TV, hence an all-size existence result at fixed tolerances by finite fallback, as in [secondstep.md](secondstep.md). There is no claim of a universal finite cutoff here for the asymptotic estimates. The exponent $1/6$ is a sufficient scale with power slack. The proof does not identify it as a necessary limit for the method.

This time the distinguished output directions are the leading Takagi direction $y$ and the normalized projection $u$ of $(h|y_i|^2 y_i)_i$ off $y$. The algorithm evaluates the projected likelihood on the remaining $h-2$ modes. Two facts are important. The second direction has very small photon occupation compared with the first. In bounding the error the random direction matched to $u$ on the input side is integrated differently at different spins. At low spin we can use first moments throughout. At higher spin we pay a second-moment cost only for **one** extra mode.

## 1. Reduction and notation

Take $\xi\le1/100$ and use secondstep.md with slack exponent $\xi/100$ for $\Delta_m<m^{-1/5-\xi/100}$. In the rest of the range, work on its central count windows, and use the actual curvature $\eta=F''(n/m)$, comparable with $\Delta_m$ there. We write $n$ for the photon total and $h$ for the number of clicked sites. Use $D=D_n(h)$, $B=h-1$, $B'=h-2$ and $s_{\rm pair}=n/2$. All target inverse polynomial powers below may be fixed arbitrarily large. The ratios are bounded away from zero and infinity and $n/h$ tends to $1+\rho>1$. The estimates (4) of secondstep.md remain valid with arbitrary polynomial accuracy, since their proof uses only $\eta\to0$ and the lower scale bound there. Fix such a good plane under the containment tilt $T=T_{s_{\rm pair}}$. Use $d,H,l_0$ there. In particular
\[
          H\asymp m/\eta,\qquad l_0=n-d\asymp m\eta,\qquad
                                \lambda_1-\lambda_2\ge c\eta^2. \tag{2}
\]
Here and below $\lambda_i$ are the squared Takagi singular values of the projected pair matrix. Include also the good-plane estimates (5) of window.md for this plane, with arbitrary polynomial failure probability.

The plane input $|\psi\rangle$ is the normalized projected $n$-sector vector in its Takagi frame. Under uniform clicked orientation $y$ is uniform and the remaining isometry $V$ is Haar on $B$ modes. At fixed $y$, $u$ is deterministic. Put $x=V^\dagger u$, uniform on the input bulk sphere, and leave the remaining isometry on $B'$ modes Haar for now. We condition on the two matches. The measurement $M$ and all block labels, the projection $M^\sharp$ at fixed harmonic degree $d_0$ and $E=M-M^\sharp$ are as in [twoaxes.md](twoaxes.md). In choosing coordinates at this stage, the input and output two matched modes are identified. For the remaining isometry use $V'$ with its Fock action. Thus the internal likelihood error is
\[
                     D\langle\psi|(V')^\dagger E V'|\psi\rangle.
\]
We prove that after averaging the absolute error over the orientations and tilted planes this is smaller than any prescribed inverse polynomial by taking $d_0$ fixed sufficiently large.

## 2. Discarding unlikely distinguished-mode populations

For each $A=(\ell,v)$ in the leading modes let $|\psi_A(x)\rangle$ be the component of the input on the remaining $r=n-\ell-v$ particles. These may be unnormalized. Keep only
\[
              |\ell-l_0|\le \sqrt H\log m,\qquad
                              v\le m\eta^3\log m.                  \tag{3}
\]
No such operation is required in the algorithm. We show it is permissible in the error analysis.

For a subset of labels $\mathcal A$ let $P_{\mathcal A}$ project onto their number sectors on the output side. By first averaging the **whole** $V$ at fixed $y$, the internal likelihood for the input projected onto these labels on both sides has mean
\[
      D\sum_{A\in\mathcal A}
            \frac{\pi_\ell \operatorname{tr} M_{AA}}{D_{R_\ell}(B)},
            \qquad R_\ell=n-\ell,                                \tag{4}
\]
where $\pi_\ell$ is the unrotated leading occupation distribution. Indeed twirl before inserting the output projections. This makes the state flat at each $R_\ell$ and diagonal between different $\ell$. The original internal likelihood has mean $L_y=\sum_\ell\pi_\ell L_\ell$ with (6) of secondstep.md.

The mass of $\pi_\ell$ away from the first interval in (3) is smaller than every inverse polynomial by the bulk product estimate (3) of [residual.md](residual.md). Thus this part in (4) has the same bound after integrating $y$, by $\int L_\ell=1$. We may impose all the moment conditions of twoaxes.md with arbitrarily high polynomial accuracy in $L_y\,dy$. Indeed the canonical comparison and truncation at the start of displacement.md work unchanged through $40$ powers using log slack, since the tilted leading count is of order $m\eta$ and those single-site tails are uniformly exponential. On these directions apply (2) of twoaxes.md to the other excluded labels. This costs at most $m^C \exp(Cm\eta^3-cm\eta^3\log m)$ after integration, hence is smaller than every inverse polynomial by (1)–(2) and the lower bound on $\eta$. On exceptional directions use the full $L_y$ upper bound on (4).

To pass to mean absolute error, write $\psi$ as kept plus excluded components in these coordinates. For the positive $M$, the cost of the excluded diagonal and cross terms is bounded by its excluded mean plus twice the geometric mean of the two diagonal means, by Cauchy–Schwarz. The full diagonal means sum to one after averaging, by (4). For $M^\sharp$ these same likelihood terms are the harmonic projections of those terms as functions of $V'$ for each $y,x$. The character proof of (3) of rectangular.md gives $L^1$ operator norm at most $m^{O_{d_0}(1)}$ also on signed or complex functions. Thus both errors can be made smaller than any chosen inverse polynomial. On all bad planes or exceptional directions the full error in mean absolute value costs at most $1+m^{O_{d_0}(1)}$ times their true probability by the same projection inequality. The degree will be fixed before setting the exceptional probabilities.

## 3. One term of the conditional variance

Consider just the ordered labels $A,A'$ in (3), with $r=R_\ell-v,\ s_0=R_{\ell'}-v'$, $N=(r+s_0)/2$, $k=(r-s_0)/2$. We will sum absolute errors by the triangle inequality, which needs just polynomially many terms. For each $x$ let $w_J(x)$ denote the squared norm of the spin-$J$ projection of
\[
                        \psi_A(x)\otimes\psi_{A'}(x)
\]
in the two-color bulk of dimension $B'$. It lies at magnetic weight $k$ before exchanging the two colors. For a fixed pair, the mean squared modulus over $V'$ of the internal error matrix element is at most
\[
                        D^2\sum_J w_J(x)\frac{|p^E_J|}{d_{N,J}}, \tag{5}
\]
where the coefficients are defined in Section 2 of twoaxes.md. In fact the conjugated scalar multiplies the first copy by the same expression with $A,A'$ exchanged. In each spatial spin summand the exchanged vector is the same spatial vector times a unit phase on the opposite magnetic line, since color exchange acts only in the color representation and maps orthonormal weight lines to one another. The $U(B')$ twirl leaves precisely the magnetic matrix unit times the weight divided by the spatial dimension, up to the phase. Evaluating against $E\otimes E$ gives (5) after taking absolute values. This proof includes half-integer spins.

For its low-spin part use (9) of twoaxes.md with $J\le J_c=m^{1+t_0}\eta^2$, $t_0=\xi/10$. Take the square root **before** integrating over $x$. The weights sum to $\|\psi_A(x)\|^2\|\psi_{A'}(x)\|^2$. For fixed $y$ the one-copy twirl gives
\[
     \int\|\psi_A(x)\|^2\,dx=\pi_\ell\, D_r(B')/D_{R_\ell}(B).
\]
Indeed the integral of the projector on an occupation $v$ of a uniform mode in the $R_\ell$ sector has this dimension ratio. Hence by Cauchy–Schwarz the contribution at fixed $y$ to mean absolute error is at most
\[
               C_{d_0}m^{C_2/2-t_0(d_0+1)/4}
                             W_y\sqrt{\pi_\ell\pi_{\ell'}}.        \tag{6}
\]
This uses the exact dimensions in $\Lambda$ there. In particular it loses **no** inverse probability of observing $v$ in a thermal mode.


## 4. What the second mode can cost at high spin

Write $N_0=(R_\ell+R_{\ell'})/2=N+(v+v')/2$, and let $\widetilde w_{J'}$ be the analogous squared spin norm on all $B$ modes of $\psi_\ell\otimes\psi_{\ell'}$ before specifying $x$. Here $\psi_\ell$ is the full unnormalized bulk vector at leading number $\ell$. The following dimension estimate holds:
\[
         \int w_J(x)\,dx
           \le d_{N,J}\sum_{|J'-J|\le (v+v')/2}
                               \frac{\widetilde w_{J'}}{d^B_{N_0,J'}} .  \tag{7}
\]
The superscript $B$ on a spatial dimension indicates use of $B$ instead of $B'$. To see this, average the two-copy input over all $B$ modes before selecting population $v,v'$ on one predetermined mode. Only the line with magnetic weight $(R_\ell-R_{\ell'})/2$ enters in each $J'$. The twirl coefficient is $\widetilde w_{J'}/d^B_{N_0,J'}$. The test projection has rank $d_{N,J}$ since it selects one pair of occupations on that mode and one remaining magnetic weight in spin $J$. Its trace against a projector is at most that rank. The spins must satisfy the indicated triangle inequality. This follows from tensoring spin $J$ with spin $(v+v')/2$ on a single spatial mode. For example the weights of the product give one copy of each spin from the absolute difference to the sum in unit steps by subtracting consecutive weight multiplicities. The norm of the remaining projected vector is independent of the orientation on the remaining modes, so the integral here is exactly the uniform integral over $x$.

For $J_c<J\le J_f=m/(\log m)^{100}$ we claim
\[
 \frac{D_{R_\ell}(B)D_{R_{\ell'}}(B)}{D_r(B')D_{s_0}(B')}
                \int w_J(x)\,dx
            \le m^C\exp[-c(\eta J^2/m+J^3/m^2)].                 \tag{8}
\]
We give two ingredients.

**Input tail.** In the Takagi basis the product on the $B$ modes before fixing their two numbers has the transform (6) of residual.md. Fixing those two numbers commutes with total spin. Hence
\[
                   \widetilde w_{J'}\le Z^{-2} a_{N_0,J'},
\]
since the two top coefficients are at most one. Here $Z\gtrsim (m\eta)^{-1/2}$ by (3) there. Zero weights from parity cause no difficulty. From (4) there the joint probability in the independent bulk product of respective photon numbers $N_0+J',N_0-J'$ is at least $a_{N_0,J'} c_{J'}$, since the invariant spin line has weight $c_{J'}$ at its highest magnetic occupation. The independent counts have even support, so the statement is used only where the spin has nonzero input mass. Thus, up to a polynomial cost, we may bound $\widetilde w_{J'}$ by the left-tail mass at $V=N_0-J'$ in that product.

In the sum (7), $|J'-J|\le m\eta^3\log m=o(J_c)$ and $|N_0-d|\le\sqrt H\log m=o(J_c)$. The centered log generating function bound $C H z^2$ up to $|z|\le c_0\eta^2$ in (3) of residual.md proves the desired exponential bound for $J\le K m\eta$ at any fixed $K$, by using a small negative multiple depending on $K$ of $J/H$. For $J>K m\eta$, write $v_0=N_0-J'\ge0$. The exact product coefficient satisfies
\[
 \Pr(V=v_0)\le g_{v_0/2}(W)\lambda_1^{-v_0/2}
                 \prod_{i\ge2}(1-\lambda_i/\lambda_1)^{1/2}
        \le m^C \frac{G_{v_0/2}}{G_{s_{\rm pair}}}
                                  \lambda_1^{(n-v_0)/2}.
\]
The first inequality adds the top mode, and the second uses $Z\le1$ in (3) of residual.md and the good-plane estimates. By (3),(5) of window.md, with $b=(n-v_0)/m$,
\[
           \log\Pr(V=v_0)
         \le O(\log m)+m\,[C\eta b^2-c b^3+O(\eta^2 b)] .
\]
Indeed the log top eigenvalue is bounded by $2F'(n/m)+O(\eta^2)$ there. Here $b\ge J/(2m)$, so for sufficiently large $K$ the cubic dominates. We have proved, also beyond $J_f$ through all possible spins,
\[
              \widetilde w_{J'}\le
               m^C\exp[-c(\eta J^2/m+J^3/m^2)]\quad(J>J_c).     \tag{9}
\]

**Dimension change.** For $J_c<J\le J_f$, the dimension factors in the left side of (8) and (7) combine to a multiplier at most
\[
              m^C\exp[C(v+v')J/m].
\]
For detail put $\mathcal B_b(N',J',k')=d^b_{N',J'}/(D_{N'+k'}(b)D_{N'-k'}(b))$. The ratio required is $\mathcal B_{B'}(N,J,k)/\mathcal B_B(N_0,J',(R_\ell-R_{\ell'})/2)$. The rational prefactors in both dimensions cost at most polynomial factors. For their product of four $D$ terms, all arguments are comparable to $m$. The log ratio part at parameters $(N,J,k)$ can be written as
\[
        \log D_{N+J}+\log D_{N-J}
                 -\log D_{N+k}-\log D_{N-k}
\]
with dimension fixed. Its first derivatives in $J,k$ have magnitude $O(J/m)$ on the connecting segment because $|k|\le J$, and likewise for $N$ by cancellation of the constant derivatives. These bounds follow by Stirling with smooth main terms and $O(\log m)$ total endpoint errors. The dimension shift by one costs at most $O(\log m)$ by the explicit factorials. All three arguments change by $O(v+v')$, proving the multiplier bound. Since
\[
        (v+v')/(\eta J)\le C m^{-t_0}\log m,
\]
this cost is absorbed in (9), proving (8). For $J>J_f$ the same product ratio is at most $\exp(O((1+v+v')\log m))$ simply by changing individual factorial arguments by at most $O(1+v+v')$. Thus (8) continues to hold there with a change in constants, because $J_f^3/m^2=m/(\log m)^{300}$ dominates all such costs as $\eta$ decreases at a power rate.

For $J_c<J\le J_f$ apply (8) and the second line of (9) of twoaxes.md to (5), now averaging the **squared** error over $x$. This gives a bound of $W_y^2$ times a quantity smaller than every inverse polynomial. Indeed $\eta J_c^2/m=m^{1+2t_0}\eta^5$ is at least a constant times $m^{2t_0-5\xi/100}$ by the switch point in Section 1. The exponent is positive. This is why the overlap with the second sampler uses a slack exponent depending on $\xi$. For $J>J_f$ the same conclusion applies to the projected part $p_J^\sharp$ by (10) of twoaxes.md. After taking the square root, integrating $W_y$ costs just $n+2$.


## 5. The far tail of the original observable

It remains to handle $J>J_f$ and $p_J$ itself. We cannot charge a polynomial norm bound for the original projector here. Use the full $h$-mode spins $j$ with numbers $n,n$ as in containment.md. Let $p_W(j)$ be their pre-rotation weights and $p_M(j)$ their measurement weights. Uniformly in $x,y$,
\[
            w_J(x)\le \sum_{|j-J|\le n-N}p_W(j),\qquad
              |p_J|\le \sum_{|j-J|\le n-N}p_M(j).                \tag{10}
\]
Indeed the projector onto the specified two leading occupations in each color and the spin-$J$ bulk line (with full spatial multiplicity) has range within the sum of these full spins. The combined photon number outside the bulk is $2(n-N)$, permitting at most spin $n-N$ on those two spatial modes. Use the triangle inequality for spins again. These projectors already live in the equal-color $n,n$ space. This proves the first bound, and also bounds both diagonal traces on the two interchanged label subspaces by the measurement sum. The off-diagonal matrix unit giving $p_J$ maps between these subspaces with norm one. Apply trace Cauchy–Schwarz for the positive $M^{\otimes2}$ to obtain the second inequality.

In averaging the **square** of the whole likelihood error, the factor $T^2$ is present. In the far tail use (10) for a uniform bound and average over unweighted Haar planes. By the projection identity in (2) of containment.md before multiplying by the measurement ratio,
\[
          \mathbb E_W T^2 p_W(j)
                    = p_I(j)\,p_{F_h}(j)/p_{F_m}(j).             \tag{11}
\]
Since $n-N=O(m\eta)$ and $\eta$ is at most a negative power of $m$, we can cover all relevant indices in (10) by $|j-J|\le C m\eta$ regardless of the realized plane. The cost of (5) after (10) and (11) is therefore bounded by a polynomial times a maximum of
\[
                   \frac{D^2}{d_{N,J}}\,
                   \frac{p_I(j)p_{F_h}(j)}{p_{F_m}(j)}\,p_M(j')
                                                                    \tag{12}
\]
over $|j-J|,|j'-J|\le C m\eta$. Here $F_h,F_m$ are the original flat states on $n$ photons. In particular this argument does not exchange a signed sum with an average over a direction selected from the data.

For $J\ge c_0m$ with any fixed $c_0>0$, (12) is exponentially small. Indeed $D^2p_{F_h}(j)/d_{N,J}\le e^{O(m\eta\log m)}$ by changing factorial arguments as before. For the remaining three factors use (5) and (12)–(13) of twocopy.md along any convergent subsequence of $J/m$ with limit at least $c_0$. The two shifted indices have the same limit, and the strict limiting rate gap applies also at the endpoint. For $J_f<J<c_0m$ the gap at the limiting origin alone would be insufficient. Instead retain (10) for the measurement only. It gives at each plane
\[
               \frac{D^2|p_J|}{d_{N,J}}
                           \le \exp[O(m\eta\log m+J^4/m^3)] .     \tag{13}
\]
Indeed compare the dimension to $D^2 p_{F_h}(j')$ with the same small shifts, and use (16) of window.md for $p_M(j')/p_{F_h}(j')$. This holds on choosing $c_0$ sufficiently small. Now (7) and (9) give
\[
                     \int w_J(x)\,dx\le m^C e^{-c J^3/m^2}
\]
in this range. The dimension ratio in (7) alone costs at most $\exp[O((1+v+v')\log m)]$ by the same factorial comparison. Thus the $x$-averaged conditional second moment bound from (13) is smaller than every inverse polynomial after decreasing $c_0$, since $J^3/m^2\ge m/(\log m)^{300}\gg m\eta\log m$. Use this on the good planes with their **first** weighting $T$ for the mean absolute error after taking a square root. This proves the far-tail assertion.

## 6. Algorithm and conclusion

For any prescribed power $A_0$, take $d_0$ with $t_0(d_0+1)/4>A_0+C_2+20$ in (6), where one may use $C_2=30$. The sum of absolute errors over the polynomially many ordered labels and the cost of integrating $W_y$ are absorbed. Sections 4–5 bound the other parts of (5), using the square-root triangle inequality before combining estimates. Exceptional events and omitted labels cost arbitrarily high inverse powers by Section 2, fixing their accuracies after $d_0$. All bounds for $y$ are against uniform orientation with the indicated likelihood weights. Consequently (2) of continuation.md holds with exponent $A_0$ for this projection.

To evaluate the weights, use Section 4 of rectangular.md with two leading directions instead of one. We give the additions for clarity. The projections (2) there now use the operators between all pairs of population labels on two modes, a polynomial number. The contraction traces include one matrix unit on **each** distinguished mode. Their individual number differences need not be small, but even a linear number of insertions on the same mode requires just one formal source variable for that mode on each side. More explicitly the two top units use the formula above (10) of rectangular.md separately with exponents $c_i,e_i$ and number markers $u_i$, $i=1,2$. The remaining bulk monomials still have bounded degree. Pair up all requested creation and annihilation directions in any order, repeating a single rank-one marker per **distinct ordered pair** of directions. All derivatives of order $j$ in a marker give the corresponding repeated normally ordered insertions, by the coherent kernel; when taking a Taylor coefficient multiply by $j!$. There are at most $(2d_0+2)^2$ distinct pairs, so the dimension of the truncated polynomial problem is fixed. In that formula use $t I+\sum_{i=1}^2 (u_i-t)y_i y_i^\dagger$ for the unperturbed matrix, with $y_1=y,y_2=u$. The same determinant and formal Gaussian rule apply. All extra factorials have polynomial bit sizes. Thus the whole weight including containment is evaluable in polynomial time at fixed $d_0$.

Use the gap and precision safeguards of Section 5 of secondstep.md and also take zero score for a pre-normalization length in $u$ below $1/2$, with slack in the test. The latter disorder is negligible by the empirical conditions and the character bound of Section 2. On the retained region the additional vector is a bounded-degree polynomial followed by stable normalization with at most polynomial sensitivity. Complete two columns instead of one, preserving the error estimates of rectangular.md (or use a larger fixed polynomial precision for the extra variables). To make this explicit, truncated multivariate products of order at most $O(m^2)$ with a fixed number of variables have coefficient magnitudes and first derivatives bounded by $2^{\operatorname{poly}(m)}$ here, from the same factorial expansion of each series, with matrix entries on a bounded ball. Rounding at $m^{1000(d_0+2)^2}$ bits for large $m$ suffices. On the ambiguous thresholds the cost of the exact score is bounded in mean by the projection inequality on whole fibers of the $B'$ isometry. This uses the gap flag depending only on the plane and the length flag depending only on $y$. Phase choices do not change the harmonic projection.

Finally follow (4) of continuation.md, with $A_0=12$, starting at the critical squeeze on the high-squeezing side. Use this estimator at $\Delta_m\ge m^{-1/5-\xi/100}$ and the previous one below the switch with power slack $\xi/100$, with the first estimator for its own initial range. As before the switching thresholds allow fixed constant slack. The uniform error estimate gives vanishing averaged TV. The previous finite fallback applies for fixed tolerances to any finite set of sizes, giving the stated existence result. The extension is an analytic algorithm and is outside the scope of the supplied reference executable for the fixed closed region.

This argument stops short of the fixed-parameter endpoint. Around the scale $m\eta^6$ the quadratic terms of the residual measurement can already be macroscopic on the high-occupation input left by the second match. A promising next step is to find an additional direction on the input side carrying that occupation.

