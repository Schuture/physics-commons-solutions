# A strictly better forecast using the clicked coordinates

**Proved analytically.** Keep $0<f<1,\ f\beta>1$ and the notation of [prediction.md](prediction.md). Write $\mathcal G_{\rm all}$ for the prefix mask and full circuit. Then
\[
 \liminf_{m\to\infty}\mathbb E
        \left|\mathbb E[X_i\mid\mathcal G_{\rm all}]
                    -\mathbb E[X_i\mid\mathcal G]\right|^2>0 . \tag{1}
\]
A polynomial-time forecast using the clicked coordinates improves on (1) of prediction.md by a fixed amount in mean square. In particular predicting from just the exact probabilities of containment in the prefix at all possible hidden totals and splits, even supplemented by all information invariant under mixing the clicked rows, misses a positive part of the best achievable improvement. The proof tracks the transfer of a cubic statistic on the clicked rows to occupation in a direction on the unread rows.

Let $\Pi_g=P_g-v_gv_g^\dagger$ for $g=C,B$. In the **observed** frame put
\[
        a_i=h|(v_C)_i|^2(v_C)_i\quad(i\in C),\qquad
        M=\Pi_B D_W\bar\Pi_C,\qquad z_0=M\bar a .
\]
Extend the vector $a$ by zeros. Rescale $z_0$ to have norm at most a large fixed $K$ by radial clipping, calling the result $z$. Use zero on exceptional cases. The score is
\[
                      Y=b|z_i|^2-\|z\|^2
\]
on the next unread mode $i$. It is insensitive to the choice of top sign and equivariant at the vector level under unread rotations. We show that
\[
              \liminf \mathbb E [Y X_i]>0,
             \qquad \mathbb E[Y\,\mathbb E[X_i\mid\mathcal G]]=o(1).
                    \tag{2}
\]
The score has uniformly bounded second moments by the sphere formula after Haar rotation on $B$. Thus (2) implies (1) by Cauchy–Schwarz. To use (2), clip $Y$ at a sufficiently large constant absolute value, add a small positive constant times this clipped score to the prediction (1) of prediction.md, then project to $[0,1]$. By bounded second moments, clipping at a large constant changes the correlations with bounded variables by arbitrarily little. Expanding the squared loss gives a strict asymptotic improvement. The computation requires a matrix product and componentwise operations in addition to that prediction. Polynomially small error in the top direction suffices by the fixed gap, block masses and the polynomial Lipschitz bounds on these operations on the typical event. The constants in this existence statement can be chosen with strict slack.

## 1. Two-block sphere moments

In the tilted experiment $T$ of prediction.md with typical $n=2s,h$, let $\sigma$ be the pure pair state before prescribing the split. For a normalized state $\omega$ on the $l$-particle symmetric power in dimension $d$, its sphere law has density $D_l(d)\langle u^{\otimes l},\omega u^{\otimes l}\rangle$ against the unit sphere, as used in [feedback.md](feedback.md). Let $u$ have this law for $\sigma$. We claim for typical tilted spectra and frames
\[
                       \mathbb E_\sigma |u^\dagger M\bar u|^2
                                       \ge c_1>0 \tag{3}
\]
where $\mathbb E_\sigma$ here averages the sphere variable. This does not follow just from the occupation of the top mode because $M\bar v=0$ and $v^\dagger M=0$.

In a Takagi basis write $d_j=\sqrt{\lambda_j}$ and $m_j=v_j^\dagger M\bar v_j$, $v_1=v$. Thus the $d_j$ here are singular values, distinct from the block densities $d_B,d_C$. Denote the occupation variables in this basis by $N_j$. The antinormal formula gives
\[
 \mathbb E_\sigma[(v^\dagger u)^2 u^\dagger M\bar u]
 =
 \frac{d_1}{(n+h+b)_2}\sum_{j\ge2,\ d_j>0}
               \frac{m_j}{d_j}\,\mathbb E[(N_1+1)N_j] . \tag{4}
\]
Here $(x)_2=x(x+1)$. Only diagonal bulk terms survive by even parity, and all row and column terms at 1 vanish. For $d_j>0$, moving a pair from 1 to $j$ gives the expectation of $(a_j^\dagger)^2a_1^2$ equal to $d_1\mathbb E[(N_1+1)N_j]/d_j$, as in Section 1 of feedback.md. Zero singular values give zero directly.

Uniformly in the terms of (4), on the typical sequences of Section 2 of prediction.md,
\[
 \frac{\mathbb E[(N_1+1)N_j]}{m d_j}
                  =(\rho-x)\frac{d_j}{\lambda_1-\lambda_j}+o(1).
\]
For detail, the bulk tilting argument there gives $\mathbb E N_j^2=O(d_j^2)$ and $\mathbb E N_j=d_j^2/(\lambda_1-\lambda_j)+o(d_j^2)$ uniformly. Before reweighting, the first two moments come from the binomial series and the uniform gap. To bound the tail outside the stated $m^{2/3}$ window even with the factor $N_j^2$, apply exponential Markov at either sign of a small multiple of $m^{-1/3}$ to the centered independent sum. Inserting $N_j^2$ costs at most $C d_j^2$ in the product moment generating function, by the convergent tilted series in that one mode starting at degree one in $d_j^2$. This retains the exponential suppression after polynomial reweighting. The estimate now follows from Cauchy–Schwarz and the mean-square concentration of $N_1/m$.

Put $E=D_W-d_1vv^t$ and $L=(\lambda_1-EE^\dagger)^{-1}E$, whose operator norm stays bounded. The real part of (4) is consequently
\[
 \frac{d_1(\rho-x)}{(\rho+c+e)^2}\,
                  m^{-1}\operatorname{Re}\operatorname{tr}(M L^\dagger)+o(1).
\]
Replacing $M$ by $P_B E P_C$ changes the trace by $O(1)$ because the discarded operators have bounded rank and norm. We show that this trace has strictly positive limiting lower bound after division by $m$.

Let $E_a$ equal $E$ on both diagonal blocks and $a E$ on the two off-diagonal blocks, $-1\le a\le1$. Then $\|E_a\|\le\|E\|$ by interpolating between conjugation by the block sign and identity. The function
\[
              -\log\det H_a,\qquad
              H_a=\begin{pmatrix}d_1\mathbf1&E_a\\
                                  E_a^\dagger&d_1\mathbf1\end{pmatrix}
\]
on the doubled supported space is even and has second derivative
$\|H_a^{-1/2}H'_a H_a^{-1/2}\|_{\rm F}^2\ge\|H'_a\|_{\rm F}^2/4$ since $0<H_a\le 2$. Its derivative at one is $4\operatorname{Re}\operatorname{tr}(P_B E P_C L^\dagger)$ by differentiating $-\log\det(\lambda_1- E_a E_a^\dagger)$ and using symmetry of $E,L$. Integrating proves the required lower bound provided $\|P_B E P_C\|_{\rm F}^2/m$ stays positive. This quantity tends to $w e c\alpha>0$. Indeed the top removal costs $o(1)$ after normalization. For $D_W$, unweighted Haar gives the stated limit of the expectation since a distinct-row entry of $RR^t$ has expected squared modulus $k/[m(m+1)]$ by row phases on the input columns and the two-coordinate sphere moment of one column. The normalized squared block norm is $O(m^{-1/2})$-Lipschitz, so the convergence survives the exponential weighting as in prediction.md. This proves (3) by Cauchy–Schwarz, since $|v^\dagger u|\le1$.

Now draw the split according to $\sigma$ and let $u_C,u_B$ be the **unit** sphere variables of its normalized projection $\sigma^0$ in the two blocks. Their joint density is the diagonal symbol of $\sigma^0$ on the product of tensor powers times $D_{n_c}(h)D_{n_b}(b)$. The distribution of those directions under this mixture gives
\[
             \mathbb E |u_B^\dagger M\bar u_C|^2\ \ge c_2>0
                      \tag{5}
\]
after averaging $T$. Indeed in the original sphere variable, separate the two block lengths and directions. For quantities invariant under independent block phases the cross terms of distinct splits vanish. Conditional on a split the direction density is the one just given, and the lengths only multiply the squared expression in (3) by a factor at most one. The mixture weights are the actual split probabilities by integrating the uniform sphere resolution on each sector. This proves (5). The left side stays bounded below by a positive constant for the true split weights after averaging the clicked basis, by Section 3 of prediction.md. In applying the transfer to a lower bound, take a large enough central split window first to retain at least half the bound and use the lower ratio there.


## 2. Putting back the actual clicked basis

Fix the coarse data including the split. Work in an initial basis of $C$ and apply a Haar rotation $V$ there. Let $M_C$ be the trace-one projector on positive occupations at $n_c$. The conditional weight of $V$ is $D_{n_c}(h)$ times the trace against $M_C$ of the rotated reduced state. Let the conditional state on $B$ after this test be $\omega_B$. As usual, zero weights can be assigned arbitrary conditional states. In this paragraph let $v_C,M$ denote the quantities **before** rotation, and write $y=Vv_C$ and $a_i=h|y_i|^2y_i$. The observed vector before clipping is $z_0=M\overline{V^\dagger a}$. We show
\[
 \frac{\mathbb E N_{z_0}(\omega_B)}{n_b+b}
   = 4(1-p)^2 q_C^3\,
               \mathbb E |u_B^\dagger M\bar u_C|^2 + o(1),
           \qquad q_C=\frac{r_C}{2+\rho}>0,                  \tag{6}
\]
where $N_{z_0}(\omega_B)$ denotes the expected particle number with one-particle operator $z_0 z_0^\dagger$. The left averages the true frame weighting. The right averages the sphere law of $\sigma^0$ before rotation. The error vanishes on typical sequences of coarse data as in Section 3 of prediction.md.

First use a unit sphere variable $u_B$ for the conditional state $\omega_B$. Its mean squared overlap with $z_0$ equals $(N_{z_0}(\omega_B)+\|z_0\|^2)/(n_b+b)$ by the sphere resolution with one additional particle. The average of this overlap over the tilted frame is linear in $M_C$ because the frame weight cancels the normalization of $\omega_B$. For the coherent replacement $M_C=|\zeta^{\otimes n_c}\rangle\langle\zeta^{\otimes n_c}|$ the resulting integral draws $u_C=V^\dagger\zeta$ and $u_B$ from the joint law in Section 1 and uses a uniform completion of $V u_C=\zeta$. This follows directly from the two normalization dimensions. Write $A=v_C^\dagger u_C$, $t=|A|^2$. By Section 3 of prediction.md and the two sphere moments for one-direction occupation, $t\to q_C$ in probability under the joint sphere law on typical sequences. In particular $0<q_C<1$.

We detail the polynomial averaging needed to pass from the coherent replacement to $M_C$. As in Section 2 of feedback.md, $y=\bar A\zeta+\sqrt{1-t}\,\xi$ for uniform $\xi\perp\zeta$. Write
\[
                        B_a=a^\dagger(\zeta-Ay).
\]
Given these directions, the component of $\overline{V^\dagger a}$ along $\overline{u_C-A v_C}$ is $B_a\overline{u_C-A v_C}/(1-t)$. Its component along $\bar v_C$ is killed by $M$. The remaining part is uniform in the Hermitian orthogonal complement of the two known conjugate directions at its prescribed length. Thus, after this last averaging, $|u_B^\dagger z_0|^2$ has the term
\[
                 \frac{|B_a|^2}{(1-t)^2}|u_B^\dagger M\bar u_C|^2 .
\]
The cross term has zero mean. The other term is the squared length of the orthogonal part of $a$ times a coefficient bounded by $1/(h-2)$ by $\|M\|\le1$.

To restore $M_C$, integrate the direction $\xi$ by sphere moments and perform the linear substitution from Section 2 of feedback.md. The variables $\sqrt h\,\zeta_i$ have substituted absolute even moments $j!p^{j-1}$ for $j\ge1$ in the limit, factoring on distinct fixed sites, since $n_c/h\to1+\rho$. The noise variables $\sqrt h\,\xi_i$ contribute independent standard circular normals to leading order. The empirical polynomial calculation there gives, in factored moments,
\[
                    B_a\ \leadsto\ -2 A(1-p)t(1-t).
\]
It also gives uniform boundedness of the substituted moments up to order four of $\|a\|$ and of the second moment of the orthogonal length. The calculation applies for every fixed $u_C,u_B$ with the same uniform bounds. For $t$ near one the first displayed term can be written as
\[
   |\sqrt{1-t}\,a^\dagger\zeta-A a^\dagger \xi|^2\,
                       |u_B^\dagger M\bar u_C|^2/(1-t)
\]
where the last ratio is at most one since $M\bar v_C=0$. Thus the entire term remains uniformly bounded in substituted expectation, including exceptional sphere variables. Only a fixed number of powers of the site variables occurs, as required for uniqueness of the symbol. One may discard the vanishing-probability part away from a compact interval about $q_C$ and use the factored moments on the rest. The averaged contribution of the orthogonal length vanishes. Finally $\mathbb E\|z_0\|^2/(n_b+b)=o(1)$ since $\|z_0\|\le\|a\|$. This proves (6).

## 3. A useful extra direction in the actual experiment

Combining (5)–(6), the true expected occupation of $z_0$ restricted to central $n,h$ and typical coarse data is at least a fixed positive constant times $m$. In detail, choose a fixed central $n,h$ window with probability bounded below. All tilted statements hold uniformly along it by subsequences. The transfer of (5) keeps a fixed central split window, and the right side of (6) apart from its error is bounded. Removing exceptional coarse data of vanishing probability does not change the lower bound asymptotically. The fourth-moment bound for $\|a\|$ on the retained data implies that clipping to $K$ costs at most $O(m/K^2)$ there, since the number in a direction of arbitrary norm is at most $n_b$ times its squared norm. Fix $K$ sufficiently large. The remaining data cannot reduce this lower bound on occupation.

Apply (7) of [forecast.md](forecast.md) with $Q=z z^\dagger$ and the conditional unread state just used. The rotation of $B$ is still Haar and the whole construction is equivariant. The resulting click correlation is
\[
 \mathbb E[Y X_i]
  =\mathbb E\frac{b N_z(\omega_B)-n_b\|z\|^2}{(b+n_b)(b+n_b-1)}.
\]
The first term is positive by a fixed amount in expectation on the retained data, and the negative term is uniformly $O(K^2/b)$, including other counts. This proves the first part of (2). For the second, $z$ is orthogonal to $v_B$. Given $v_B$ after the Haar rotation in $B$ and all data before that rotation, the rotated $z$ has uniform remaining orientation. Thus the conditional mean of the score is $\|z\|^2(1-b|(v_B)_i|^2)/(b-1)$ with expected absolute value $O(K^2/b)$. Use the formula (1) of prediction.md and the uniform second moment of $Y$ to conclude. This proves (2) and the claimed improvement.

The strict gap is for **prediction risk**. The independent obstruction for joint sampling by sequential rules discarding a subset of the clicked orientations is in Section 4 of [normalized.md](normalized.md). Neither proof supplies accurate enough marginal probabilities to complete a sequential TV sampler in this regime.

