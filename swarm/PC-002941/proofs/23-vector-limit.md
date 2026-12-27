# 23. Resolving the transverse modes

**Proved.** Here we finish (19.4)–(19.5). We use the estimates in Sections 20–22 on individual matrix entries inside the same expansion as in Sections 17–18. Special care is needed for the signs and order of the matrix multiplications, the covariance on nonconsecutive pairs, and recovering the cross measures.

## 23.1 Dispersion shift and damping

For the limit in (22.2) put
$$
 S_\infty(u)=\chi(u)^2\int\chi(v)^2
       \mathcal H_\infty(u,v;\rho_*)[P_*^{-1}(v)]\,\frac{dv}{(2\pi)^d}.
 \tag{23.1}
$$
This uses the distribution in (22.6) and $\rho_*=1/m^2$. In particular
$$
         S_\infty(u)=(b_{\rm M}+i c_{\rm M})\mathbf1
                  \quad (|u|\le L)
 \tag{23.2}
$$
with $b_{\rm M}$ real and $c_{\rm M}$ from (19.2). Indeed $D_{\rho_*}(u)=\mathbf1$ in this ball. The two factors of $D_{\rho_*}(v)$ commute with $P_*^{-1}(v)$, since $C_0$ is scalar, and are identity near the sphere. Their product with the inverse is a radial combination of $T(\hat v)$ and $\Pi(v)$, whose angular averages are $(d-1)\mathbf1/d$ and $\mathbf1/d$ by symmetry and trace. Apply $\mathfrak C[\mathbf1]=\alpha_*\mathbf1$ from (22.2). Only the term $i\pi T(\hat v)\delta_{\rm D}(|v|^2-1)$ in $P_*^{-1}$ contributes to the imaginary part. The radial factor is $1/2$, giving exactly (19.2). The whole $S_\infty$ is bounded and smooth by (22.2) and the smooth cutoff.

For a mode of Section 19.4 set
$$
 \begin{split}
      E_{*,j}&=E_{0,j}-\Gamma b_{\rm M}/m^2,\\
      z&= E_{*,j}+\Gamma\zeta,\qquad
        \rho=z/\kappa^2,\qquad h=\operatorname{Im}\zeta,\qquad
        \eta=h\Gamma,\qquad\delta=h\kappa^d .
 \end{split}
 \tag{23.3}
$$
Use $|\operatorname{Re}\zeta|<1$, $h_0<h<2h_0$ for now. Define $S$ by the following fixed point equation, with (22.7):
$$
 S(u)=\chi(u)^2\int\chi(v)^2
       \mathcal H_\kappa(u,v;\rho)[\mathcal R_S(v)]\,\frac{dv}{(2\pi)^d}.
 \tag{23.4}
$$
This is the scaled form of (17.1), with the resolvent **between** the centered insertions. Indeed $\Sigma(q)=\Gamma S(q/\kappa)$ and
$$
 r(q)=[A_z(q)-\mu(q,z)-\Sigma(q)]^{-1}
                      =\kappa^{-2}\mathcal R_S(q/\kappa)
 \tag{23.5}
$$
on the support, and $t^2\kappa^{d-2}=\Gamma$. Outside the support use $\mu=\Sigma=0$.

At $S=0$ and at $S=S_\infty$ the right side of (23.4) converges uniformly to $S_\infty$ by (22.2), (22.6)–(22.10) and $\rho-\rho_*=O(\sqrt\kappa)$. For the uniform assertion over output $u$ use the uniform derivative bounds and the explicit finite sum of separated $u,v$ factors in the limiting (22.2). The $O(\kappa^\beta)$ error (decreasing $\beta$ if necessary) times the $L^1$ bound tends to zero. On a fixed ball in sup norm of radius $2+2\|S_\infty\|_\infty$ the right side of (23.4) is Lipschitz with constant at most $C\kappa^d/\delta=C/h$ for large $h_0$. Use the inverse difference identity, (22.2) and the two squared-norm bounds in (22.8) with Cauchy–Schwarz. Take $h_0$ so that this is below $1/2$. For sufficiently small $\kappa$ this defines $S$ by contraction and
$$
                         S=S_\infty+o(1)
 \tag{23.6}
$$
uniformly, since $S_\infty$ is an approximate fixed point. All the constants may be chosen before taking $h_0$ large, with the smallness threshold for $\kappa$ depending on $h_0$. The solution has smooth compact support at each fixed $\kappa$ by differentiation of the output in (23.4). We only use a sup bound on $S$ in estimating graphs.

At $q=p$ multiply the matrix in (23.5) before inversion by an exact unit kernel vector $a_j$ at the real root $E_{0,j}$ of (19.11). By (19.10), the variation from the change in $z$ is
$-m^2(z-E_{0,j})\mathbf1+O(\sqrt\kappa\,|z-E_{0,j}|)$ on the full matrix, and $\Sigma(p)=\Gamma[(b_{\rm M}+i c_{\rm M})\mathbf1+o(1)]$. Its action on $a_j$ thus gives $-\Gamma(m^2\zeta+i c_{\rm M})a_j+o(\Gamma)$. The same estimate holds acting from the left with $a_j^*$ since the real root matrix is Hermitian. Use $\|r(p)\|\le C/\eta$ from (22.8) **before** passing from $a_j$ to $e_j=a_j+O(\sqrt\kappa)$. We obtain
$$
 \begin{split}
    \Gamma r(p)e_j &=-e_j/(m^2\zeta+i c_{\rm M})+o(1),\\
    \Gamma e_j^* r(p) &=-e_j^*/(m^2\zeta+i c_{\rm M})+o(1).
 \end{split}
 \tag{23.7}
$$
These estimates cover exact degeneracy and arbitrarily close branches without dividing an error by the branch spacing.

## 23.2 Vector expansion

In (17.4) use the matrix-column version $v_0=\mathbf1$, so $v_j$ here denotes a map from constants to the stationary space. Take $R=r(D+p)$ from (23.5) and $W=U-\mu(D+p,z)$, centered as in (20.7). We claim the norm estimates (17.5) with $\|P_0 v_j\|$ in the second estimate, where $j$ in the recurrence is an iteration count. We give all changes required in the proof.

1. Use the lift in Section 20.2 and split the centered insertions as in (20.7). For an adjoint first rewrite the **whole** adjoint operator at $\bar z$ by adjoint symmetry, then use the same output splitting. On the intervening edges one has the smooth compactly supported multipliers $\chi^2 r$ or $\chi^2 r^*$, with $\chi^2 r^* r$ on the middle edge of the squared norm. The exterior mean multiplier acts from the left. For fixed order and $\kappa>0$ these Fourier formulas are justified as in (17.9). To detail the moving-cluster case, each centered piece is supported on output cubes within bounded distance of its index, and obeys summable block bounds with all displacement moments on the input by (20.4), also for its subtracted mean. Thus a composition between two planes with final output integrated on the unit cube converges absolutely in the sums of local $L^2$ bounds, since the edges are Schwartz. By translating the labels and coordinates in the final expectation, fixing the last piece's index to zero and integrating over all its output is equivalent to summing all possible last indices with final output on the unit cube. The translated cubes partition space and the two exterior plane phases cancel under the common shift. Fourier inversion of the edge kernels now gives (17.9) with (20.7), entry by entry. One can first truncate to finitely many anchors and then sum with arbitrary power decay by integration by parts, using the fixed-$\kappa$ derivative bounds of Sections 20–21. This also justifies the common-translation sums as in Section 17.3. All net momenta have norm $\le4L l\kappa<2\pi$ for the lengths considered. Hence (17.8) holds without reciprocal translations.

2. Expand the internal vector indices, at cost $C^l$, and take cumulants of the scalar entries. For any two-position block the momenta are of the form $(\kappa u,\kappa v)$ and $(\kappa w,\kappa y)$, ordered as output, input, with $v-u+y-w=0$. Its factor (17.7) is uniformly bounded even when $w\ne v$. Indeed repeat the second identity of (22.5) with the corresponding scalar entries of $N_l^\kappa(u,v;\rho)$ and $N_l^\kappa(w,y;\rho')$, $\rho'$ equal to $\rho$ or $\bar\rho$ and similarly for the first factor. In the common translation the two phases cancel precisely by the stated equality. The $L^2$ bounds in (22.4) prove the uniform estimate. For a consecutive same-side pair one has $w=v$, $y=u$ after choosing the later position on the incoming half as the representative. Summing the indices between the two insertions in order gives (22.1) with $Q=r(q')$. The free edge integral and cutoffs then give (23.4) with scale $\Gamma$, exactly $\Sigma$ as in Section 17.4. The adjoint half gives the adjoint of the resulting operator by reversing the two-position product, hence $\Sigma^*$. All consecutive-pair exclusions apply including endpoints. No commutation with a matrix from a different position is used.

3. For blocks of size $s\ge3$ use (21.1). The additional power cost for all of them is at most $\kappa^{-15\varepsilon E}$ with $\varepsilon=1/100$ by $\sum_{s\ge3}s\le3E$ counted over those blocks. Their remaining cost together with all pair factors is $C^l l^{CE}$. In (18.1) use
$$
 b(q)=\eta\|r(q)\|\mathbf1_{\{|q|\le 2 L\kappa\}},\qquad
                         v=\kappa^d\delta=h\kappa^{2d}
$$
for the two graph bounds. Equation (22.8) gives (18.1) with these definitions including the ray estimates on $[0,2L]$ after scaling. In the triple integral (18.2) take the scaled annular width $\kappa^{1/4}$ since the branch displacement is $O(\sqrt\kappa)$ by (22.9). Outside this annulus $b(\kappa x)\le C\delta/\kappa^{1/4}$ by (22.6), (22.9) and the bounded $S$. The angular estimate of Section 18.1 gives a measure $O(\kappa^{1/16})$. Absorbing the same logarithms gives (18.2) with $\kappa^{1/32}$ and its fourth-factor version with $\kappa^{1/64}$.

4. Sections 18.2–18.3 now apply to this very same path quotient. In (18.6) use $\kappa^{J/64}$ for the selected leaves. The identity (18.7) still holds, now with $t=\kappa^2$. The factor
$$
                v^{1/2}\kappa^{-15\varepsilon}
                         =\sqrt h\,\kappa^{d-15\varepsilon}\le\kappa
$$
for sufficiently small $\kappa$ absorbs the entire additional power cost per unit of $E$. Thus $D_0\le C(J+E+1)$ and $E+J\ge1$ for the mean again give (17.5) for some fixed $c_1>0$. This argument works for each entry of the mean and each squared column norm, hence for the claimed norms.

Use $P_N=(\sum_{i=0}^N v_i)r(p)$, multiplying from the right. Equation (17.6) has the corresponding order of factors, with identity on constants as the first term. Since $\|W\|\le C t$, $\|\Sigma\|\le C\Gamma$ and $t/\Gamma=\kappa^{-d}$, choose $h_0$ and then $A_1$ as there. The residual tends to zero and, by the exact inverse bound in Section 19.2,
$$
             \Gamma\|G_p(z)-r(p)\|\to0
 \tag{23.8}
$$
on the specified open set. In particular both assertions of (23.7) hold there with $G_p$ in place of $r(p)$.

## 23.3 Recovering the physical matrix

Write $\mathsf P(dE)$ for the weighted spectral projections of $H_p$ in (19.3). On transverse constants define the matrix measure
$$
                  d\mu_{b,e}(E)=\langle b,\mathsf P(dE)e\rangle_w.
$$
It is positive in the matrix sense. Since $H_p e=\kappa^2 w^{-1}e$ on such constants, $b^*G_p(z)e$ is the transform of $(E/\kappa^2)^2\,d\mu_{b,e}(E)$ and $b^*\mathcal A_p(s)e$ is the integral of $e^{-is\sqrt E}$ against
$$
                      d\nu_{b,e}=(E/\kappa^2)\,d\mu_{b,e}.
 \tag{23.9}
$$
Here $\nu$ is positive in the same sense, of total matrix mass identity, since $\langle w^{-1}b,e\rangle_w=b^* e$. Both the transformed and the signal measures have uniformly bounded variation on unit input and output, by Cauchy–Schwarz for the spectral projections and the bounds on $w,w^{-1}$. The signal measures give zero mass to the kernel.

Fix a branch $j$ and scale by $x=(E-E_{*,j})/\Gamma$. For $b=e_i$, $e=e_j$, along any sequence of $\kappa$ tending to zero take vague subsequential limits of the transformed measures in this variable. Bounds on variation suffice, or use polarization of positive measures and the argument of Section 18.4. By (23.7)–(23.8) and analytic continuation the limiting transform everywhere upstairs is
$$
               -\,\frac{\mathbf1_{\{i=j\}}}{m^2\zeta+i c_{\rm M}} .
$$
The row estimate in (23.7) and adjoint symmetry give the conjugate formula downstairs (conjugate the value at $\bar\zeta$). This also identifies off-diagonal **complex** measures, since the difference between the two transforms at conjugate arguments divided by $2\pi i$ gives the Poisson convolution. Thus the scaled vague limit is $\mathbf1_{\{i=j\}}/m^2$ times the Cauchy probability law of scale $c_{\rm M}/m^2$ as in Section 18.4. This proves the first line of (19.4) and the corresponding vague limit for (23.9) with the prefactor $1/m^2$ removed. In that last step use $\kappa^2/E\to m^2$ uniformly on compact scaled sets.

For $i=j$, equality of total masses gives tightness of the scaled signal measures for branch $j$. For $i\ne j$ their variation outside any compact set in this same scaling is at most the square root of the $j,j$ mass there, by Cauchy–Schwarz and total $i,i$ mass one. Hence those measures converge weakly to zero. For $s=2\kappa T/(m\Gamma)$,
$$
            s(\sqrt E-\sqrt{E_{*,j}})
            =\frac{2\kappa}{m(\sqrt E+\sqrt{E_{*,j}})}\,T x\to T x
$$
uniformly on compacts in $T,x$. The argument of Section 18.4 yields the second line of (19.4) for every column, uniformly on compact scaled times. In an orthonormal basis each column has its own real phase and the same limiting modulus. There are only finitely many columns so (19.5) follows. All estimates in the proof are uniform in the unit propagation direction. In particular one can take sequences of directions in the convergence and compactness arguments.

**Numerical.** [The vector tests](../data/check_linewidth.txt) include a check with noncommuting matrices of the order of multiplication in (17.6), (23.5) and the finite-rank counterpart of (23.9). [The graph tests](../data/check_resolvent.txt) concern the dimension-independent combinatorics and the small angular integrals. These tests play no role in assigning a positive sign to (19.2), which follows from (12.13).
