# The subtracted pressure and energy amplitudes

**Proved.** This extends [M7](pressure.md) to the zero-field **thermal** part of the pressure, including the case where the specific heat has a leading regular contribution. The energy statement in [D. Goel, Theorem 1.1 and Remark 2.8](https://hexagonmath.org/pdf/2612.04100v2) concerns logarithmic exponents and includes an ordered-side specific heat result. We prove regular variation for the two energy increments and the disordered specific heat, with additional conclusions at and across the borderline $2Y=3$. Our proof does not use an ordered-phase mass bound.

Write $u(\beta,h)=\langle B_0\rangle_{\beta,h}^+$ for a fixed bond from 0 to $e_1$, $u_c=g_1$, $P_c=P(\beta_c,0)$. Use $x\ge0$, and set
\[
 \beta=\beta_c+s/v_R,\qquad h=x/W_R,\qquad
 H_R=R^3d_R^2=v_R^2/R^3,\qquad \kappa=2Y-3.
\]
Index unoriented bonds by initial point $z_e$ and positive coordinate direction. With Euclidean cutoff put
\[
 A_{be}=\operatorname{Cov}_{\beta_c}(B_b,B_e),\quad
 C_R=\sum_{|z_e|\le R} A_{0e},\qquad D=12\pi a^2,
\]
where $a$ is the amplitude of (Q4). The following limits hold locally uniformly in $(s,x)$,
\[
\begin{aligned}
 F_R(s,x)&=R^3\left[P(\beta,h)-P_c-3u_c\,s/v_R-
                  \tfrac32 C_R(s/v_R)^2\right]\to F(s,x),\\
 U_R^{\rm en}(s,x)&=\frac{u(\beta,h)-u_c-C_R s/v_R}{d_R}
                                  \to \tfrac13\partial_s F(s,x).
\end{aligned}                                                   \tag{H1}
\]
Both limits are continuous. In the second line the field is also scaled as above. With $f(\lambda)=(\lambda^\kappa-1)/\kappa$ for $\kappa\ne0$, $f(\lambda)=\log\lambda$ for $\kappa=0$,
\[
 \begin{aligned}
 F(s,x)&=F(s,0)+\mathcal P(s,x),\\
 F(\lambda^Y s,\lambda^{3-\Delta}x)&=
          \lambda^3\left(F(s,x)-\tfrac32 D s^2 f(\lambda)\right),\\
 F(s,0)&=|s|^{3/Y}\left(F(\operatorname{sign}s,0)-
                 \tfrac32 D f(|s|^{1/Y})\right) \qquad(s\ne0) .
 \end{aligned}                                                    \tag{H2}
\]
In particular there is a prescribed logarithmic term in this normalization at $\kappa=0$. At zero field on compact negative $s$ intervals there is convergence of all derivatives in $s$. We do not infer signs of arbitrary coefficients of these subtracted functions.

## H1. Removing the first two Taylor degrees in a bounded region

First in a fixed scaled cube $D_0$ consider changing the bonds with initial points in this cube by $s/v_R$, keeping zero field elsewhere and throughout. The base law is the critical infinite lattice. For a finitely supported array of bond increments $\eta$ write
\[
 \mathcal L_R(\eta)=\log\mathbb E_c \exp(\textstyle\sum_e\eta_e B_e)
       -u_c\sum_e\eta_e-\tfrac12
             \sum_{|z_b-z_e|\le R}\eta_b A_{be}\eta_e .                  \tag{H3}
\]
For this cube perturbation the result converges as $R\to\infty$, locally uniformly for all real $s$. The linear Taylor term is removed. For the quadratic term, only separations larger than $R$ remain, and convergence follows from (V6) by Riemann sums. Here and below the use of initial points instead of both endpoints has no effect on the grid argument, which permits arbitrary arrays in a fixed larger box.

For the other degrees we give details extending [J1–J6](grid.md). Apply the pure-bond estimate (A12) of [temperature.md](temperature.md) at any real base $s$ in a compact interval. At a local shift of $s$ by $z$ the absolute norm for degrees three and above in the log transform is bounded on a fixed disk in $z$. Indeed in (J7) keep the pure-bond scalar terms and drop the second logarithm. The number of cells at scale $j$ is $O((R/\rho_j)^3)$, so (A12) sums by $3u>3$ for the grid exponent $u$. The single top logarithm is bounded by the small-norm expansion, and the final shift averaging is unchanged.

For clarity, the bound for degrees at least three gains a factor $O(\eta_0^c)$ on terms having two atoms closer than $\eta_0 R$ for some $c>0$, $1/R\le\eta_0\le 1$. Here $\eta_0$ is just a distance fraction. To verify it take the collision exponent $\tau$ of J4 smaller also than $3u-3$. In the proof of (A12), both the degree-at-least-two bounds on $u_P^0,Y_P^0$ have marked and colliding variants with the factors $\delta_j^3,\delta_j^\tau$ of J4. For $u_P^0$ retain the nonlinear sum in (J2) and sum the marked or colliding bounds for $E_A$ exactly as in (J6) and J4. There is no linear contribution. For $Y_P^0$ use the children. In degree at least three in $E_P^0$, if the collision lies in one factor use its colliding bound, using also the degree-at-least-two bound on the appropriate factor in a two-factor product. Otherwise two factors carry marks of the same cell. Use two marked bounds and sum over cells as in J4. Again for a two-factor product one marked bound has degree at least two. Products of three or more retain three powers of $M_j$ even after marking by the convergent majorant. Thus the colliding part of (A12) gains $\delta_j^\tau$ and sums to $O((\rho_\nu/R)^\tau)$. The top log uses J5's collision estimate. The same shift averaging with a common cell gives the assertion.

At $s=0$ this suffices for Taylor convergence by (V6), as in J6. For every real $s$ in a compact interval the uniform bounds for degrees three and above give bounded analytic **third derivatives** on fixed smaller disks. Normal families and uniqueness along the interval give convergence of the third derivatives. Integrate back using the critical coefficients. This proves the claim on (H3). It does not assume that the full quadratic part is bounded.

## H2. A uniform local subtraction

For any finite array $|\eta_e|\le S/v_R$ and any $b$, one has
\[
 \left|\partial_{\eta_b}\mathcal L_R(\eta)\right|
 =\left|\langle B_b\rangle_\eta-u_c-
       \sum_{|z_e-z_b|\le R} A_{be}\eta_e\right|\le C_S d_R .           \tag{H4}
\]
Indeed interpolate just the indicated nearby interactions, starting at criticality. Throughout the interpolation the sum of absolute differences between the current and critical covariances with $B_b$ in this range is at most $C_S H_R$. Up to a sufficiently small fraction of $R$ use (R2) on a chart of radius $c_S R$ where (A2), (A7) apply. The error sums by
\[
   \sum_{r\le R,\ r\ {\rm dyadic}} r^3d_r^2(r/R)^k\le C H_R,\qquad
                     2\ell+k>3,\quad 1<k<\ell.                        \tag{H5}
\]
At bounded distances the same error $O(R^{-k})$ follows from the proof of (R2) by enclosing all marks in a fixed cube, using a constant bound on all local products, (A7) for the far terms and bounded derivatives for the bounded number of near ones. At larger distances up to $R$ use disjoint conditioning cubes at a small multiple of $R$ and (A2), giving $O_S(d_R^2)$ per covariance. Integrating costs $O_S(H_R/v_R)=O_S(d_R)$. All exterior changes cost another $O_S(d_R)$ by (A2) in a smaller chart. This proves (H4).

## H3. Separated cubes

Work in an infinite critical lattice, first shifting bonds indexed by initial points in a large cube of side $n(L+6)R$, $L,n$ positive integers. Tile it by cubes of side $(L+6)R$. In each retain just the concentric cube of side $LR$ for initial points, with half-open intervals. All shifts used are $s/v_R$. By (H4), omitting the gaps costs $O_S(n^3 (L+6)^2)$ in (H3), since at most $C n^3(L+6)^2 R^3$ bonds change and $d_R/v_R=R^{-3}$.

For the retained increments the two subtractions are additive over cubes. The log transform differs from the sum of the separate log transforms by at most $C n^3 (L+6)^2$. Indeed a separating shell at distance $2R$ from a retained cube has $O((L+6)^2)$ patches of diameter at most a small fixed fraction of $R$. For this shell and the spins of the retained bonds, the **critical** log cross ratio of any assignments has absolute value at most $C (L+6)^2$. Apply (G5) and the additive log odds bound after it, with the patches on the shell and all other spins of a patch comparison at distance at least $R$. More explicitly, the other patches may be common pins in each comparison and the set opposite the changing patch consists of the retained spins. Consequently the conditional expectation of the positive exponential on one cube given any separating shell is within factors $\exp(\pm C(L+6)^2)$ of its unconditional expectation. The exterior increments do not affect this conditional law. Remove one cube at a time and multiply these inequalities. This argument works for shifts of either sign.

Divide by $n^3(L+6)^3$ and send $n$ to infinity for fixed $R,L$. The full expression tends to $F_R(s,0)$. Indeed the critical log transform per site tends to the pressure difference by the surface cost of deleting the bonds across the boundary, and the truncated quadratic per site tends to $\tfrac32 C_R(s/v_R)^2$ by cubic symmetry. Thus $F_R(s,0)$ is within $O_S(1/L)$ of $(L+6)^{-3}$ times (H3) for one retained cube. This proves convergence by H1. Add (M7) to obtain the first line of (H1).

By (Q4), summing over the three orientations and integrating the radial power on a fixed annulus,
\[
                (C_{\lfloor\lambda R\rfloor}-C_R)/H_R\to D f(\lambda).
                                                                         \tag{H6}
\]
The coefficient $12\pi$ comes from three positive directions and the sphere's area. Use (V5) and (V1) to change $R$ to $\lfloor\lambda R\rfloor$ at fixed physical parameters. Formula (H6) gives (H2), including its sign. In particular $F(s,0)$ is differentiable at zero with derivative zero since $3/Y>1$. For $s\ne0$, (H2), (M7), (M3) of the pressure file and analyticity in the positive field variable give continuous differentiability in $s$ also when $x>0$. More explicitly use (H2) with $\lambda=|s|^{1/Y}$ and evaluate $F(\pm1,x |s|^{-(3-\Delta)/Y})$. Continuity of $M$ down to zero suffices for the first derivative there.


## H4. Local estimates in small magnetic fields

We show that (H5)'s covariance error bound holds also with individual real fields of magnitude at most $X/W_R$ throughout the chart, and arbitrary exterior. Fix an array of couplings in the window $|\eta_e|\le S/v_R$. Use (A2), (A7) on scales up to $c R$ with $c$ small depending on $S,X$.

First, in a cube of radius $j\le cR$ with arbitrary boundary assignments, the central spin mean is bounded in modulus by $C\sqrt{g_j}$, and the central bond mean has oscillation at most $C d_j$. To see the first assertion put in the fields in the inner half cube last. Before that the bound follows from (A2). The absolute derivative in a field at distance $l$ within that half is at most $C g_{1\vee l}$ by the zero-field upper bound of [DSS, Corollary 1.3](https://arxiv.org/pdf/2107.09243) and disjoint conditioning in the resulting zero-field cube. Thus the additional cost is $C X U_j/W_R\le C'\sqrt{g_j}$, where $U_j=j^3g_j$ as in (A1).

For a bond apply induction in $j$ with proposed oscillation bound $A d_j$. Again without fields in the inner half the bound is $C d_j$. The derivative in a field at distance $l$ there has modulus at most $C A d_l\sqrt{g_l}$ for $l\ge1$, using the bounded interpretation at zero or bounded distance. Indeed condition on disjoint small cubes of radii comparable to $l$ at the two marks. Each conditional mean has the indicated oscillation bound by the preceding spin estimate or the induction. The covariance is that of the conditional means. The resulting change is at most
\[
        C A X W_R^{-1} \sum_{l\lesssim j,\ l\ {\rm dyadic}} v_l\sqrt{g_l}
                 \le C' A X (W_j/W_R)d_j .
\]
Use $\ell>p_+/2$. Choose $c$ sufficiently small using (A1+) so the changes for two boundaries cost at most $A d_j/2$, then take $A$ sufficiently large. The induction starts with the absolute estimates at bounded radii. The argument also controls the change on adding the inner fields with fixed boundary.

Consider now the change in the bond-bond covariance at distance $r\le c' R$ upon adding magnetic fields, with the same interactions. We claim an error at most
\[
                    C_{S,X} d_r^2 (r/R)^k                           \tag{H7}
\]
with $r=1$ used also at distance zero. Take a chart of radius $cR$ about the first mark and $c'$ small enough. Fields outside the half chart can be left arbitrary, using (R2) before adding the remaining fields. Strictly, this gives (H7) for comparison with the critical covariance by the triangle inequality. Add the remaining fields **from the outside in**. The derivative is the third joint centered moment of the two bonds and the corresponding spin, by (R3).

* For a spin far from both marks at distance $l\gg r$, the chart enclosing the two marks up to a small multiple of $l$ still has zero fields. The conditional mean of the centered product of the bonds has oscillation at most $C d_r^2 (r/l)^k$ by the orbit argument of R1, using the unconditional means at this step as the fixed subtractions. The current means are mixtures of inner conditional means, as required there. Condition also on a disjoint small cube around the spin, where its conditional mean costs $C\sqrt{g_l}$. Thus the sum of the integrated costs of these terms is at most
\[
            C X d_r^2\sum_{l\lesssim R,\ l\ {\rm dyadic}}
                              (r/l)^k W_l/W_R
                         \le C' X d_r^2(r/R)^k .
\]
Here take $k$ smaller than $3-p_+/2$ as well as $\ell$.
* For a spin within a fixed multiple of $r$ and at nearest distance $l\le r$ plus bounded rounding, disjoint conditioning at scales $l,l,r$ gives $C\sqrt{g_l} d_l d_r$. At bounded $l$ use the trivial bound on the close pair and condition around the other bond. For distances comparable to $r$ the cost is $C\sqrt{g_r}d_r^2$. Thus the total after integration is bounded by $C X d_r^2 W_r/W_R$ as in the preceding induction.

This proves (H7) for the comparison with criticality, including arbitrary exterior fields. Disjoint conditioning also bounds each covariance by $C d_R^2$ for the remaining distances up to $R$ in a full chart. Consequently the sum of absolute covariance errors through distance $R$ is $O_{S,X}(H_R)$ as claimed. The proof is local and works throughout large finite cubes away from their boundary.

## H5. Taking the thermal derivative

In a large finite plus box with constant $\beta,h$ the second derivative of the pressure in $\beta$ is a sum per site of nonnegative covariances by Griffiths. Boundary interactions with exterior plus spins have the same positivity. Keep only first bonds in the bulk, at distance at least $3R$ from the boundary, and second bonds with initial point within $R$. By H4 this gives at least $3 C_R-O_{S,X}(H_R)$ in the infinite-volume lower bound. More precisely, for fixed $R$ the finite bound has an additional $o(1)$ as volume tends to infinity, uniformly for the parameters under consideration, from the surface fraction. Rescale by $R^3/v_R^2=1/H_R$ and subtract the quadratic as in (H1). For some $C$ uniform on each parameter rectangle this proves
\[
 F_R(s',x)\ge F_R(s,x)+3(s'-s) U_R^{\rm en}(s,x)- C (s'-s)^2 .         \tag{H8}
\]
Integrate the finite-box lower bound between the parameters and pass to the limit by plus exhaustion and the bulk average argument of L1 in [gains.md](gains.md).

At every point where $F$ is differentiable in $s$, (H8) implies the desired energy limit also along sequences approaching that point. Use the two difference quotients with increments $\pm\delta$, apply locally uniform convergence of the pressures, then let $\delta\downarrow0$. This settles all cases except $s=0,\ x>0$.

For these last points we show that, at fixed $L\ge 4$ and $s$ sufficiently small depending on $L$,
\[
  \left| U_R^{\rm en}(s,x)-U_R^{\rm en}(0,x)\right|
       \le C_{L,X}|s|+C_X L^{-1/2} .                                  \tag{H9}
\]
In the first law set just the interactions in $Q_{LR}$ back to critical. At distances through $R$ from the bond the integrated error after linear subtraction is at most $C_X |s|H_R/v_R$ by H4. From $R$ to $O(LR)$ it is bounded by $C_X L^3 |s| H_R/v_R$ by pairwise disjoint conditioning at a small multiple of $R$. This interpolation may first be done in larger finite boxes. To compare the resulting law with that at $s=0$, use an intermediate inner cube of radius $c_X R$ about the bond. In the critical graph with the given fields the log cross ratio between its layer and the layer at $LR$ is at most $C_X\sqrt{g_{\lfloor LR\rfloor}/g_{\lfloor c_X R\rfloor}}\le C_X' L^{-1/2}$ by (G5) and (A1), choosing $c_X$ small. Indeed the conditional law given the outer layer in this comparison has unchanged critical interior, and we may use the critical reference chart with arbitrary fields to compare any assignments on the outer layer. The estimate gives variation distance $O_X(L^{-1/2})$ at the inner layer for any two exterior mixtures. By the oscillation estimate of H4 the change in the central bond mean is therefore at most $C_X L^{-1/2}d_R$. This proves (H9).

By (H9), along any sequence $R\to\infty,\ x_R\to x>0,\ s_R\to0$, compare $U_R^{\rm en}(s_R,x_R)$ with $U_R^{\rm en}(\delta,x_R)$ for small fixed $\delta\ne0$. Their limiting discrepancy in absolute value is bounded above by $C_{L,X}|\delta|+2 C_X L^{-1/2}$. First taking $L$ large and then $\delta$ small proves convergence to a common value. It also shows that $\partial_s F(\delta,x)/3$ has the same limit from both sides of zero. The one-variable mean value theorem proves differentiability at zero. The convergence just proved along all converging sequences implies continuity of the limit and local uniformity, proving (H1).

For $s<0,\ x=0$ the convergence is analytic locally in $s$. On a fixed small disk about any negative $s_0$, (A9) gives a uniform bound for the remainders beyond the quadratic at $s_0$, since the first crossing at $|s_0|/v_R$ is comparable to $R$. The lower coefficients are bounded by evaluating at three real points. Thus normal families and real convergence prove the assertion about all derivatives.

## H6. Consequences at zero field

Take $t>0$ tending to zero, $R=n(t)$ as in (Q1), $t v_R\to1$, and write $u_\pm=u(\beta_c\pm t,0)$. Let $u'_-$ denote the derivative with respect to **$\beta$** on the disordered side, evaluated at $\beta_c-t$. From the derivative limits,
\[
 \frac{u_\pm-u_c\mp t C_R}{d_R}\longrightarrow \frac{\partial_s F(\pm1,0)}3,
      \qquad
 \frac{u'_- - C_R}{H_R}\longrightarrow\frac{\partial_s^2 F(-1,0)}3 .
                                                                         \tag{H10}
\]

* For $\kappa>0$, $C_R/H_R\to D/\kappa$. This follows by (H6) and summing the dyadic inner tail by (X2) with relative exponent loss sufficiently small. Thus $|u_\pm-u_c|/d_R\to b_\pm$ with $0<b_\pm<\infty$ by (R1), and $u'_-/H_R\to (E/Y)b_-$. For the last identity the pressure including its leading quadratic converges to
  $F(s,0)+\tfrac32(D/\kappa)s^2$, homogeneous of degree $3/Y$ on each half-line by (H2). Differentiate it at $s=-1$.
* For $\kappa\le0$, $H_R=o(C_R)$ and $C_R$ is slowly varying. For $\kappa<0$ this follows by summability via (X2), and for $\kappa=0$ apply (H6) with an arbitrarily small fixed $\lambda>0$ and use positivity, then use (H6) again for slow variation. Consequently $|u_\pm-u_c|\sim t C_R$ and $u'_-\sim C_R$. If $\kappa<0$, $(C_\infty-C_R)/H_R\to-D/\kappa$ by the analogous outer summation. In this case the subtracted pressure with $C_\infty$ in place of $C_R$ has a limit homogeneous of degree $3/Y$ on each half-line. We do not claim the two amplitudes of that remainder are nonzero.

In all cases the absolute energy increments and the disordered specific heat are regularly varying in $t$ with respective indices $1-\alpha$ and $-\alpha$, $\alpha=\max(2-3/Y,0)$. In particular
\[
 \frac{t u'_-}{u_c-u_-}\longrightarrow 1-\alpha,\qquad
 \frac{u_+-u_c}{u_c-u_-}\longrightarrow
              \begin{cases} b_+/b_- &\kappa>0,\\ 1&\kappa\le0.\end{cases}
\]
Under [P](../powers/README.md) and $\kappa=0$, (Q4) with $d_R\sim c_d R^{-3/2}$ gives $C_R\sim D c_d^2\log R$ by summing dyadic annuli. No assumption on the sign of $\kappa$ is made in (H1)–(H10).

**Numerical.** [energy_scales.py](../tests/energy_scales.py) and [output](../tests/energy_scales.txt) test the separated-exponential comparison, the subtracted derivative integral, the lower second derivative bound by restriction, the field derivatives and the dilation algebra including the marginal case. Further checks of the grid, the mixing comparison and third cumulants are in [grid.py](../tests/grid.py), [joint.py](../tests/joint.py), with their adjacent outputs.

