# 24. Explicit dilute limits of the bulk linewidth coefficients

**Proved.** For the first law of Section 19 and also (8.1) the coefficients in Sections 10–13, 16 and 19 have a simple small-$a$ interpretation. In particular the interactions **within the separate pairs** give their leading terms with errors that can be estimated in a norm controlling the entire covariance sum. We give this second limit to make the size of the effect explicit and to give a target for large-sample calculations. In the wave results the geometry $a$ is always kept fixed as the momentum tends to zero. This section subsequently lets $a$ decrease in the coefficients. We use the laws with lattice order here.

## 24.1 Formulas

Use a family index $l$, its vector $v_l$, its center offset $\sqrt a\,u_l$ before the correction $c_{l,j}v_l$, and $A_{l,j}=a X_{l,j}$ with $X_{l,j}$ uniform on $[1,2]$. For one such uniform variable $X$ define
$$
 b_l=2|v_l|,\qquad n_l=v_l/|v_l|,\qquad
 R_l=d n_l n_l^T-\mathbf1,\qquad
 \Phi(x)=
 \begin{cases}
        -\log |x|/(2\pi)&d=2,\\
        1/(4\pi |x|)&d=3 .
 \end{cases}
$$
As elsewhere $f=|B_r|$, $r=a^{1+1/(2d)}$, $s_d=|\mathbb S^{d-1}|$, $c_\lambda=(1+\lambda/d)^{-1}$. With $\sigma^2$ of (10.9) and $M_l$ of (12.5) we have
$$
 \begin{split}
   \frac{\sigma^2}{(2 f^2 a^{2-d})^2}
      &= V_{\rm s}+O(a^{(d-1)/2}),
                 &V_{\rm s}&=\sum_l\operatorname{var}\Phi(b_l X),\\
   \frac{M_l}{2 f^2 a^{-d}}
      &= \frac{\lambda^2 c_\lambda^2}{s_d b_l^d}
               (X_{l,0}^{-d}-\mathbb E X^{-d}) R_l+O_{L^2}(\sqrt a),\\
   \frac{\alpha_*}{(2 f^2 a^{-d})^2}
      &= V_{\rm E}+O(\sqrt a),
                 &V_{\rm E}&=\frac{(d-1)\lambda^4 c_\lambda^4}{s_d^2}
             \operatorname{var}(X^{-d})\sum_l b_l^{-2d}.
 \end{split}
 \tag{24.1}
$$
In $\Phi(b_l X)$ we use the radial value. The last line uses (19.2) and $\operatorname{tr}(R_l^2)=d(d-1)$. For (8.1) it defines the analogous trace average even without cubic symmetry. At fixed nonzero contrast $V_{\rm s},V_{\rm E}$ are strictly positive. Explicitly $\operatorname{var}(\log X)=1-2(\log 2)^2$, $\operatorname{var}(X^{-1})=1/2-(\log 2)^2$, and $\operatorname{var}(X^{-d})=1/24,17/320$ for $d=2,3$ respectively, by integrating on $[1,2]$. One also has
$$
              C_0=2f\lambda c_\lambda\,(\#\text{families})\,\mathbf1
                    +O(f\sqrt a)
 \tag{24.2}
$$
for the static matrix of (11.3).

## 24.2 Scalar calculation

Let $G$ be the spatial kernel of $r_0(D)$ in (10.7). It equals $\Phi$ plus a smooth function on bounded sets. Indeed $-\Delta\Phi=\delta_0$ by the flux normalization, and the Fourier transform of the difference is compactly supported, including any choice of the additive constant for $d=2$. At infinity $G$ and its derivatives decrease rapidly as in (9.3). The scalar variable averaged over cell $j$ in (10.9) may be replaced by
$$
                  Y_j=\int_{Q_j} I(x)(G*I)(x)\,dx .
$$
The right-hand $V$ may be replaced by $I$ since $r_0$ kills constants. The subtracted term from the left-hand $V$ is a cell integral of $\bar I(G*I)$, a stationary field with a gap at zero. It has zero variance per unit volume for sums over large integer cubes. For example its cell integrals have rapidly decreasing covariances by locality, and their sum is zero by (10.8) for this field at $q=0$, using continuity of the density there and its vanishing at low frequencies. The periodic part integrates to a constant. Cauchy–Schwarz on sums shows that this replacement preserves (10.9).

In $Y_j$ all self terms are constants, by translation. The singular part of the two directed terms connecting the members of a pair is exactly $2 f^2\Phi(2A_{l,j}v_l)$ by the harmonic mean-value property twice. Thus after subtracting a constant it contributes $2 f^2 a^{2-d}\Phi(b_l X_{l,j})$. Other singular terms in the same cube involve distances $\gtrsim\sqrt a$. Their gradients in the displacements are bounded by $C f^2 a^{(1-d)/2}$. The smooth remainders have bounds $C f^2$, as do the interactions with other cubes times a rapidly decreasing kernel in the index difference. These are gradient estimates in the centers, obtained by translating the integration balls to the origin. All displacements caused by varying one normalized label have deterministic absolute derivative majorants of mass $C a$ when summed over the labels acting on a given center, by Section 1.2. Thus after division by $2 f^2 a^{2-d}$ the remaining random part $Z_j$ has a deterministic bound
$$
           \sum_{i,l}\operatorname{osc}_{X_{l,i}} Z_j
                    \ \le\ C a^{(d-1)/2} .
 \tag{24.3}
$$
Here an oscillation is the supremum over changes in that coordinate and all values of the others. The power follows from $a\cdot a^{(1-d)/2}/a^{2-d}$. The use of the supremum inside the sum is justified by the common kernel majorants in Section 1.2.

The square root of the covariance sum of $Z$ is at most the left side of (24.3). Indeed sum over a cube of indices, expand in the orthogonal label differences of (12.1), and bound each projection by the corresponding oscillation summed over that cube. For each type of label the $\ell^2$ norm over sites of the resulting sum is bounded by its majorant mass times the square root of the cube volume, by the triangle inequality for translates. The variance per volume tends to the covariance sum by rapid locality. Apply the triangle inequality for standard deviations also to the leading term. Its normalized form is a sum of independent variables in each cell and is independent across cells. This proves the first line of (24.1).

## 24.3 The static matrix in a stronger norm

Keep the static matrix field $F=F_0$ of Section 11. For one label at the origin let $i,j$ here denote two of its possible values in $[a,2a]$, with the other inputs fixed. Use $d(i,j)=\int F_i^*(w_i-w_j)F_j$ as in (12.9). We need a version of (12.12) **before** averaging over the labels. With $B(i)$ denoting its matrix of stresses for unit change in the selected, unnormalized $A_{l,0}=i$, we have
$$
                       d(i,j)=\int_j^i B(x)\,dx
 \tag{24.4}
$$
for a.e. pair of values and remaining inputs.

Here are details. First keep $a$ fixed. On compact subintervals in $i$, $(d(i+h,j)-d(i,j))/h=d(i+h,i)/h$ by additivity. The latter converges to $B(i)$ in $L^2$ of the parameters and labels. To upgrade the proof of (12.11)–(12.12), use the $\|\cdot\|_{6,r}$ bounds (11.6), which in particular give sixth moments of cell $L^2$ norms. Pullback in collars has uniformly bounded Jacobians, and shifts in the selected label with the range restricted have uniformly bounded marginal densities. On each fixed enlarged cube the pulled field converges in fourth mean of its $L^2$ norm by approximating the field by finite sums of continuous functions of finitely many labels times smooth spatial functions. Such approximations follow from simple-function approximation, regularity of finite products of uniform measures and density of smooth functions in spatial $L^2$. Uniform boundedness under the restricted shifts and pullbacks allows taking the limit. In (12.11) the divided coefficient difference on that cube is uniformly bounded and converges a.e. to the collar derivative as before, and is dominated on all cubes by the summable displacement majorant, with constants allowed to depend on $a$. Thus Hölder and tail summation give the claimed $L^2$ convergence. The functions $d(i,j)$ themselves lie in $L^2$ by (12.2).

By testing the difference quotients against smooth compactly supported functions of $i$, $d(i,j)-\int_j^i B(x)\,dx$ has zero weak derivative in $i$, hence is independent of $i$ a.e. (e.g. convolve on open subintervals). This reasoning can be applied on a countable exhaustion to the label $L^2$-valued functions. Antisymmetry of $d$ under exchange of its arguments by (12.9) now gives (24.4).

We give bounds on $B$ uniform as $a$ decreases. For a ball $U$ in a cluster the following estimates hold, where the displayed $L^4$ refers to label probability:
$$
 \begin{split}
 \big\|\,\|F\|_{L^2(U)}\,\big\|_4&\le C\sqrt f,\\
 \big\|\,\|\nabla^s R_U\|_{L^\infty(U)}\,\big\|_4
                         &\le C f a^{-(d+s)/2},\qquad s=0,1,\\
 \big\|\,\|F-c_\lambda\mathbf1\|_{L^2(U)}\,\big\|_4
                         &\le C\sqrt f\sqrt a .
 \end{split}
 \tag{24.5}
$$
Here $R_U$ is as in (9.11) with constant transverse input. The first estimate follows from the occupied-input bound $\|I F\|_{6,r}\le C f^{1/r}$ in Section 11.3 and spatial Hölder. For the second use the same kernel splitting as (9.11). The smooth low projection has bounded cell supremum in sixth mean with cost $C f$, as in the proof of (11.6), including its first derivative by smoothing. Every occupied cell's source has $L^1$ norm of size $O(f)$ in fourth mean by the first estimate. The smooth near-field errors, separated balls and rapidly decreasing tails give the indicated bound exactly as in (9.11). The partner contribution has size $O(f a^{-d})=O(\sqrt a)$ on the ball in the same norm. Apply the $L^2(U)$ self inverse with its uniform bound and constant response $c_\lambda\mathbf1$ as in (9.12) to obtain the last estimate. In particular integrating on all balls in a cell and taking expectations gives (24.2).

In (9.10) the magnetic term is absent, and the constant input has zero gradient. The stress after summing over the affected balls is the partner force (9.13) up to $O_{L^2}(f^2 a^{-(d+1)/2})$ by (24.5), Cauchy–Schwarz on each ball, Hölder in labels and the uniform velocity sum. Opposite partner forces cancel all common shifts exactly. The substitution $F\mapsto c_\lambda\mathbf1$ in (9.13) costs $O_{L^2}(\sqrt a\,f^2 a^{-d-1})$ by the first and third estimates. Averaging the harmonic kernel as in (12.13) now gives
$$
 B(i)=\frac{d}{di}\left[
     \frac{2\lambda^2 c_\lambda^2 f^2}{s_d(b_l i)^d}R_l\right]
                  +O_{L^2(i,\text{others})}(\sqrt a\, f^2 a^{-d-1}),
 \tag{24.6}
$$
where $i$ is uniform on $[a,2a]$. Integrate by (24.4). The $L^2$ norm of the integrated error is bounded by $a$ times the displayed error norm, by Cauchy–Schwarz on the full interval.

The integrand in (12.5) at zero gives after integration $d(i,j)$, by the real symmetry and additivity of (12.9). Project onto the labels through $(0,l)$, independently averaging the resampled $j$. Conditional expectation has $L^2$ norm at most one, and centers the leading function of $i$ in (24.6) after integration. This gives the second line of (24.1), proving the result.

**Numerical.** [Independent free-pair calculations](../data/dilute.txt) check the normalized static coefficient, its separation derivative, and the scale of the interfamily residual. Large samples are treated separately in the numerical notes.
