# 14. An exactly stealthy version with no Bragg peaks

**Proved.** Here is an optional strengthening of the disorder hypothesis. It avoids interpreting a sample with higher-frequency diffraction peaks as amorphous. For $d=1,2,3$ we construct stationary, translation-ergodic point sets, with uniform separation, whose **entire centered diffraction is absolutely continuous**, with an open gap about zero. There are no sample periods. The process still uses a lattice of labels. No mixing assertion for arbitrary higher correlations is intended. Section 15 gives the wave results for this version. The price is that the guaranteed spectral gap can be small.

The motivation for making the marginal intensity constant modulo a cell is related to Klatt, Kim and Torquato, [equations (6)–(8)](https://arxiv.org/pdf/2001.08161). In the independent displacement model of (6), hiding the Bragg peaks alone would leave fluctuations near zero. Here the displacements are **correlated**. We impose the gap exactly and solve a second equation for the marginal intensity. All parts of the construction and proof are below.

## 14.1 A bounded, rotating shift field

We use independent cell inputs in $\mathbb Z^d$, with a finite number of real components per cell. The variable $X_j^0$ constructed next has the following properties.
1. Each $X_j^0$ is uniform in $[-1/2,1/2]^d$ and the process is a continuous, translation-covariant function of inputs in a fixed finite neighborhood.
2. For $\|i-j\|_\infty\le1$, $\|X_i^0-X_j^0\|_\infty\le 1/4$.
3. With one fixed even $M$ and $l=M/2$, for each coordinate $s$ the bound
$$
              |X_{j+l e_s,s}^0+X_{j,s}^0|\le\delta_0
 \tag{14.1}
$$
can be made as small as prescribed. All bounds on configurations hold throughout the input support.

Here is a recipe. For each coordinate $s$ independently, use independent heights $H_i$ with density $e^{-h}/(1-e^{-R})$ on $[0,R]$ and independent uniform phases $\phi_i$ on the circle. Use $0<\tau<1/4$ small and $R=(d+2)\log(1/\tau)$. At $j$ consider the scores
$$
                     H_i-\tau\|j-i\|_\infty
$$
and include a dummy zero score. Take the largest score and the second largest, using zero if needed, and let $\Delta_j$ be their difference. Only $\|j-i\|_\infty\le R/\tau$ is needed. Write $i(j)$ for the winning index if the difference is positive. Put $F(t)=\mathbb P(\Delta_j\le t)$, and
$$
 X^0_{j,s}=\frac12 \sqrt{F(\Delta_j)(2-F(\Delta_j))}
       \cos\!\left(\phi_{i(j)}+\frac{2\pi}{M}(j_s-i(j)_s)\right),
 \tag{14.2}
$$
zero on ties.

We verify that $F$ is Lipschitz with constant independent of small $\tau$. Conditional on all heights other than $H_i$, let $m\ge0$ be the maximum of the remaining scores including zero. The probability of winning at $i$ with margin in an interval of length $t$ is at most $C t\exp(-m-\tau\|j-i\|_\infty)$. Also $\mathbb E e^{-m}\le C\tau^d$. Indeed at least $c\tau^{-d}$ other indices are within distance $1/\tau$, and $e^{-H_i}$ is uniform on $[e^{-R},1]$. The expectation of the minimum of $N$ such uniforms is $e^{-R}+(1-e^{-R})/(N+1)$ by integrating its survival function. Multiply by $e$ for the possible distance penalty. Summing the conditional bound uses $\sum_i e^{-\tau\|j-i\|_\infty}\le C\tau^{-d}$. Ties have probability zero by continuity, proving the Lipschitz estimate including at zero.

Hence $F(\Delta_j)$ is uniform on $[0,1]$. With the independent phase, (14.2) has the law of half a Cartesian component of a uniform point on the unit two-sphere. Indeed use $1-F$ as the nonnegative height and an independent sign for the height, with area element $d\phi\,d(\text{height})$. Thus the component has the required uniform law. The amplitude is Hölder of order $1/2$ in the margin. For displacement by $h\in\mathbb Z^d$ each of the two largest scores changes by at most $\tau\|h\|_\infty$. If the winner changes, both margins are at most $2\tau\|h\|_\infty$. Consequently the error in transporting the oscillation with the phase increment $2\pi h_s/M$ is at most $C\sqrt{\tau\|h\|_\infty}$ even in that case. Choose $M$ large even and then $\tau$ small. This proves 1–3, including continuity in the input at ties.

Add an independent jitter $X_j=X_j^0+\zeta_j$ with smooth probability density $r$ supported on $\|\zeta\|_\infty\le\delta_0$, positive inside and even (e.g. a product of rescaled bumps from Section 1). The value of $\delta_0$ will be small and fixed before the spectral cutoff is chosen. We need the jitter for estimates on densities. An extra family of independent input labels chooses offsets $z_{j,b}$ within each cluster.
* In dimension one take $z_{j,\pm}=\pm A_j$ with $A_j$ uniform on $[a,2a]$, $0<a\le1/100$.
* In dimensions two and three use the offsets $\sqrt a\,[l(v)-(n_v-1)/2]e_1\pm A_{v,j}v$ of (8.1), **without** its center correction, using independent labels as there.

The subscript $b$ in this section enumerates all offsets (the two signs and, in higher dimension, their families). Write $[\,\cdot\,]_b$ for the normalized average over them. In particular $[z_{j,b}]_b=0$. The only requirements used to solve the next two equations are this zero sum, a fixed uniform bound, and independence of the offset inputs from $X$. We will take $a$ sufficiently small to have the indicated geometrical separations.

## 14.2 A small-gap projection with a deformation as parameter

Use the scaled cutoff $\chi_K(t)=\prod_{s=1}^d \chi(t_s/K)$ with the $\chi$ of Section 1, $0<K<1/2$, and write $\mathcal P_K$ for its convolution on sequences. We work on the displacement torus $\mathbb R^d/\mathbb Z^d$. Let $h$ be a periodic, mean-zero vector function with $\|h\|_{C^{2,\alpha}}\le \eta_0$, where $\alpha=1/2$, $\eta_0$ small. The norm here uses supremum norms of derivatives through the stated integer order and the Hölder seminorm of the last derivatives. Put
$$
 \begin{split}
 u_{j,b}&=X_j+c_j+z_{j,b},\qquad Y_{j,b}=u_{j,b}+h(u_{j,b}),\\
 x_{j,b}&=j+(1/2,\ldots,1/2)+Y_{j,b}.
 \end{split}
 \tag{14.3}
$$
The points are the $x_{j,b}$ with independent common uniform translation modulo the cube. For given $h$ define $c=c^h$ by
$$
 c=-\mathcal P_K\{X+[h(u)]_b\}
 -\sum_{m\ge2}\frac{1}{m!}\sum_{i_2,\ldots,i_m=1}^d
       \mathcal P_{K,i_2,\ldots,i_m}\,[Y Y_{i_2}\cdots Y_{i_m}]_b ,
 \tag{14.4}
$$
where the multiplier in the second line is $\chi_K(t)\prod_{\ell=2}^m(-it_{i_\ell})$, and indices on $Y$ here denote vector components. Complex Fourier notation gives real outputs. This equation is applied coordinatewise to the vector on the right.

For verification of the estimates, a convolution kernel with multiplier $\chi_K(t)$ times $l$ of the factors $-it_i$ has the pointwise bound
$$
                 C^{l+1} K^{d+l} e^{-c\sqrt{K\|j\|_\infty}}
 \tag{14.5}
$$
at site $j$. Rescale $t=Kq$ in the Fourier coefficient and integrate by parts in a maximal coordinate using the derivative argument of (C4) on a fixed compact cube. Thus its $\ell^1$ norm is at most $C^{l+1}K^l$, with the same type of bound after decreasing the decay constant in a weighted sum. For $\mathcal P_K$ the $\ell^1$ norm of the difference with a translate by $l_0$ lattice units on any axis is $O(K |l_0|)$, by telescoping and the same rescaling for $e^{it_s}-1$ (divide by $K$ and use its integral formula). Using (14.1) gives
$$
                  \|\mathcal P_K X\|_\infty\le C(\delta_0+KM).
$$
For the oscillatory part, twice the projected component is the projection of the sum with its shifted component plus a difference of the two projections.

On the ball $\|c\|_\infty\le1/32$ the sum with $m\ge2$ and its first derivatives in the displacements have bounds $CK$, by (14.5) with the factorial. The other term containing $c$ has bound and Lipschitz constant at most $C\eta_0$. The constants in these bounds can be taken independent of the small $a$. Choose $\delta_0,\eta_0$ small, $M,\tau$ as in Section 14.1, then $K$ sufficiently small. The right side maps this ball strictly into itself and is a contraction with constant less than $1/2$. This proves existence by iteration and uniqueness there. Dependence on all inputs is continuous in product topology with a summable influence bound of type (C4) at each fixed $K$. Use the kernel majorants and convolution series as in Section 1.2, taking into account the fixed finite input neighborhoods of $X$.

The spectrum of the centered point comb is zero on $|t|<K$ for every such $h$. In fact average the series for $e^{-it\cdot Y}$ over $b$. Apart from the constant, factor out $-it\cdot$ from the vector series. After lattice Fourier transformation its first term is the transform of $X+c+[h(u)]_b$. Its higher terms are precisely the series of (14.4) without the cutoff. The sum vanishes on the indicated ball. The distributional argument and decoration are as in (1.6). This works regardless of the subsequent choice of $h$.

## 14.3 Estimates for the intensity before the last deformation

We will make the distribution of $Y_{0,b}$ modulo one, with uniform choice of $b$, exactly uniform. It is important to account for the fact that the **input** $u_{0,b}$ of the final map depends on $h$. Let $f_h$ be the density of this input on the torus. We claim
$$
 \|f_h-1\|_{C^{1,\alpha}}\le C K^{d/2},\qquad
 \|f_h-f_g\|_{C^{0,\alpha}}
            \le C K^{d/2}\|h-g\|_{C^{1,\alpha}}.
 \tag{14.6}
$$
Constants may now depend on the fixed jitter density and finite dependence range. We include details to ensure that solving for the intensity does not require any independence of the corrected displacements.

### Dependence of the center correction

Put $m_h=\mathbb E c^h_0$ and $\delta=\|h-g\|_{C^{1,\alpha}}$. Then
$$
 \begin{split}
 \|c^h-c^g\|_\infty&\le C\delta,\\
 \|c^h_0-m_h\|_{L^2}&\le C K^{d/2},\\
 \|(c^h_0-c^g_0)-(m_h-m_g)\|_{L^2}&\le C K^{d/2}\delta .
 \end{split}
 \tag{14.7}
$$
The first bound follows by contraction. To see the other two, changing the input at a site $j$ changes the vector $(X,z)$ in a fixed neighborhood by at most a fixed constant. Its effect on $c_i^h$ is bounded by a translate of a kernel of $\ell^1$ norm $O(1)$ and supremum $O(K^d)$. Indeed the direct dependence on $(X,z)$ has these kernel bounds by (14.5) and the series. Iteration with the positive derivative majorant in $c$ preserves them since this majorant has mass less than $1/2$. All such bounds apply also when a finite number of coordinates are changed separately.

For the difference $c^h-c^g$ the influence has the same bounds times $\delta$. Here is the difference estimate explicitly. Write $\Delta$ for a change in the inputs, $U=(X,z)$, and $T_h(U,c)$ for a local function **before its convolution** on the right of (14.4). For such a term use
$$
 T_h(U,c^h)-T_g(U,c^g)=
  (T_h-T_g)(U,c^g)
   + \left(\int_0^1 \partial_c T_h(U,c^g+t(c^h-c^g))\,dt\right)(c^h-c^g).
$$
The first local difference is Lipschitz with constant $C_m\delta$. The change in the averaged derivative is bounded by $C_m(|\Delta U|+|\Delta c^h|+|\Delta c^g|)$, and it multiplies a difference of size $C\delta$. Here $C_m$ can be taken exponential times a fixed polynomial in $m$ by the product rule on the bounded range, using the uniform $C^2$ bound. The remaining term, acting on $\Delta(c^h-c^g)$, has the same contraction majorant as before. Summing the convolved estimates proves the assertion. The variance is bounded by the sum of squared individual influence bounds, by revealing the independent inputs one at a time as in Section C3, now using orthogonality of the centered conditional differences. For a kernel that sum is at most its supremum times its mass. This proves (14.7).
Now condition on everything except $\zeta_0=t$. On the cube $\|t\|_\infty\le2\delta_0$ (allow a slight enlargement of the parameter range throughout), uniformly in all other data,
$$
 \|D_t c_0^h\|_{C^{1,\alpha}}\le C K^d,\qquad
 \|D_t(c_0^h-c_0^g)\|_{C^{0,\alpha}}\le C K^d\delta .
 \tag{14.8}
$$
These estimates hold with any output site in place of zero. For details, differentiate (14.4) in the Banach space of bounded sequences. Difference quotients converge by uniform differentiability of the local terms and the contracting derivative in $c$. The first derivative solves a linear contraction with source from site zero of size $C K^d$ by (14.5). In the second derivative the terms without a derivative of $c$ again have this source bound. All other inhomogeneous terms contain a factor $O(K^d)$ from the first derivative. Thus the second derivative has the same bound. Taking differences in $t$ gives its $\alpha$-seminorm estimate by exactly the same contraction, since the local second derivatives are uniformly Hölder with constants $C_m$ and the first derivatives in $t$ are Lipschitz with bound $O(K^d)$ for $c$. For the first-derivative difference between $h,g$, the changed coefficients have supremum bounded by $C_m\delta$ using (14.7), giving first the supremum bound $C K^d\delta$. They also have $\alpha$-seminorm bounded by $C_m\delta$. Indeed compose the $C^{1,\alpha}$ difference of the two local terms with the same bounded Lipschitz argument first, then for the change of argument integrate a second derivative times $c^h-c^g$, which now has $C^1$ norm $O(\delta)$ in $t$. The equation for the Hölder differences again has the same contraction for its top term. These computations prove (14.8), with all constants summable against the factorial series.

### Conditioning on the jitter

Put $a_h(t)=c_0^h(t)-m_h$ here, so that by (14.7)–(14.8)
$$
     \mathbb E_{\rm rest}|a_h(0)|\le C K^{d/2},\qquad
     \mathbb E_{\rm rest}|a_h(0)-a_g(0)|\le C K^{d/2}\delta .
 \tag{14.9}
$$
One may replace evaluation at zero by averaging over $t$ at cost bounded by the derivative times the diameter. Extend $a_h(t)$ to all of space by multiplying $a_h(t)-a_h(0)$ by a fixed smooth cutoff equal to one on the jitter support and supported in the slightly larger cube, and adding $a_h(0)$. Estimates (14.8) persist. The map $G_h(t)=t+a_h(t)$ is invertible by contraction for small $K$, with inverse $J_h$. Its pushforward of the smooth density $r$ is
$$
           r_h(y)=r(J_h(y))/\det(\mathbf1+D a_h(J_h(y))).
$$
For the conditional densities we have
$$
 \begin{split}
 \|r_h-r\|_{C^{1,\alpha}}&\le C(|a_h(0)|+K^d),\\
 \|r_h-r_g\|_{C^{0,\alpha}}&\le
             C(|a_h(0)-a_g(0)|+K^d\delta).
 \end{split}
$$
Indeed $J_h-\mathrm{id}$ has supremum at most $|a_h(0)|+C K^d$, and $D J_h-\mathbf1$ has $C^{1,\alpha}$ norm $O(K^d)$ by the inverse derivative formula and (14.8). For the second estimate the sup norm of $J_h-J_g$ is bounded by a constant times $|a_h(0)-a_g(0)|+C K^d\delta$, and the same holds for its first derivative by (14.8) and the derivative formula. In the composed Jacobians use the $C^{0,\alpha}$ bound on $D a_h-D a_g$ followed by the integral of $D^2a_g$ times $J_h-J_g$ for the change of argument. The products obey the usual Hölder bounds by adding and subtracting a cross term. This proves both inequalities.

Translate $r_h$ by $X^0_0+z_{0,b}$, periodize, and average over the remaining labels and $b$. All densities have uniformly bounded support before periodization, so only boundedly many copies contribute locally. The result before adding $m_h$ is a density $\tilde f_h$. Doing this to $r$ itself gives one, since $X^0_0$ is uniform and independent of the offsets. Use (14.9) to obtain (14.6) for $\tilde f_h$. Translating by $m_h$ preserves the first estimate. For the second, the extra cost from differing translations in $C^{0,\alpha}$ is at most $C|m_h-m_g|\|\tilde f_g-1\|_{C^{1,\alpha}}$ by integrating the gradient of the density. This proves (14.6).

## 14.4 Fixing the intensity

For mean-zero periodic data set $\mathcal R=\nabla\Delta^{-1}$, using the mean-zero inverse on the unit torus. We use
$$
         \|\mathcal R f\|_{C^{l+1,\alpha}}\le C\|f\|_{C^{l,\alpha}},
                      \qquad l=0,1 .
 \tag{14.10}
$$
For verification write $\mathcal R f=-\int_0^\infty\nabla e^{t\Delta} f\,dt$. This follows by Fourier series, initially with a lower cutoff on $t$. At $t\ge1$ the nonconstant Fourier modes and any fixed derivatives have absolutely summable exponential bounds. At $0<t\le1$ the $j$th derivative of the Gaussian convolution, $j\ge1$, has supremum bounded by $C t^{(\alpha-j)/2}\|f\|_{C^{0,\alpha}}$ by subtracting $f$ at the observation point, rescaling the Gaussian and using the periodic extension. This proves the supremum bounds with $j=1,2$. At separation $s<1$ split the integral of the second derivatives at $s^2$. On the longer-time part use $s$ times the third derivative bound. Both contributions are $O(s^\alpha)$, giving (14.10), also after one differentiation of the input.

Write $\mathcal N(h)=\det(\mathbf1+Dh)-1-\operatorname{div}h$. It has mean zero since $\mathrm{id}+h$ is an orientation-preserving diffeomorphism of the torus (use the contraction for its inverse). The polynomial starts in degree two, so on the chosen ball its $C^{1,\alpha}$ norm is $O(\eta_0^2)$, and its difference in $C^{0,\alpha}$ is bounded by $C\eta_0\|h-g\|_{C^{1,\alpha}}$. Iterate, from zero,
$$
                     h_{\rm new}=\mathcal R(f_h-1-\mathcal N(h)).
 \tag{14.11}
$$
By (14.6) and (14.10), choosing $\eta_0$ sufficiently small and then $K$ sufficiently small this is a contraction in $C^{1,\alpha}$ mapping the closed $C^{2,\alpha}$ ball of mean-zero fields into itself. That ball is complete in the indicated weaker metric. Indeed a subsequence of second derivatives converges uniformly by equicontinuity and compactness of the cube, the derivative identities pass by integration and the bounds by limits. Thus the iteration specifies a unique solution in this ball, with
$$
             \|h\|_{C^{2,\alpha}}\le C K^{d/2}.
 \tag{14.12}
$$
Use the same estimates at the fixed point to absorb $C\eta_0\|h\|_{C^{2,\alpha}}$. Taking divergence in (14.11) gives $\det(\mathbf1+Dh)=f_h$. Therefore (14.3) makes the **aggregate** position distribution modulo one exactly uniform. In dimension one this solution is odd. The update preserves oddness by reflection of the line: reflect the indices, negate the jitter, use phases $\pi-\phi$ at the reflected sites and interchange the signs of the offsets. The displacement law before the last map is symmetric for odd $h$, by uniqueness in (14.4). The primitive of an even mean-zero function with its own mean fixed to zero is odd.

## 14.5 Diffraction and separation

The expected comb **before** the independent uniform shift, averaging the labels, is constant Lebesgue density equal to the number of points per cluster, since this is the periodization of the aggregate displacement measure just found. To see absolute continuity of centered diffraction, first smooth the comb by a Schwartz function. The stationary centered field has zero periodic mean in Section 8.2 or (12.1). Its spectral measure is therefore absolutely continuous, by the explicit translation representation. This is the centered diffraction multiplied by the squared modulus of the smoothing transform, by Fubini on the bounded local counts. Taking a Gaussian which is nonvanishing in frequency proves absolute continuity on every compact frequency set. Equivalently one can recover these second moments from the spatial autocorrelation: approximate each local smoothed observation uniformly by continuous functions of finitely many cell inputs and average over integer boxes and the observation position, using the disjoint-class argument of Section 3.1 in each cube average. For a bounded finite-coordinate function the centered fourth moment of the sum in each independent class is $O(\text{volume}^2)$, so the same almost sure law applies for cubic averages. The process is stationary and translation ergodic by its independent label construction with uniform shift.

All the parameters can be chosen in the following order. Choose the fixed small bounds for jitter and deformation, and $M,\tau$ as above, independently of $a$. Take $a$ sufficiently small, and $K>0$ sufficiently small as in the construction. The constants in (14.6) and (14.12) may depend on the auxiliary input range and jitter density but can be uniform for small $a$. Clusters with distinct indices stay a fixed distance apart. Indeed for neighboring indices use the component bounds in Section 14.1, $\|c\|_\infty\le1/32$, small jitter and offsets, and for indices at max distance at least two use $|X^0_{j,s}|\le1/2$. The final deformation extends periodically to the whole space relative to the common midpoint, and has derivative arbitrarily close to identity. Distinct families within a cluster remain separated by order $\sqrt a$, and partners at least $(1-o(1))\,2a$ as $K\downarrow0$. Widths $\le a$ in dimension one and radii $a^{1+1/(2d)}$ in higher dimensions are thus admissible. As in (1.6), identical decoration preserves the spectral gap, and it preserves absolute continuity.

For later use, the absolute derivative kernels of $c$ with respect to half-separations have row **and** column sums at most
$$
              C(\|h\|_{C^1}+K).
 \tag{14.13}
$$
In (14.4) their direct term in the first convolution has a factor $Dh$ because the offsets themselves sum to zero. The rest has a factor $K$ by (14.5). Apply the contraction majorant to obtain (14.13), also with a fixed summable local majorant for each derivative, as in Section 1.2. Consequently the length of a pair has derivative at least one in its own label for small $K$, and any other pair length has derivative in the same label arbitrarily small. This follows from its undeformed difference $2A_{v,j}v$ and (14.12)–(14.13) (in dimension one use $v=1$). Distinct pair lengths therefore almost surely never coincide, by conditioning on one label and using countability. Any period would have to preserve pairs, recognized by their short distances, and their lengths. Thus no nonzero period is possible. Even on a finite set of pairs the length map with other labels fixed is a small Lipschitz perturbation in sup norm of the diagonal linear map $A\mapsto(2|v|A_{v,j})$ by the same row bound. Hence the continuum of independent input parameters is visible in the positions.

**Numerical.** [check_uniform.py](../scripts/check_uniform.py) checks the margin distribution, determinant update on test densities, kernel scalings and a finite projection including a nonzero smooth deformation. Its [output](../data/check_uniform.txt) uses an empirical radial distribution in the large example and a prescribed deformation. The elimination of Bragg peaks in the infinite law follows from (14.6)–(14.11), independently of this experiment.
