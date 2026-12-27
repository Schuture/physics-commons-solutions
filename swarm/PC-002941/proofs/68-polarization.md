# 68. Radial and angular variations of a pair

**Proved.** We finish the proof of Section 67. In particular, it is important that the bilinear as well as the Hermitian test is available. The low part of the incident polarization in a stationary eigenfield need not be real or spatially constant.

## 68.1 Deterministic shape formula

Write $b'_j=\beta_j$, $u'_j=v_j$ with $u_j^T v_j=0$, now using primes for speeds and the notation of (64.1). In this subsection take arbitrary bounded motions with $|\beta_j|+|v_j|\le1$. The correction changes at speed $O(Ka^2)$ by the partner cancellation of Section 62.3 since the two raw velocities are opposite. Set
$$
  Q_u=\mathbf1-d uu^T,\quad
  \begin{array}{lll}
   D_s=f^2 a^{2-d},&
   L_{s,j}=-\dfrac{4\lambda^2}{s_d}(2b_j)^{1-d}\beta_j ,
       &\text{scalar},\\[4pt]
   D_v=f^2 a^{-d},&
   L_{v,j}=\dfrac{2d\alpha_\lambda^2}{s_d(2b_j)^d}
             \big((\beta_j/b_j) Q_{u_j}+v_j u_j^T+u_j v_j^T\big),
       &\text{Maxwell}.
  \end{array}
$$
Use $D_*,L_j$ for the appropriate pair in this section only. For $g,h$ of physical Fourier support in $|q|\le b_0$,
$$
 \left|D_*^{-1}\langle g,(\partial V_E) h\rangle
              - \sum_j g(x_j)^* L_j h(x_j)\right|
           \le \epsilon_0\|g\|_2\|h\|_2 .                      \tag{68.1}
$$
Here the derivative is as a form in the moving coordinates, $V_E$ is from (29.3), and the bound is uniform in the motions. We can take $\epsilon_0$ arbitrarily small by first taking $b_0$ small at fixed $K$, then $a$ sufficiently small and finally $E_0$ small, using $0<E<E_0$. For complex speeds extend linearly with at most twice the error. The estimate is applied **after** averaging the thinning variables, so no constant in it depends on the compensating factor for thinning.

Here is a verification. It suffices to prove the estimate at zero and use the bounded analyticity of the compressed coefficient with one shape derivative near zero, from Section 29.2, with $a$ already fixed. For scalars follow (29.9). There is one pair, and the radial derivative of $\Phi$ times the relative velocity gives $-2a(2ab_j)^{1-d}\beta_j/s_d$ per order of the pair. The angular velocity gives zero in this term. The two orders have factor $\lambda^2 f^2$ each. Smooth remainders and interactions between clusters give $O(a f^2)$ with fixed cutoff, since there is a fixed separation. Derivatives falling on fields cost $O(a f^2(a^{2-d}+|\log a|))$ by integrating the self singularity on balls of radius $r=a^{1+1/(2d)}$ **with the following refinement**. For the self ball in dimension three the singular factor is $r^{-1}$, so this bound for that term must instead use $O(a f^2 r^{-1})$, still $o(f^2 a^{-1})$ since $a^2/r\to0$. In dimension two $|\log r|\le C|\log a|$. In all cases use the supremum estimates in (63.1) for the two arguments. Replacing field values by $g(x_j),h(x_j)$ in the main kernel derivative costs $O(b_0 D_s)$ by the same estimates and bounded displacement. This proves the scalar estimate.

For Maxwell remove the single-ball self inverses first. In the compressed kernel the partner and its derivative have norms $O(f a^{-d})$. All other terms after removing the self projection, and their derivatives, are $O_{b_0}(f)$ by separation and smoothness of the removed low frequencies. Words with two or more partner interactions, with one derivative, are bounded by $C(f a^{-d})^2$. The two outer restrictions supply $O(f)$ by sampling. Terms with one moving **field** in an outer restriction, including on the pure self inverse, are $O(a f)$ times the norms, which is $o(D_v)$ because $f a^{-d}=|B_1|\sqrt a$. The derivative of the self kernel is zero. On the remaining linear partner derivative one can replace both fields by their anchor values at cost $O(b_0 D_v)$. As in (66.2) the constant-end term before differentiation is exactly
$$
              -2 f^2\alpha_\lambda^2 Q_{u_j}/(s_d(2ab_j)^d).
$$
Its derivative is $D_v L_{v,j}$. These estimates prove (68.1) with the claimed order of choices. In particular one does not estimate the error in replacing a constant end by $O(b_0 f)$ on an undifferentiated inverse and charge that error to the much smaller partner signal.

## 68.2 Passing the beam through the test

In (67.10) divide out the fixed nonzero $-E^\mu D_*$, since the only derivative in $S$ is $-E^\mu X(\partial V_E)X$. Use
$$
                   g=X(\chi_R W_R),\qquad h=X(\eta_R W_R)
$$
for the Hermitian test and $\bar g,h$ for the bilinear test. After these substitutions the error in (68.1) divided by $\mathcal V_R$ and averaged is bounded by $C\epsilon_0+o(1)$ with a constant independent of the eigenfield and its momentum. In fact $g$ is $\chi_R X W_R$ plus a commutator with mean squared norm $O(\mathcal V_R/\ell^2)$ at fixed parameters by the bounds of Section 67.4. The same holds with $\eta_R$. The mean squared norm of the first term divided by $\mathcal V_R$ is bounded by a constant by transverse Plancherel and the normalization of $Z_p$. The zero-momentum box case uses stationarity directly.

In the sums of (68.1) we can replace the values of $g,h$ by
$$
   \chi_R(x_j)g_R(x_j)e^{ip\cdot x_j}z_j,\qquad
   \eta_R(x_j)g_R(x_j)e^{ip\cdot x_j}z_j                       \tag{68.2}
$$
up to $o(1)$ in the same averaged and normalized tests. We give the sampling details. The expected squared global $L^2$ error is $o(\mathcal V_R)$ for the continuous versions of (68.2) by (67.4) and the commutator bound. These error fields have expected sum of squared local gradient suprema $O(\mathcal V_R)$ over unit cubes. For $g,h$ use the fixed Fourier support and (29.6)'s smooth cutoff proof. For the products on the right use the uniform stationary bound on squared suprema of $Z_p$ and its first derivatives, and sum the squared suprema of the deterministic cutoffs and envelopes with their first derivatives. That sum is $O(\mathcal V_R)$ by the scaled rapid decrease in Section 67.2 and compact longitudinal support. For each field difference bound its value squared at an anchor by twice its average squared value on a ball of small fixed radius $\eta$ plus $C\eta^2$ times the supremum squared gradient nearby. By packing, summing over anchors, averaging and dividing by $\mathcal V_R$ gives $o(1)C_\eta+O(\eta^2)$. Send $R$ to infinity, then $\eta$ to zero. The same proof with the box cutoffs applies at zero momentum. The product error now follows by Cauchy–Schwarz.

Use the radial test $\beta_j=\beta_j(\omega)$ as in Section 67.3 and $v_j=0$, with the Hermitian identity. Use deterministic factor one inside (67.5). Expectation of the leading term of (68.1) after (68.2) and division by $\mathcal V_R$ is
$$
        [\,z^* L z\,]\ \frac{1}{\mathcal V_R}
                    \int_{(67.5)}\chi_R |g_R|^2 .
$$
The last factor tends, first sending $R$ and then $A$ to infinity, to $\int\chi_0>0$. For the bilinear test use a covariant tangent vector $v_j(\omega)$, $\beta_j=0$, and multiply the vector by $e^{-2ip\cdot x_j}$ inside (67.5). The resulting factor is the same integral with $g_R^2$ in place of $|g_R|^2$, multiplying $[z^T L z]$. We choose the support of $\varphi$ small enough depending on $t$ that the real part of the limiting integral is at least $\tfrac12\int\chi_0$. Indeed integrate the square first in $y$ in Section 67.2, obtaining the $\varphi(q)^2 d\bar q$ average of $\exp(-i s |q|^2/t)$ in the limit. The rapid tails justify deleting the transverse cutoff after scaling. In the zero-momentum case both factors simply equal $\int\chi_0$. Thus for tests of supremum norm at most one,
$$
             |[z^* L(\beta,0) z]|\le C\epsilon_0,\qquad
             |[z^T L(0,v) z]|\le C\epsilon_0 .                 \tag{68.3}
$$
Only real radial tests are needed, and the first bracket is real. These constants can be taken independent of $p$ because of the stated choice of support and the normalization. There is no uniformity requirement in $R$ as $p$ varies.

## 68.3 Pointwise polarization test

The estimates (68.3) allow arbitrary bounded measurable covariant radial or tangent tests with norm at most one. To see this, use the finite measure on rooted configurations obtained by summing over anchors in the unit cube with weight $|z_j|^2$ and translating each to its anchor. Its mass is bounded by (67.2). The bracket error on changing a test is bounded by a constant times its $L^1$ error in this measure, at the fixed parameters. Bounded functions of the geometry and finitely many extra marks in a fixed ball are dense in this sense by the generating cylinder algebra. In the mark coordinates one may take smooth functions with uniformly bounded derivatives for each approximant, by approximating indicators of rectangles with null boundaries by smooth cutoffs. Use the real coordinates and the components of directions on a sphere, boundedly many per ball, ordered geometrically. Smooth truncation with bounded range or approximation of simple functions with disjoint ranges of the argument keeps the supremum bound up to a fixed factor. Tangent vectors are obtained by orthogonal projection at the selected direction, which is smooth. These approximations are admissible in Section 67.3. This argument does not require uniform regularity of any particular test over the small parameters.

For the scalar case choose $\beta=1$. The first inequality of (68.3) contradicts (67.2) for sufficiently small $\epsilon_0$, since $1\le b\le2$. For vectors put
$$
             y=|z|^2,\qquad c=u^T z,\qquad z_\perp=z-c u
$$
at the anchor. Choose the sign of $\beta$ according to $y-d|c|^2$. Choose a complex tangent $v$ such that $c\,v^T z_\perp=|c|\|z_\perp\|$, of norm at most one, using conjugates and taking zero when the product vanishes. The real and imaginary parts and the phase modulation in Section 68.2 give a fixed finite number of bounded real tests. Equations (68.3) imply
$$
        [\,|y-d|c|^2|\,]+[\,|c|\|z_\perp\|\,]\le C_\lambda\epsilon_0 .
                                                               \tag{68.4}
$$
The integrand on the left is at least $y/4$. Indeed if the first term is smaller than $y/4$, then $3/(4d)<|c|^2/y<5/(4d)$ and the second term is at least $y/4$ for $d=2,3$. This contradicts (67.2) for $\epsilon_0$ small. This proves Section 67 at the stated fixed parameters. No assumption on the polarization of a proposed stationary mode was made.

Finally the finite spectral measure of any pair of stationary test vectors restricted by a bounded filter supported in the low interval has no atoms there. Its Fourier transform in $E$ or in $\sqrt E$ has vanishing mean square over $[0,T]$ as $T\to\infty$, by integrating the two-frequency phase and using bounded convergence off the diagonal, which has zero product variation measure. This includes the coherent signals. A spectral-type assertion in individual physical space, or pointwise decay at arbitrary late time, would go further.

**Numerical.** [check_beam.py](../scripts/check_beam.py) tests the combined polarization inequality on complex vectors and the bilinear angular derivative. See [output](../data/check_beam.txt) and the single-pair estimates of [check_mixing.py](../scripts/check_mixing.py).
