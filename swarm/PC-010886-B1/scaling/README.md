# Regular variation and amplitude ratios

**Proved as a supplement to the logarithmic result.** With the full-tuple range of [the additional formal certificate](../cert/four/README.md) and (A7) we can strengthen the existence result to regular variation. For $t\downarrow0$ choose
\[
                   n=n(t)=\min\{j\ge2:t v_j\ge 1\}.
\]
Here we use **all integer radii**, in contrast to the first dyadic crossing used for comparisons. There are finite strictly positive constants $B,C_\chi,C_\xi,C_2$ such that
\[
 \begin{aligned}
 m_+(\beta_c+t)&\sim B\sqrt{g_n},&
       \chi(\beta_c-t)&\sim C_\chi n^3g_n,\\
 \xi(\beta_c-t)&\sim C_\xi n,&
       \xi_2(\beta_c-t)&\sim C_2 n . 
 \end{aligned}                                                \tag{Q1}
\]
The critical spin pair and bond response are regularly varying at infinity with indices $-p,-E$, respectively. At zero the four observables in (Q1) have indices $\Delta/Y,-(3-p)/Y,-1/Y,-1/Y$, with $\Delta=p/2$, $E=3-Y$. In particular
\[
  \frac{\chi(\beta_c-t)}{\xi(\beta_c-t)^3m_+(\beta_c+t)^2}
        \ \longrightarrow\ \frac{C_\chi}{C_\xi^3 B^2}\in(0,\infty),
              \qquad \frac{\xi_2}{\xi}\longrightarrow\frac{C_2}{C_\xi}.
                                                           \tag{Q2}
\]
The interval in [massive.md, M2](../massive.md) applies to the square of the second limit. No numerical value for either limit is inferred.

**Reading order.** Equation numbers in this supplement are local to the linked files. The logarithmic proof and the quantitative bounds in the main submission do not depend on the supplement. See [NOTES](../NOTES.md) for notation and the previous results on which this builds.
1. [screen.md](screen.md) proves a uniform comparison for noisy observations and the Markov property across spheres, using the critical lattice estimates. It uses the arguments of [Huang, Theorem 15.1 and §§15.2–15.5](https://hexagonmath.org/pdf/2612.02399v2), with the annular saturation estimate N1.
2. [germ.md](germ.md) identifies the lowest even and odd modes, including a proof of [Goel's simplicity theorem, Theorem 2.1](https://hexagonmath.org/pdf/2612.07009v1).
3. [bond.md](bond.md) identifies the critical lattice bond with a specific multiple of the lowest even mode. An annular squeeze gives regular variation for the hard cube pin itself. It also gives convergence of all separated mixed moments.
4. [grid.md](grid.md) gives absolute bounds and a power bound at collisions for a series on shifted grids. It proves a version of [Goel, Proposition 4.2](https://hexagonmath.org/pdf/2612.07009v1) for localized changes on both sides of the transition using (A2), (A7).
5. [gains.md](gains.md) proves an integrated estimate at zero field by controlling the second derivative in annular couplings. It can be read independently of steps 1–4.
6. [pressure.md](pressure.md) removes the localization using a surface cost, then step 5 identifies the plus phase at zero field. The result includes joint spin smear convergence and the pressure change as a function of the two scaled parameters.
7. [edge.md](edge.md) gives the limiting Lee–Yang edge and convergence at a quantitative rate in box size, using localization of derivatives at zero field.
8. [temperature.md](temperature.md) establishes a simultaneous complex neighbourhood and convergence of the differentiated regular-variation formulas in the disordered phase.
9. [energy.md](energy.md) proves scaling of the pressure after a local subtraction, including the first temperature derivative and the marginal case $2Y=3$.
10. The [conditional proof of pure amplitudes](../powers/README.md) uses the low spectrum from steps 1–3 and an extra hypothesis. The [mass response](../mass_response.md) uses a version of step 5.

The closest earlier claims include [Goel, Theorem 1.1 on the disordered side](https://hexagonmath.org/pdf/2612.07009v1), [Theorem 1.1 for the ordered side at positive field](https://github.com/david44hello/paper_3d-ising-below-critical-field-particles/blob/v1/paper/3d_ising_below_critical_field_particles_v1.tex), and [Theorems 1.1–1.2 on the ordered side at zero field](https://github.com/david44hello/paper_3d-ising-ordered-phase-mass-gap/blob/v3/paper/3d_ising_ordered_phase_mass_gap_v3.tex), all preprints. I do not claim priority for regular variation or the existence of the massive scaling functions. I have included the arguments needed here, without using the preprints' claims of scattering or spectral gaps.

## Q1. Disordered exponential length

Take initially $\beta=\beta_c-s_R/v_R$ with $s_R\to s\in(0,\infty)$. By (A1) and (X3) the first dyadic crossing radius is comparable to $R$. Use (I5) and the bound by the critical pair. With $y$ in scaled coordinates,
\[
 \frac{G_\beta(\lfloor Ry\rfloor)}{g_R}
            \longrightarrow K_s(|y|)\qquad(y\ne 0),          \tag{Q3}
\]
locally uniformly, with a bound $C|y|^{-p_+}$ at zero and $C e^{-c|y|}$ at infinity. Indeed one has subsequence compactness and radiality by [P2](../profiles.md) with the uniform upper bounds just cited. Every limit is positive by I2 in [field.md](../field.md), and the smeared pair limits of M4 in [pressure.md](pressure.md) specify it uniquely. For the latter assertion, integrate against two tests in disjoint small balls and shrink the balls. The same Fourier cutoff proof as [V2](../variation.md) yields all scaled finite-difference limits away from zero. For the compactness and rotation step the normalization $g_R$ is comparable to the disordered axial value at $R$, and the transfer estimate at each fixed positive fraction of $R$ has bound $C g_R$ for each squared end norm.

The moment sums converge by integration on cubes followed by removal of the cutoff. In particular
\[
  \chi/U_R\to \int_{\mathbb R^3}K_s,\quad
  \xi_2^2/R^2\to \int |y|^2 K_s(|y|)\,dy\big/\big(6\int K_s\big).
\]
The rate of decay at arbitrarily large separations needs a further argument. For each fixed integer $k\ge0$ the plane sum $H(kR)/(R^2 g_R)$ tends to
$D_s(k)=2\pi\int_k^\infty rK_s(r)\,dr$.
This also holds at $k=0$ since $p_+<2$ and the single origin contributes $1/(R^2g_R)\to0$. By (W2), for any subsequential limit $a$ of $R/\xi$,
\[
                  e^{-ak}/2\le D_s(k)/D_s(0)\le e^{-ak}.
\]
Such limits are bounded above and away from zero by (X3). Sending $k$ to infinity identifies all of them with the same number. Thus the exponential length divided by $R$ has a strictly positive finite limit. This also yields uniqueness of the limiting plane spectral probability in [massive.md, M2](../massive.md), since its Laplace transform is fixed at each positive argument by the same calculation.

## Q2. Passing from the scale to the offset

The integer crossing $n(t)$ exists by (A1), tends to infinity, and satisfies $t v_n\to1$ since $v_n/v_{n-1}\le(n/(n-1))^3$ by monotonicity of $d$. For fixed $b>0$ the ratio $n(bt)/n(t)$ is bounded above and away from zero by (A1). Every subsequential limit $l$ satisfies $l^Y=1/b$ by [the locally uniform (V5) of bond.md](bond.md). This proves regular variation of $n$. Equation (Q1) follows by taking $s=1,\ R=n(t)$ in Q1 above and using (M6) for the opposite sign with zero field, so $B=M(1,0)$. Now (V1) gives the asserted indices, and the normalizations cancel in (Q2). In the same units (M7) and its analytic extension on the disordered side show that for each $j\ge1$
\[
  (-1)^{j-1}\partial_h^{2j}P(\beta_c-t,0)
                   \sim C_j W_n^{2j}/n^3,\qquad 0<C_j<\infty.
\]
Thus these fixed nonlinear susceptibilities, too, are regularly varying.

## Q3. Critical energy amplitude

With $a>0$ as in (V5) and arbitrary orientations of the unit bonds, one has
\[
     \operatorname{Cov}_{\beta_c}(B_0,B_y)
                      \sim a^2 d_{\lfloor |y|\rfloor}^2
                        \qquad (|y|\to\infty),                \tag{Q4}
\]
using **Euclidean** distance. Here is a normalization check. In the notation of O3 the two-point function of $A_v$ is rotation invariant and homogeneous, hence $C|z-z'|^{-2E}$. For a small separation $\epsilon$ in direction $u$ of unit length use
\[
      \frac{\Phi(z)\Phi(z+\epsilon u)-\epsilon^{-p}}
                                      {c_v\epsilon^{E-p}} .
\]
On any fixed small sphere about $z$ its projection converges in $L^2$ to the representative of $A_v(z)$. Indeed at unit radius project the list $(0,u/2)$ onto energy $E$ and higher after subtracting the vacuum, then dilate by $2\epsilon$. Use (O4) and the spectral gap above the simple energy $E$ to obtain the claimed normalization, uniformly in directions by rotation. This proves also the primary inversion law with factor $|z|^{-2E}$ at $z\ne0$. In fact inversion multiplies the two spin factors by $|z|^{-2\Delta}|z+\epsilon u|^{-2\Delta}$ and changes the separation to $\epsilon/(|z||z+\epsilon u|)$. The expectation subtracted transforms exactly. These operations in correlations with fixed other separated insertions are justified by projection on disjoint spheres as in O1.

For $0<|z|<1$ apply (O1) to the projected insertion and its reflection, initially with the small pair. The squared norm of the projection onto the unit germ is $C(1-|z|^2)^{-2E}$. As $z\to0$ it tends to one since the projection at zero is $v$ and we may first put each insertion on a sphere of fixed smaller radius about $z$, using continuity of translations in $L^2$. Hence $C=1$. Apply (V6) at $R=\lfloor|y|\rfloor$ and use compactness in direction. This proves (Q4).

**Numerical.** [amplitudes.py](../tests/amplitudes.py) and [output](../tests/amplitudes.txt) illustrate the all-integer inverse and cancellation with oscillating slowly varying factors, the inversion identity and the plane rate test. For finite-cylinder checks of (W2) see [layers.py](../tests/layers.py) and [output](../tests/layers.txt).

