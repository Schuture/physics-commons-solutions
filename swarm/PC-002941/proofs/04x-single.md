# 4X. One particle per cell with all free Fourier coordinates

**Proved.** An example without any dimer grouping is possible. The argument here uses different tests for the all-energy assertion and the quartic lower bound. The input law uses **flat position volume** on a specified chart, and the restrictions of the chart can be arbitrarily small displacements from an equally spaced array.

## X1. Law and statements

Fix $K=1$, or more generally $0<K<2\pi/3$ with $K/(2\pi)$ irrational. On the frequency circle choose a real even smooth $\chi$, one on $[-K,K]$ and zero near the endpoints $\pm\pi$. At period $n$ put one point at $j+1/2+c_j$ and use
$$
    \mathcal F(c)=c+\sum_{m\ge2}[\chi(t)(-it)^{m-1}](D)c^m/m!
                       =a Y,\qquad |Y_j|\le1,\quad |c_j|\le2a .
                                                               \tag{4X.1}
$$
Take $a>0$ sufficiently small for this cutoff. The $|c|$ bound is slack. By (1.3) each convolution norm is at most polynomial times exponential in $m$. Thus the map $c\mapsto a Y-(\mathcal F(c)-c)$ is a contraction on the displayed ball, since its nonlinear part is $O(a^2)$ with derivative $O(a)$ there. The estimates hold with slack in slightly enlarged boxes and the contraction persists on complex sequences there. The derivative and rapid locality proofs of Section 1 apply unchanged, including to differences in $Y$, scaled by $a$.

Restrict flat physical volume to the displayed chart and condition at zero temperature exactly as in S1, with the gauge $(\sum c_j)^2$, the nonzero collective amplitudes at $|t|\le K$ and no prior bias. Thus $Y$ varies on the whole high-mode section of the cube, $\widehat Y(t)=0$ at $|t|\le K$, with density proportional to
$$
                           (\det\mathcal F_c)^{-1} .            \tag{4X.2}
$$
Indeed the transform at each nonzero constrained mode is $-it e^{-it/2}a\widehat Y(t)$, and the dimension of the chart after imposing the equations and gauge is $n-1-2\lfloor nK/(2\pi)\rfloor$. Restore the uniform origin after passing to any weak subsequential limit. As in S1 and Section 1 the process has intensity one and a distributional centered gap on $(-K,K)$. Use any fixed point strength $w\ne0$, or layer width $0<b<1-4a$ with fixed nonzero $\lambda>-1$.

* In almost every ergodic component, at each fixed strength $\gamma(E)>0$ for Lebesgue-almost every $E>0$. Thus there is no interval of zero exponent.
* Under the limiting law, on every compact $J\subset(-K,K)$, including neighborhoods of zero,
$$
                    \mathcal P_{F_b^2}(dq)\ge c_J\,dq,\qquad c_J>0 ,
                                                               \tag{4X.3}
$$
with $b=0$ allowed. In particular the exponent has a strictly positive weak-strength fourth-order term against every nonnegative nonzero smooth test compactly supported in $0<k<K/2$, by (4F.2). At every fixed nonzero layer contrast its integral against every nonnegative nonzero compact smooth test of $t>0$ at $k=\kappa t$ is at least a positive constant times $\kappa^6$ for small $\kappa$, by the same formula. These lower bounds are frequency-tested. The block proof of 4U uses the additional separation inputs and is not invoked here.

To check the support, apply W1–W4 with $r=1$ and only the $Y$ variables. The logarithmic gradient is bounded by the trace estimate of S2 (replace $m_l$ by $c^l$). In fact the mixed derivative bound (4U.4) holds with $Y_i,Y_j$ as inputs and $\mathcal F_c$ in the determinant. The proof is identical since the first derivatives of $c$ are bounded by $a$ times the inverse convolution majorant, with the differentiated multiplier series absolutely convergent. W1 uses a direction supported in frequency strictly outside the cutoff. In W2 replace the two edges by $\pm K$, choosing sufficiently small neighborhoods and phases $e^{ihK}$. No other pair in $[-K,K]$ and its closed complement sums to zero modulo $2\pi$. The density of the phases suffices. Thus almost every component has the full support of bounded high-mode sequences. This also proves aperiodicity. A period of the points would induce an integer index shift and repetition of the displacements, by boundedness and iteration. The event of a specified nonzero repeat is closed and invariant and excludes, for instance, the localized changes below. Its conditional probability is therefore zero. There are countably many such shifts. After the uniform origin the components remain ergodic under the full translation action.

## X2. A reflection test for a perturbed single lattice

Use Section 3.4 in the components, repeating actual cells and using the conditional growth argument of W4–W5. The periodic background has $Y=c=0$. In the notation of B1 its cell matrix is now
$$
       M=P((1-b)/2)\,U\,P((1-b)/2)=
                    \begin{pmatrix}D&B\\ C&D\end{pmatrix} .
$$
Take $b=0$ for point interactions. On a strict passband use $\mu=\sqrt{-C/B}>0$ and $\zeta=e^{i\theta}=D+i\mu B$ as there. The proof (B3) applies to this cell as well, so $\theta'>0$. As in B1 any zero set of positive measure is, modulo null sets, in the passbands, since gaps have distinct real Weyl lines. Discard the discrete edges and the folds of $t=2\theta\bmod 2\pi$ into $[-\pi,\pi)$, also $|t|=K$. The edges are discrete since $D$ is entire and nonconstant, for example by the unbounded periodic and antiperiodic eigenvalues with $D$ of opposite signs.

Consider a real rapidly decreasing $v$ with smooth transform supported strictly in $|t|>K$. Vary $aY=\delta v$ for small real $\delta$. All these samples belong to the support. In $\ell^1$ we have
$$
 c=\delta v+\delta^2 d+O(\delta^3),\qquad
                  \widehat d(t)=\tfrac{it}2\chi(t)\widehat{v^2}(t).
                                                               \tag{4X.4}
$$
Use the same contraction on a small $\ell^1$ ball for this fixed $v$ and expand the series. Thus this is a summable defect to which B2's scattering argument applies. In physical coordinates $M(c_j)=P(-c_j)M P(c_j)$. In the Bloch basis write $\mathcal A$ for the host generator and $M$ now for $\operatorname{diag}(\zeta,\zeta^{-1})$. Then
$$
   M'(0)=[M,\mathcal A],\qquad M''(0)=[[M,\mathcal A],\mathcal A],
    \qquad
   \mathcal A_{11}=-\mathcal A_{22}= i\kappa_*,
                   \quad \kappa_*=(\mu+E/\mu)/2 .
$$
The first derivative is off diagonal, and the $12$ entry of the second is $-2i\kappa_* M'(0)_{12}$. The ordered products of two first derivatives in interaction coordinates are diagonal. Hence the upper reflection entry through second order, by absolute summation, is
$$
 \zeta^{-1}M'(0)_{12}
     \left[\delta\,\widehat v(t)
       +i\delta^2\Big(\tfrac t2\chi(t)-\kappa_*\Big)
                          \widehat{v^2}(t)\right]+O(\delta^3).
                                                               \tag{4X.5}
$$
Here the phase of a first insertion in cell $j$ is $\zeta^{-1-2j}$ as in B2. $M'(0)_{12}\ne0$ except on a discrete set. In fact the physical derivative is $\operatorname{diag}(-EB-C,EB+C)$ and the Bloch off-diagonal is $-EB-C$. The functional $EB+C$ equals the same single-inclusion functional on $U$ by invariance under equal host padding, as in B3.

When $|t|>K$ choose $\widehat v(t)>0$ by an even nonnegative bump. For $|t|<K$ choose $\widehat{v^2}(t)>0$. Indeed the open arc $K<q<2\pi-K$ added to itself contains $|t|<K$ modulo $2\pi$, by $2\pi-2K>K$. Take even nonnegative transforms supported near the summands and their negatives. Countably many such choices suffice by openness and a countable base. Using countably many $\delta\to0$ in (3.9) and B2, the only remaining possible positive-measure set must therefore satisfy $t/2=\kappa_*$ a.e.

This last equality cannot hold on a set of positive measure. An identity on an analytic subinterval would give
$$
              D^2=\cos^2\sqrt{R(E)},\qquad
          R(E)=\kappa_*^2=-\frac{(EB-C)^2}{4BC}.              \tag{4X.6}
$$
The function $z\mapsto\cos^2\sqrt z$ is entire and nonpolynomial. $R$ has a pole at a positive energy with $M$ having trace $-2$ and $M\ne-I$. For points one can take $E=\pi^2$ by direct multiplication. For layers take the first antiperiodic eigenvalue. It is positive and the trial $e^{i\pi x}$ gives $k\le\pi/\sqrt{1+b\lambda}$, so $0<k(1-b)<\pi$. If $M=-I$, the functional $EB+C$ forces the single lossless layer to have $U=\pm I$ by the sine formula in B1, requiring $P(1-b)=\pm I$, impossible. At either specified energy $BC=D^2-1=0$ and exactly one of $B,C$ is zero, so the pole is genuine. The identity (4X.6) would continue to its punctured neighborhood on the plane minus the discrete poles. The right side is unbounded there since $R$ attains arbitrarily large negative values near a pole (factor the leading power of the reciprocal and take a local analytic root). This contradicts analyticity of $D$. Thus possible equalities are isolated on each analytic interval. This proves the first assertion, including for finite layers of appreciable thickness.

## X3. A spectral lower bound from a localized second difference

For the quartic assertion we use only the ground-state measures and the geometry. Start with the point primitive. Before adding the origin, on each unit cell in local coordinates it is
$$
                 F_j(x)=\mathbf1_{x\ge1/2+c_j}-x .
$$
Indeed these concatenate and have mean zero in each component after the shift. To see the latter, the conditional mean of $Y_j$ on the invariant sigma field is zero because any smooth multiplier supported inside the gap and equal to one near zero annihilates the sequence. Taking the conditional mean of (4X.1), the nonlinear kernels have mass zero. Thus the same holds for $c_j$, and $\int_0^1 F_j=-c_j$. Uniqueness by the invariant constant argument of S4 gives $F_0$ in the notation of 4F after the shift. Define a local observable
$$
       A_j(q)=\int_0^1 e^{-iqx} F_j(x)^2\,dx,\qquad
       \partial_{c_j}A_j(q)=2c_j e^{-iq(1/2+c_j)}.              \tag{4X.7}
$$
The derivative follows from the difference of the two squared affine pieces at the moving jump. For $q_0\in(-K,K)$ choose a fixed $v$ as in X2 with $\widehat{v^2}(q_0)>0$ (also possible at zero). Use the symmetric changes $Y\mapsto Y\pm z$ with $z=\delta v/a$, $\delta>0$ so small that $2\|z\|_\infty<1/2$. Denote their second difference by $\Delta_z^2$. The enlarged chart is used for deterministic comparisons. At $Y=0$,
$$
  \lim_{\delta\downarrow0}\delta^{-2}
       \sum_j e^{-iq_0 j}\Delta_z^2 A_j(q_0)
                  =2 e^{-iq_0/2}\widehat{v^2}(q_0)\ne0.        \tag{4X.8}
$$
This follows from (4X.4) and (4X.7). The scaled expression is continuous at $(Y,q,\delta)=(0,q_0,0)$, with the zero step defined by differentiation. Indeed the second difference divided by the squared step integrates second derivatives with a triangular weight. Each derivative with both inputs $v$ has a rapidly decreasing bound in $j$ by the differentiated contraction, using the joining kernels of U1. The same is true of the first derivative along $v$, uniformly in $Y$. The contraction and its derivative formulas give product-topology continuity for every fixed output. These bounds also hold for centered periodizations of $v$ using cyclic distance.

Thus in a fixed cylinder neighborhood of zero, for $q$ near $q_0$ and all small $\delta$, a common complex rotation of the scaled sum has strictly positive real part bounded below. Take a nonnegative bounded Lipschitz cylinder test $f$ supported in this neighborhood with $f(0)>0$. It has positive expectation by W4. Let $A$ be feasibility of **both** changes, and set $g=f\mathbf1_A$. Since (4W.1) gives $\mathbb P(A^c)\le C\|z\|_1$, we may choose and fix $\delta$ so small that $\mathbb E g>0$. Consequently
$$
   \left|\sum_j e^{-iqj}\mathbb E[g\,\Delta_z^2 A_j(q)]\right|
                                \ge c>0                       \tag{4X.9}
$$
on a neighborhood of $q_0$. A support argument without an additional covariance estimate would not by itself prove domination of Lebesgue measure.

We give that estimate in the finite periods. Use the periodized $z$ and write $\mathbb E_n$ for the conditional ground-state law (4X.2), without conditioning on other data. Put $V=\log\det\mathcal F_c$. Define the real mean-zero variable
$$
 S(Y)= \sum_{\tau=\pm1} g(Y-\tau z)
                 e^{V(Y)-V(Y-\tau z)}-2g(Y),                 \tag{4X.10}
$$
where a term with infeasible input $Y-\tau z$ is zero. Extend the smooth parts to the slightly larger domain as needed. For any bounded observable $h$ on the domain, translation in $H_n$ gives
$$
                 \mathbb E_n[S h]=\mathbb E_n[g\,\Delta_z^2 h].
                                                               \tag{4X.11}
$$
In particular the two translated subprobabilities with initial weight $g$ are dominated by a fixed constant times the original probability, by the bounded gradient. Write $S_i$ for (4X.10) translated to site $i$.

We verify uniform rapid decay of $\mathbb E_n S_0 S_i$ in cyclic distance $l$ to zero. All coefficients in (4X.10) are bounded by the gradient bound and the bounded $\ell^1$ norm of the change. The smooth factors in $S_i$ change by $O_m((1+l)^{-m})$ under the changes at zero. For the exponential use the double integral of the mixed derivatives (4U.4) between the two directions, whose absolute values are bounded by convolutions of rapidly decreasing kernels centered at $i$ and at zero. For the cylinder factor use its Lipschitz bound. In the feasibility indicators of $S_i$, drop the checks farther than $l/3$ from $i$. This costs $O_m((1+l)^{-m})$ in expectation under the original or either translated measure with weight $g$, by domination, (4W.1) and the rapid tails of the changes. In detail the checks besides membership in the original box are for translations by one or two times the change at $i$ in either direction. On the retained sites a change at zero can alter these checks only in intervals of width $O(|z_j|)$ about the corresponding shifted faces at site $j$. The arbitrary-interval marginal bound of W1 applies, and $j$ is at least $2l/3$ from zero. This gives the same rapid bound on the expected difference. Use (4X.11) with $h=S_i$ to prove the covariance assertion, treating bounded $l$ by the uniform bound. Likewise $|\mathbb E_n S_0 A_i(q)|$ decays rapidly by (4X.11) and the deterministic derivative estimates.

Take an integer $N<n/4$ and apply Cauchy–Schwarz to the two finite Fourier sums of the $A_j(q)$ and $S_j$ on $0\le j<N$. The normalized expected square for $S$ is bounded uniformly by the covariance estimate. Thus
$$
 \frac1N\mathbb E_n\left|\sum_{j<N,\ j\ge0}e^{-iqj}A_j(q)\right|^2
 \ \ge\ C^{-1}
  \left|\sum_{|j|<N}(1-|j|/N)e^{-iqj}
                     \mathbb E_n[g\,\Delta_z^2 A_j(q)]\right|^2 .
                                                               \tag{4X.12}
$$
Pass along the subsequence $n\to\infty$ for fixed $N$. Feasibility passes by the finite-block and tail argument of W4, and the observables are continuous on the enlarged chart. Then send $N$ to infinity. The right side stays bounded below on the neighborhood by (4X.9) and the uniform summable tails. The left side converges in the tested sense to (4F.1) for $F_0^2$. Indeed the origin shift adds just a phase and bounded end errors to the amplitude. Their contribution to the normalized square after testing vanishes by Cauchy–Schwarz and the $O(N)$ bound on the frequency integral of the unnormalized square on a compact interval, which follows by Plancherel for the concatenated bounded field. This proves (4X.3) for points by a finite cover. For layers use the thickness identity (4F.4) off zero, with the sinc factor bounded away from zero on the indicated compact set. Any extra mass at zero is harmless. This proves the remaining assertions.

**Numerical.** [check_single.py](../scripts/check_single.py) and [output](../data/check_single.txt) check the displacement variation, coherent reflected entry including the quadratic Bloch-basis correction, the pole numerator, the primitive variation and the spectral comparison. The integral for either sign of a displacement is parametrized on $[0,1]$, including the signed Jacobian. This avoids a reversed-bound sign issue seen when using complex quadrature directly.

**Numerical.** [check_score.py](../scripts/check_score.py) integrates both sides of (4X.11) independently on the same sample with a simultaneous-feasibility weight and compares the Cauchy–Schwarz inequality at one grid frequency. The [period-eight results](../data/check_score.txt) are discussed in the numerical notes.
