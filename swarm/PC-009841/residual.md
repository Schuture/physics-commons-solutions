# A third likelihood law after resolving one direction

**Proved with the first integer sign check, through [window.md](window.md).** This gives the converse for the Gaussian test of [fifth.md](fifth.md). The main ingredient is a conditional second moment. We take the Haar twirl on just the complement of one complex direction, and use a real two-dimensional Gaussian integral to sum its spin weights. The [coefficient estimate](displacement.md) used below includes its own proof.

## 1. Statement

Let the parameters approach a positive critical point and use $\Delta_m=\beta_m-1$ as in window.md. Suppose $m(\Delta_m)_+^5\to b\in[0,\infty)$. Write $\theta=\sqrt{2C_5 b}$ with $C_5$ of fifth.md. Work under the same reference $\mathsf R$ as [crossover.md](crossover.md), which retains total $n$, mask $S$ with $h$ clicks, and the actual law of the clicked plane conditional on these, but takes its orientation uniformly. Let $L_{\rm in}$ be the density for the true law against this reference. Put
\[
       L_y=\mathbb E_{\mathsf R}[L_{\rm in}\mid n,S,\text{plane},y],
\]
where $y$ is the top Takagi direction in the clicked coordinates. The complementary rows can be retained in all conditional laws. Use $L_y=1$ in the vacuum sector. Use $X$ of (1) of fifth.md and set $X=0$ off the spectral regularity tests there, allowing also the tests with the parameter $m^{-1/5}$ in place of $\Delta_m$ if $b=0$. Under the law $\mathsf Q=L_y\mathsf R$ only the orientation on the remaining $h-1$ directions has been erased. Then
\[
      \mathbb E_{\mathsf Q}\left|L_{\rm in}/L_y-
                           \exp(\theta X-\theta^2/2)\right|\to0. \tag{1}
\]
In particular the TV distance of the true law from $\mathsf Q$ tends to $2\Phi(\theta/2)-1$, both with and without the photon total. If the leading singular space has multiplicity greater than one choose the top direction by the equivariant convention of [orientation.md](orientation.md). Exceptional cases with $h<2$ can retain the whole orientation. Neither $X$ nor the choice of direction uses $n$.

The likelihood $L_y$ is the one-column mixture of (5) of [layers.md](layers.md), a positive sum over the number of photons in the leading mode. The weights are given below. Its terms can be evaluated by polynomial coefficient operations. In fact the trace against the positive-composition projector at top number $\ell$ and bulk number $n-\ell$ uses the coefficient of $u^\ell t^{n-\ell}$ for a thermal operator with one-particle matrix $tI+(u-t)yy^\dagger$. The determinant identity of [fiber.md](fiber.md) applies with the two equal covariance entries $(1-t)/(1-u)-1$ in the known mode and prefactor $(1-u)^{-1}(1-t)^{-(h-1)}$. This statement counts arithmetic operations given spectral data. It does not imply polynomial rejection at this scale.

## 2. Conditional twirl

It suffices first to consider
\[
                 m^{-1/4}\lesssim\Delta_m\lesssim m^{-1/5}.
\]
On smaller positive scales or on the negative side (12) of window.md and conditional averaging imply (1) with $\theta=0$. Subsequences suffice. Fix counts on the central windows, and a sequence of typical planes satisfying (3)–(5) of fifth.md and the good-plane estimates in Section 3 of window.md, including the exponentially small high-spin contribution there. The spectral proof in Section 1 of fifth.md only requires $t_m=o(\eta)$ and $\eta^{-4}=O(m)$, where $t_m=(\log m/m)^{1/3}$ and $\eta$ is the curvature of window.md, so it applies throughout this range. Write
\[
 \begin{split}
     B&=h-1,\quad d=D_1,\quad H=D_1+D_2\sim m/(2\eta),\\
     l_0&=n-d\sim 2m\eta/L,\quad R=\lfloor m^{0.11}\sqrt H\rfloor,\\
     q&=l_0/(n+h),\qquad A=2h q^3/(n/h).
 \end{split}                                                       \tag{2}
\]
Here $D_j$ without a function argument denotes the power sum in fifth.md, and $D_j(B)$ the dimension $\binom{B+j-1}j$. In particular $R=o(l_0)$, $R\le C m^{0.735}$ and $R^2/H\gg m\eta^4+\log m$. Use $E_n=\binom{n-1}{h-1}$ and $M$ the projector on all-positive compositions in $h$ modes at number $n$, divided by $E_n$.

Scale the pair amplitudes by the reciprocal of the top amplitude. Thus the top unnormalized vector is $\sum_{j\ge0}\sqrt{c_j}|2j\rangle$, $c_j=4^{-j}\binom{2j}j$. Normalize the bulk product with pair amplitudes $\sqrt{\mu_i}=\sqrt{\lambda_i/\lambda_1}$, $i\ge2$, and write $V$ for its total photon count. Its generating function is
\[
        \mathbb E t^V=\prod_{i\ge2}
                       \left(\frac{1-\mu_i}{1-\mu_i t^2}\right)^{1/2}.
\]
The squared norm of the sector after projection to $n$ equals
\[
        Z=\mathbb E\,[\mathbf 1_{V\le n} c_{(n-V)/2}]
                          \sim \sqrt{2/(\pi l_0)} .               \tag{3}
\]
Indeed the centered log generating function is bounded above by $C H v^2$ at $t=e^v,\ |v|\le c\eta^2$, by (5) of fifth.md. This gives superpolynomial concentration on $|V-d|\le\sqrt H\log m$ and (3). The distribution of $\ell=n-V$ under this reweighting and normalization gives the mixing weights of $L_y$.

For two copies grouped into colors let $2N$ be the combined bulk number and $2l=2(n-N)$ the top number. Before projecting each copy to $n$ we may keep the whole sector of total $2n$, since $M^{\otimes2}$ imposes the two counts. In it the top vector $w_l$ on the two colors of $y$ is
\[
                w_l=\sum_{k\equiv l\ (2),\ |k|\le l}
                \sqrt{c_{(l-k)/2}c_{(l+k)/2}}\ |l-k,l+k\rangle . \tag{4}
\]
It is a unit vector by the binomial series. It is also the real-rotation invariant line of spin $l$, by the pair exponential. As in Section 1 of [twocopy.md](twocopy.md), decompose the two-color bulk of number $2N$ under $U(B)$ and color transformations. In the summand with spatial highest weight $(N+J,N-J)$ the spin part has a unique $SO(2)$-invariant line, the vector (4) with $l=J$ times the determinant power $N-J$. It has magnetic weights $k$ with $k\equiv J\bmod 2$. The input is invariant also by reflections, so it has weights $a_{N,J}$ only for $J\equiv N\bmod 2$. They sum to one over all $N,J$ before imposing $N\le n$. The spatial dimension is
\[
      d_{N,J}= D_{N+J}(B)D_{N-J}(B)
            \frac{(2J+1)(B-1)}{(N+J+1)(B+N-J-1)} .
\]

Let $M_{N,J}$ be the trace against $M^{\otimes2}$ of the projector onto $w_l$ times the projector on this bulk line tensored with the spatial identity. These numbers depend on $y$ and vanish at the wrong parity, since $M^{\otimes2}$ requires magnetic weights to cancel. Twirling the bulk gives the identity
\[
   \mathbb E_{\mathsf R}[L_{\rm in}^2\mid y,\text{fixed data}]
                   =\frac{D_n(h)^2}{Z^2}
                          \sum_{N\le n,J} \frac{a_{N,J}}{d_{N,J}}M_{N,J}.
                                                                    \tag{5}
\]
Here and below fixed data includes the counts and plane. Distinct $N$ do not mix because of the center of $U(B)$. Within each spin only the invariant line is occupied, so the usual spatial Schur twirl gives precisely (5).

We restrict (5) to $|N-d|,J\le R$. The discarded nonnegative sum, including its prefactor, has superpolynomially small integral over uniform $y$. For detail, the joint weight w.r.t. the input after fixing the two numbers but before any rotation, outside these cutoffs, is at most
\[
                Z^{-2}\sum_{\text{outside}} a_{N,J}
                              \le m^{O(1)}e^{-c R^2/H}.
\]
The last inequality follows for $N$ from the count generating function and for $J$ from (6) below, using (3) of twocopy.md with $z=c'R/H=o(\eta^2)$. When integrating over $y$ we rotate the entire spatial frame. The mask multiplier on the sector of total color spin $j$ is exactly $B_j$ of window.md. The projections on combined bulk number and spin commute with total color spin and with fixing the two counts. Thus through $j\le K m\eta$ the last bound is multiplied by at most $C e^{C m\eta^4}$, by (16) there. Beyond that cutoff the sum is bounded by the unrestricted tail, superpolynomially small by (15)–(16) and the last high-spin estimate there, for large enough $K$. This proves the assertion. When using a divisor $L_y$ restrict to $L_y\ge m^{-1}$, at cost at most $m^{-1}$ in actual probability.

## 3. A positive integral majorant for bulk spin

The exact transform is
\[
   \sum_{N,J}a_{N,J} t^N P_J(\cosh z)=
        \prod_{i\ge2}\frac{1-\mu_i}
                 {\sqrt{(1-\mu_i t e^z)(1-\mu_i t e^{-z})}} .     \tag{6}
\]
Indeed the left side tests magnetic weight $k$ by $e^{zk}$ in each spin. Formula (4) gives $P_J$ by the generating function of the Legendre polynomials. The right side counts each color independently.

Uniformly for $|N-d|,J=O(\sqrt H)$ at the correct parity,
\[
    a_{N,J}=(1+o(1))\frac{2J+1}{H\sqrt{2\pi H}}
                     e^{-((N-d)^2+J^2)/(2H)} .                   \tag{7}
\]
Throughout $|N-d|,J\le R$ we also have the bound
\[
    a_{N,J}\le C(2J+1) H^{-3/2}
                       e^{-c((N-d)^2+J^2)/H}.                    \tag{8}
\]
To verify these estimates put $t=e^{v+i\phi},\ z=\sigma+i\vartheta$, $|v|+|\sigma|\le C R/H=o(\eta^2)$. The real centered log of (6) at $\phi=\vartheta=0$ is $(1+o(1))H(v^2+\sigma^2)/2$, since the maximum individual mean times $R/H$ tends to zero. The same quadratic expansion with $o(1)$ remainder holds for complex arguments of size $O(1/\sqrt H)$. The ratio of absolute values to the real value is bounded by
\[
     \exp\left[-cH\sum_\pm
          \min\{\operatorname{dist}(\phi\pm\vartheta,2\pi\mathbb Z)^2,
                          \eta^4\}\right] .                     \tag{9}
\]
Each factor follows by taking the log of $1+4b(1+b)\sin^2((\phi\pm\vartheta)/2)$ at the tilted mean $b$, comparable to the original $b_i$. Use $\log(1+x)\ge c x$ for bounded $x$, truncating the distance at $\eta^2$ by monotonicity. In particular $H\eta^4\asymp m\eta^3$ is larger than any logarithm.

For (7), extract $t^N$ on the unit circle, then invert in $\vartheta\in[0,\pi]$ with $(2J+1)P_J(\cos\vartheta)\sin\vartheta/2$ as in (9) of twocopy.md. The two peaks $(0,0),(\pi,\pi)$ on the circle times this interval give identical terms for the indicated parity. At the first, after rescaling by $\sqrt H$, the $\phi$ integral gives $e^{-(N-d)^2/(2H)}/\sqrt{2\pi H}$. The radial Gaussian integral with $P_J(\cos(u/\sqrt H))$ gives $H^{-1}e^{-J^2/(2H)}$ by the same two-dimensional Fourier limit as in twocopy.md. Bound (9) justifies dominated convergence, proving (7).

For (8) take $v=c_0(N-d)/H$ with small $c_0>0$. For $J<\sqrt H$ the real-angle integral just used suffices, taking absolute values. For $J\ge\sqrt H$ apply the $Q^*_J$ contour in Section 3 of twocopy.md with $\sigma=c_0 J/H$. After the factor $2J+1$, that integral costs at most
\[
  C\frac{e^{-(J+1)\sigma}}{\sqrt{(J+1)\sigma}}\,
     H^{-1}(\sigma+H^{-1/2})
\]
times the tilted transform at real arguments divided by $e^{vN}$. Here (9) integrates to $O(1/H)$, and the contour derivative $\sinh z$ costs $O(\sigma+H^{-1/2})$ near the peaks after integration. As $\sigma\asymp J/H$, this proves (8).


Set $H_N=N(1+N/B)$. For $\gamma>0$ fixed use a two-dimensional centered Gaussian $z=(z_1,z_2)$ with component variance
\[
                     \sigma_\gamma^2=2/H_N-\gamma/H.
\]
Write $\mathcal E_\gamma$ for integration against this law restricted to $|z|\le C_* R/m$ without renormalization, where $C_*$ is a sufficiently large fixed constant. For $J\le R$,
\[
     \mathcal E_\gamma P_J(\cosh |z|)
         \ge (1-o(1))\exp[J^2/H_N-\gamma J^2/(2H)] .             \tag{10}
\]
Indeed $\log(\cosh r+\sinh r\cos u)\ge r\cos u$ by Jensen. Average over angles as in twocopy.md. The Gaussian tilted by $e^{J z_1}$ remains inside the cutoff with probability tending to one uniformly, since its mean has size at most $2R/H_N$ and its standard deviation is $O(m^{-1/2})$.

For each $\epsilon>0$ there is a fixed $\gamma>0$, which can be taken independent of $\epsilon$, such that for all sufficiently large $m$ in the retained range,
\[
 \begin{split}
   \frac{a_{N,J}}{d_{N,J}} \le
       \frac{H_N}{D_N(B)^2 H\sqrt{2\pi H}}
       \big[ &(1+\epsilon)e^{-(N-d)^2/(2H)}
                         \mathcal E_1 P_J(\cosh |z|)\\
             &+\epsilon e^{-\gamma(N-d)^2/(2H)}
                         \mathcal E_\gamma P_J(\cosh |z|)\big].
 \end{split}                                                      \tag{11}
\]
In fact the dimension equals
\[
 D_N(B)^2(2J+1)H_N^{-1}\exp[-J^2/H_N+O((1+J)/m+J^4/m^3)]
\]
by symmetric Taylor expansion of the log factorials, with the prefactor expanded separately. The error is $o(1)$ through $R$. Apply (7),(10) on any fixed multiple of the central range. Choose $\gamma<c$ from (8), then a sufficiently large multiple of the central range for its exterior to be covered by the second term using (8),(10). This proves (11).

## 4. Testing the remaining matrix coefficient

Truncate the sum in (4) to $|k|\le R$ without renormalizing, and write $M^R_{N,J}$ for the resulting trace. It is unchanged for $J\le R$ by magnetic weight matching, and nonnegative at every $J$. So after (11) we can extend the $J$ sum to all spins. Put
\[
    \mathcal M_N(z)=\sum_J M^R_{N,J}P_J(\cosh |z|).
\]
In this definition use the **average over the direction of $z$** in the following equivalent formula. Let $\sigma_z=\operatorname{diag}(1,-1)$, $\sigma_x$ exchange the colors, and $O_\omega$ be real rotation by $\omega$. Take
\[
                 T=\exp((z_1\sigma_z+z_2\sigma_x)/2)\,O_\omega .
\]
Average the trace against $M^{\otimes2}$ of the truncated top projector times $\Gamma_{2N,\mathrm{bulk}}(T)$ over uniform $\omega$ and uniform angle of $z$, at fixed $|z|$. This gives $\mathcal M_N$ because the two angles are equivalent to independent left and right real rotations of $\exp(|z|\sigma_z/2)$. Both rotations project onto the invariant line. Denote the average over $\omega$ alone by $K_N(z)$.

For $y$ in a set of probability tending to one under $L_y$, [displacement.md](displacement.md) proves
\[
  \begin{split}
  K_N(z)=&\ \frac{D_N(B)^2}{D_n(h)^2}
                L_y^2\ \frac{1}{\pi l_0}\
                e^{H_N |z|^2/4} \, B_N(z),\\
  B_N(z)=&\ \cosh(A z_2)+o(1)
        && (|N-d|+m|z|=O(\sqrt H)),\\
  |B_N(z)|\le&\ C
          \exp\left[C\,m |z|/\sqrt H+
                   o(1)\frac{(N-d)^2+m^2|z|^2}{H}\right]
        && (|N-d|\le R,\ |z|\le C_*R/m).
  \end{split}                                                      \tag{12}
\]
The estimate is deterministic on the specified sets, uniform in $y$ there. Thus the same Gaussian integrals of $K_N$ give those of $\mathcal M_N$. The critical gain comes from the small off-diagonal field $A z_2$.

For $\gamma$ fixed, absorb $e^{H_N |z|^2/4}$ into the Gaussian. This multiplies its mass by $2H/(\gamma H_N)$ and changes its variance to $\tau_\gamma^2=4H/(\gamma H_N^2)-2/H_N$. Hence at bounded $|N-d|/\sqrt H$,
\[
 \mathcal E_\gamma \mathcal M_N(z)
  =\frac{D_N(B)^2}{D_n(h)^2}\frac{L_y^2}{\pi l_0}\,
         \frac{2H}{\gamma H_N}
              \big[\exp(A^2\tau_\gamma^2/2)+o(1)\big].            \tag{13}
\]
Indeed $A\sqrt H/m=O(1)$, and the last bound in (12) gives Gaussian domination in units $\sqrt H/m$ after this change. On the rest of the range the square bracket is bounded by $C_\gamma\exp(o(1)(N-d)^2/H)$. Finally
\[
                 A^2 H/H_N^2\to C_5 b
\]
by (2), $q\sim a\Delta_m/p$ as in fifth.md, and $\eta\sim\Delta_m/[\rho(\rho+2)^2]$. In particular the leading square bracket in (13) at $\gamma=1$ tends to $e^{\theta^2}$.

Apply (11)–(13) to (5). Divide by $L_y$ and integrate over uniform $y$ on the high-probability sets just used, also requiring $L_y\ge m^{-1}$. The tail estimate after (5) applies. By (3) the $1/(\pi l_0)$ contributes a factor $1/2$ after normalization and the dimension factors cancel. The sum over $N$ in the first term is the unit Gaussian Riemann sum. The second term costs at most $C_\gamma\epsilon$ including its own Gaussian Riemann sum. Letting $\epsilon$ decrease to zero gives, on these sets $\mathcal G$ of retained data, 
\[
        \limsup\ \mathbb E_{\mathsf Q}
              [\mathbf 1_{\mathcal G}(L_{\rm in}/L_y)^2]\le e^{\theta^2}.
                                                                    \tag{14}
\]
This estimate is conditional on any typical sequence of counts and planes as specified above.

When $\theta>0$, Section 2 of fifth.md gives $X\Rightarrow N(0,1)$ under $\mathsf Q$, and Section 4 gives $N(\theta,1)$ under the true weighting, on the typical sequences. The conditional law under $\mathsf Q$ even has uniformly bounded exponential moments at each fixed argument. Use (6) of fifth.md with denominator above $1/2$ and the Gaussian-square product formula, using $b_{\max}/\sqrt{D_2}=o(1)$. On its complement the probability is $e^{-\Omega(m)}$ and $|X|=o(m)$ by the same maximum weight bound. These estimates hold unconditionally after imposing the spectral tests, since $b_{\max}/\sqrt{D_2}=o(1)$ uniformly there. One can include explicitly the lower bound $D_2\ge c m/\Delta_m$ in those tests. For $\theta=0$ the approximant in (1) is constant and no statistic limit is needed.

For a bounded continuous function $g$ of $X$ expand the squared error to $g$ in (14) on $\mathcal G$. Its limsup is at most the squared $L^2(N(0,1))$ error of $g$ to $x\mapsto e^{\theta x-\theta^2/2}$ by the two weak limits. Approximate that function by bounded truncations. Both laws give $\mathcal G^c$ probability tending to zero and the exponential moments control the $L^1$ tails. This proves (1) on each typical sequence and then on average using the uniform first moment bounds, or by subsequence selection. At zero shift the same argument takes $g=1$. Finally the target approximant is measurable without the hidden total, so (1) contracts onto the reduced data and the limiting TV follows from the normal integral in either experiment.

This proves an explicit approximation in joint mean absolute error. The second moment used to prove it was localized, so (1) alone does not assert a matching relative entropy upper bound on all exceptional sets.

