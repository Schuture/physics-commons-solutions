# A logarithm is necessary for typical unmodified phase orbits

**Summary [proved].** For a family of one-dimensional energy grids including the ones used for the main estimates, uniform random linear phase gives oscillation at least \(.0004\sqrt{\log n/n}\), already on a spatial interval of length \(2n^{.04}\), except with probability at most \(\exp(-n^{.01})\). Thus even a polynomial number of such trials with arbitrary recentering typically cannot improve the single-log bound using the exact trace potential. This explains a limitation of the choice of phases. Optimizing them or changing the potential, as in the double-logarithm construction, is outside the obstruction. I derive a linear approximation for the even part of the trajectory by integrating an equation for the spectral polynomial over a contour. The proof of large oscillations then uses a conditional collection of independent roots and a comparison with a multivariate Gaussian on small boxes.

## 1. Scope and result [proved]

Suppose \(L=\log n\ge10^5\). Take the one-dimensional construction of [NOTES.md](NOTES.md) §§2–3 with \(n\) gaps. Write \(m_i=(a_i+b_i)/2,\ g_i=b_i-a_i\), and assume, for some \(.5\le c\le .65\),
\[
  [na_i,nb_i]\subset [i-1+c-.48,i-1+c+.48],\qquad ng_i\ge .6
                       \quad(1\le i\le n).                             \tag{V1}
\]
The gaps may already have been adjusted for period, in which case (V1) is an assumption on the adjusted ones. It holds for example in PARTNER.md and UNIFORM.md §1 and for the centered ramp in TRANSFORM.md §1. For a linear phase \(\alpha\) uniform on the full torus, let
\[
  q(x)=2\sum_i(m_i-\mu_i(x)),\quad
  q_e(t)=(q(t)+q(-t))/2,\quad T=n^{.04}.
\]
The phases at position \(x\) are \(\alpha+x\omega\) in the notation of NOTES.md. No condition on the winding numbers is necessary. Then
\[
 \boxed{\displaystyle
 \Pr\left\{\max_{[0,T]}q_e-\min_{[0,T]}q_e\le .0004\sqrt{L/n}\right\}
             \le e^{-n^{.01}} .}                                      \tag{V2}
\]
In particular the same upper probability bound holds for the oscillation of \(q\) on \([-T,T]\). For any fixed translate of that interval use stationarity.

### 1.1 Scalar gap consequence

Consider the exact periodic orbit design
\[
 \rho=1-\frac{\sum_{j=1}^3(q_j(x_j)-c_j)}{\lambda},
       \qquad .8\le\lambda\le1.2,\qquad |\rho-1|\le\delta\le .25 .
\]
Take the first summand to be \(q\) as above. Allow the other two to be any bounded real periodic potentials with spectral bottom zero, including copies of the first. The \(c_j\) may be arbitrary real constants. Except on the exceptional phase set in (V2), any such design producing a gap **containing** \(\lambda\) has
\[
                 b\le 20/n\le10^9\,\delta^2/\log(2/\delta) .             \tag{V3}
\]
All choices here are allowed after seeing the phase. To prove the first inequality put \(c_*=\sum c_j\). We have \(\lambda+c_*\ge\lambda(1-\delta)\), since \(\operatorname{ess\,sup} q_j\ge0\) by the bottom condition and the approximate free constant functions, and the variables are separate. The first one-dimensional spectrum fills \([0,\infty)\) outside the given gaps by (4) and the solution in DENSE.md §7. It is therefore \(1/n\)-dense on the nonnegative axis. Adding the two other spectral bottoms gives points of the tensor sum, after subtracting \(c_*\), within \(1/n\) of \(\lambda\pm4/n\). For such a point \(E\), testing the pencil with approximate eigenvectors of the tensor sum as in DENSE.md §7 gives spectral distance at most \(\delta|E-\lambda|/(1-\delta)\). Thus pencil spectrum occurs on both sides within \(7/n\) of \(\lambda\). This implies \(b\le14/(n(\lambda-7/n))\le20/n\). On the other hand varying just \(x_1\) gives \(2\lambda\delta\ge .0004\sqrt{L/n}\) off the exceptional set. Hence \(n\delta^2\ge L/6000^2\) and \(\log(2/\delta)\le L\), proving (V3).

This applies simultaneously to a list of \(M\) trials with individual uniform marginals, with probability of failure at most \(M e^{-n^{.01}}\) for the same \(n\), by the union bound. It makes no assertion about a phase selected from an arbitrary nonuniform distribution.

## 2. The linear approximation [proved]

Put \(h=n^{-.08}=T^{-2}\). Use the positively oriented boundary \(\Gamma\) of the rectangle \([-h,1+2h]\times[-h,h]\) in the complex plane. The distance of the contour from every cut is at least \(h\). With the polynomials in (6) and (B3) define
\[
       f(z,x)=\frac{F(z,x)}{\sqrt{R_*(z)}}
          =\prod_{i=1}^n\frac{z-\mu_i(x)}{\sqrt{(z-a_i)(z-b_i)}} ,
\]
using cuts on the individual gaps and roots asymptotic to \(z\). We will prove, except with probability at most \(e^{-n^{.015}}\),
\[
 \sup_{0\le t\le T}
 \left|q_e(t)-2\sum_{i=1}^n(m_i-\mu_i(0))\cos(2t\sqrt{m_i})\right|
                         \le n^{-.6}.                                 \tag{V4}
\]

### 2.1 Controlling the products and derivatives

Throughout the argument \(10^6 L<n^{.001}\), by taking logarithms at \(L=10^5\) and differentiating. With failure probability at most \(e^{-n^{.016}}\), for every consecutive set \(J\) and every \(|x|\le T\) one has
\[
            \left|\sum_{i\in J} n(\mu_i(x)-m_i)\right|
                         \le n^{.01}\sqrt{|J|}.                         \tag{V5}
\]
Here is the check of this version of (B7). At a single point the reference law in [ENERGY.md](ENERGY.md) §2 for the consecutive subcollection in the scaled energy variable has \(J(0)\le |J|\) in (E4), since \(-\log\cos(.96\pi/2)/\pi<1\) and each gap is in a unit cell of the enclosing grid. The true conditional density relative to this law costs at most \(e^{10(1+L)}\) by [PARTNER.md](PARTNER.md) §3. Indeed the weight product for \(x_i=n\mu_i\) costs at most \(\sqrt{100n}\) by disjointness. The log oscillation per crossing pair of index distance \(a\) is bounded by \(-\frac12\log(1-.96^2/a^2)\le2/a^2\), with at most \(2a\) pairs. Integrating (E3) using (E4) gives two-sided tail at most \(2\exp(-s^2/(2|J|))\) at threshold \(s\) for the reference law. Take \(s=n^{.01}\sqrt{|J|}/2\) and use a mesh of spacing at most \(n^{-12}\) on \([-T,T]\), with at most \(n^{13}\) points. The failure probability even after the union bound is at most \(e^{-n^{.016}}\).

For the extension off this mesh, the products
\[
        \prod_{l\ne i}\frac{\sqrt{(t-a_l)(t-b_l)}}{|t-\mu_l|},
             \qquad a_i\le t\le b_i,
\]
and their inverses are bounded by \(25n\), since each factor at index distance \(a\) costs at most \(\sqrt{a/(a-.96)}\) as in (7). Retain the first distance separately then telescope. Hence \(\Psi_i\le 60n,\ |\mu_i'|\le 30\) by (3), enough for (V5).

For cosines satisfying (V5) at a single point, even these products and their inverses are at most \(n^{.04}\). Indeed keep the distances below \(d_0=\lceil n^{.03}\rceil\) at cost at most \(25d_0\). For \(a\ge d_0\), the log of a factor differs from \((\mu_l-m_l)/(t-m_l)\) by at most \(5/a^2\), by expansion. On either side \(1/(n|t-m_l|)\) decreases and is at most \(2/a\). By summation by parts with (V5) the absolute linear sum over both sides is at most \(12 n^{.01}/\sqrt{d_0}\), just as after (B7). Thus the far part costs at most \(e\). In particular \(|\mu_i'|\le 2 n^{-.96}\) there.

On (V5),
\[
  |q|\le 2 n^{-.49},\qquad
  \log f(z,x)=D(z,x)+\varepsilon(z,x),\qquad
  D(z,x)=\sum_i\frac{m_i-\mu_i(x)}{z-m_i},\quad
  |\varepsilon|\le 2/(nh^2).
\]
Use the series at each midpoint on the contour, since the numerator factor relative to \(z-m_i\) differs from 1 by at most \(1/(nh)\), and the radical there gives the factor \((1-g_i^2/(4(z-m_i)^2))^{-1/2}\). This defines the log at infinity continued to the contour. Along the ordered midpoints the coefficients \(1/(z-m_i)\) have total variation at most \(4/h\). Indeed integrate \(1/|z-u|^2\) from the first to last midpoint, using \(\pi/h\) on horizontal sides and \(1/h\) on vertical sides. Thus partial summation gives \(|D|\le 5 n^{-.49}/h\). Consequently
\[
        |f-1|\le n^{-.4},\qquad |f-1-D|\le n^{-.79}.                    \tag{V6}
\]

We also have \(\sup_{\Gamma,|x|\le T}|f_x|\le n^{-.36}\) apart from additional probability \(e^{-n^{.016}}\). At a mesh point condition only on the cosines there. The sine signs are independent and fair by (8), and each \(\mu_i'\) is its sign times a magnitude determined by those cosines, with the overall sign convention immaterial. Thus \(f_x/f=-\sum_i\mu_i'/(z-\mu_i)\) is a signed sum with sum of squared bounds at most \(4n^{-.92}/h^2=4n^{-.76}\) if (V5) holds at that point. By \(\cosh s\le e^{s^2/2}\) and taking real and imaginary parts, the probability of exceeding \(n^{-.36}/4\) is at most \(4e^{-n^{.04}/256}\). Use the previous mesh and a further mesh of spacing at most \(n^{-12}\) on \(\Gamma\), with at most \(n^{13}\) points. There is no conditioning on the full event (V5). For the mesh extension, \(|\mu_i''|\le n^6\) deterministically. Indeed (3) gives \(|(\log\Psi_i)'|\le n^4\) by the bound 30, the lower bound \(.02/n\) for \(\mu_i\), and \(.04/n\) for the other distances to roots or edges in that formula. Differentiate \(\mu_i=m_i+(g_i/2)\cos\phi_i\). The \(x,z\) derivatives of \(f_x/f\) therefore have magnitudes below \(n^9\). Finally use \(|f|\le2\) by (V6).

### 2.2 Integrating a forced oscillator

Dividing (6) by \(R_*\) yields the exact identity
\[
 \begin{split}
  f_{xx}+4z(f-1)&=2q+\mathcal R,\\
  \mathcal R&=2q(f-1)+2z(f-1)^2/f+f_x^2/(2f).
 \end{split}                                                           \tag{V7}
\]
Hence \(|\mathcal R|\le 20 n^{-.72}\) on the contour and the time interval, by the preceding bounds. The term of \(1/z\) in \(f\) at infinity is \(q/2\). Thus with \(\mathcal I\) denoting integration on \(\Gamma\) divided by \(2\pi\mathrm i\) we have \(q=2\mathcal I(f-1)\).

Apply this functional to the solution of (V7) for \(f-1\) at \(t\) and at \(-t\), and average. The initial derivative term is odd in \(t\), and the term from \(2q(x)\) integrates to zero since its kernel \(\sin(2\sqrt z(t-x))/(2\sqrt z)\) is entire in \(z\). For \(0\le u\le T\) the bounds
\[
       |\cos(2\sqrt z\,u)|\le 20,\qquad
       |\sin(2\sqrt z\,u)/(2\sqrt z)|\le20 u
\]
hold by \(|\operatorname{Im}\sqrt z|\le\sqrt{2h}\) and integration. The length of \(\Gamma\) is below 4. Therefore the error from the forced term \(\mathcal R\) costs at most \(1000 T^2 n^{-.72}\). The initial value term is \(2\mathcal I((f(z,0)-1)\cos(2\sqrt z\,t))\). Substitution of \(D\) costs at most \(40 n^{-.79}\) by (V6). The residues give exactly the sum in (V4). This proves (V4) with the stated exceptional probability.

## 3. Independent coordinates and separated frequencies [proved]

At \(x=0\) write \(Z_i=2n(m_i-\mu_i(0))\). Use the indices \(i\) divisible by 16 with \(n/4\le i\le n\), and condition on the unselected roots. Apply the random edge expansion of [RICE.md](RICE.md) §3.1 to **all pairs of selected indices**, with tilt zero. In that proof the inactivity probabilities given the roots are at least \(1/w\), with \(w\) the square root of the endpoint cross ratio. Consequently the active edges are dominated, in a coupling, by independent edges with activation probabilities
\[
           1-\sqrt{1-.96^2/(16j)^2}
\]
for selected-index distance \(j\). This follows from the same enclosure by the intervals in (V1) and independent uniform thresholds given the roots. Their sum at any one vertex is below .012, using \(1-\sqrt{1-x}\le x/(1+\sqrt{1-.96^2/256})\) here and \(\sum j^{-2}<2\).

Divide the selected list into consecutive blocks of \(\lfloor\sqrt n\rfloor\) sites, merging any final shorter block with its predecessor. For a block of \(l\) vertices, the number of independent active edges meeting it has mean at most \(.012l\). The probability this number exceeds \(.05l\) is at most \(\exp((.012(e-1)-.05)l)<e^{-.025l}\), by multiplying the exponential moments at parameter 1. Each edge spoils at most two vertices. Hence with failure probability at most \(e^{-n^{.4}}\), in every block at least \(90\%\) of the sites are isolated in the expansion.

Now condition on the actual expansion choices and on the remaining nonisolated roots. The isolated roots are independent by the factorization in RICE.md. On each such site \(i\) the density relative to arcsine in its interval has oscillation ratio at most
\[
     \sqrt{1.01}\prod_{a\ge1}(1-.96^2/a^2)^{-1}<40.
\]
Use (I6) there with zero tilt, the factor from \(x^{-1/2}\) since \(i\ge n/4\), and the log oscillation in §2.1 here. For the product keep \(a=1\), then use \(\sum_{a\ge2}a^{-2}\le2/3\) and \(-\log(1-x)\le x/(1-x)\). The resulting conditional variance of \(Z_i\) is at least \(.6^2/80>.004\). Indeed the arcsine variance is \((ng_i)^2/2\) and the normalized density is at least \(1/40\), so the second moment about any center is at least that fraction of the arcsine variance. We have \(|Z_i|\le1\).

### 3.1 A lower bound for the covariance matrix

Let \(m=\lfloor n^{.024}\rfloor,\ D_*=n^{.012}\) and \(t_k=kD_*,\ 1\le k\le2m\), all below \(T\). Put
\[
  b_j(u)=\cos(2t_{2j}\sqrt u)-\cos(2t_{2j-1}\sqrt u),\qquad
  b(u)=(b_j(u))_{j=1}^m .
\]
In the remainder of this proof \(b(u)\) denotes this vector, separate from the relative gap width in §1.1. For the set \(I_0\) of isolated indices satisfying the block count above, the symmetric matrix
\[
              G=\frac{16}n\sum_{i\in I_0} b(m_i)b(m_i)^t
\]
has eigenvalues between .6 and 1.

Here are the details. First use \(\int_{1/4}^1 b(u)b(u)^t du\). The integral of \(\cos(2a\sqrt u)\) there for \(a>0\) has magnitude at most \(2/a\) by integration by parts in \(\sqrt u\). Thus the cosine Gram matrix before taking differences has diagonal within \(1/D_*\) of \(3/8\), and entries at index distance \(j\ge1\) bounded by \(2/(jD_*)\) by product to sum. The absolute row sums of its difference from \((3/8)I\) are bounded by \(10 L/D_*<.001\). By Cauchy, its operator norm difference has the same bound. Pairwise differencing multiplies the bound by 2 and changes the scalar to \(3/4\).

For a real unit vector \(v\), the function \(f_v(u)=(v\cdot b(u))^2\) is nonnegative, bounded by \(4m\) and Lipschitz with constant at most \(24mT\) on \([.2,1.1]\), by differentiation. Replacing the integral by \((16/n)\sum f_v(m_i)\) over **all selected** sites costs at most \(1000mT/n\), using intervals of length \(16/n\) starting at \(i/n\), the two end errors and \(|m_i-i/n|\le 1/n\). Within a block the oscillation is at most \(1000mT/\sqrt n\) by the diameter bound \(34/\sqrt n\). Keeping at least \(90\%\) gives a sum at least .9 times the full block sum minus the block size times this oscillation. Hence the normalized sum over \(I_0\) is at least \(.9(.75-.002)-3000mT/\sqrt n\), and it is no greater than the full one. This proves the claim.

Write \(\mathbb E_0\) for conditional expectation after the expansion and the conditioning described above. The vector of differences for the cosine sum in (V4), multiplied by \(\sqrt n\), is a fixed vector under this conditioning plus
\[
 X=\sum_{i\in I_0} U_i,\qquad
 U_i=n^{-1/2} b(m_i)(Z_i-\mathbb E_0 Z_i).
\]
Thus the \(U_i\) are independent centered vectors with lengths at most \(4\sqrt{m/n}\), and
\[
                10^{-4} I\le\Sigma_X=\mathbb E_0 XX^t\le I .            \tag{V8}
\]
Indeed \(.004\cdot .6/16>10^{-4}\), and the upper bound uses variance at most one. In particular these bounds are uniform over the conditioning. The good event (V4) has **not** been used to condition these variables.

## 4. A box bound for independent sums [proved]

With the hypotheses on the \(U_i\) and (V8), for every fixed \(a\in\mathbb R^m\),
\[
       \Pr_0\!\left(\|X-a\|_\infty\le .00045\sqrt L\right)
                         \le \exp(-n^{.019}).                           \tag{V9}
\]
We include the multivariate comparison proof. Smooth by an independent centered Gaussian \(Z\) of covariance \(n^{-.2} I\) and put \(Y=X+Z,\ \Sigma=\Sigma_X+n^{-.2}I\). Let \(p\) be the density of \(Y\) and \(\phi_\Sigma\) the density of the centered Gaussian with covariance \(\Sigma\). On \(|y|\le n^{.05}\) in Euclidean norm,
\[
                            p(y)\le 2\phi_\Sigma(y).                    \tag{V10}
\]

Indeed take \(s=\Sigma^{-1}y\), so \(|s|\le10^4 n^{.05}<n^{.051}\). For complex vectors \(u\) of length at most \(2n^{.15}\), using the bilinear dot product in exponents, one has
\[
    \mathbb E_0 e^{u\cdot Y}
          =\exp\left(\tfrac12 u^t\Sigma u+E_u\right),\qquad
                   |E_u|\le 2048 n^{-.014}\le n^{-.013}.
\]
For a centered scalar \(\xi=u\cdot U_i\) of magnitude at most \(d_*=8n^{.15}\sqrt{m/n}<.01\), the power series give
\(\left|\log\mathbb E_0 e^\xi-\mathbb E_0\xi^2/2\right|\le 2 d_*^3\).
Use the exponential remainder \(\le e^{d_*}d_*^3/6\), and the log series at 1 for the resulting increment of magnitude at most \(d_*^2\). Summation over at most \(n\) sites gives the stated bound. The Gaussian factor is exact.

By the ordinary Gaussian integral, or Fourier inversion of the tilted smoothing kernel,
\[
 p(y)=e^{-s\cdot y}(2\pi)^{-m}
   \int_{\mathbb R^m} e^{-\mathrm i u\cdot y}\,
                   \mathbb E_0 e^{(s+\mathrm i u)\cdot Y}\,du .
\]
For \(|u|\le n^{.15}\), taking absolute values and using the expansion yields at most \(e^{n^{-.013}}\phi_\Sigma(y)\) after integrating. For larger \(|u|\) bound the transform of \(X\) by its real tilt and keep the smoothing factor \(e^{-n^{-.2}|u|^2/2}\). Use \(e^{-n^{.1}/4}\) from half this exponent. Thus the tail contribution divided by \(\phi_\Sigma(y)\) is at most
\[
       e^{n^{-.013}-n^{.1}/4}(2n^{.2})^{m/2}\sqrt{\det\Sigma}<.01
\]
since \(\Sigma\le 2 I,\ m\le n^{.024}\). This proves (V10).

The same expansion applied to a coordinate with real tilt \(\pm n^{.038}/2\) gives
\[
         \Pr_0(|Y|>n^{.05})
        \le 2m\exp(-n^{.076}/4+n^{-.013})\le e^{-n^{.06}},
\]
since some coordinate then exceeds \(n^{.038}\) in magnitude. A Gaussian of covariance \(\Sigma\) is the sum of independent centered Gaussians with covariances \(10^{-4}I\) and \(\Sigma-10^{-4}I\), by diagonalization. Conditional on the second, each coordinate of the first has probability at most \(1-n^{-.002}\) of belonging to any interval of radius \(.0005\sqrt L\). The largest probability occurs for a centered interval by symmetry and monotonicity of the density on the positive half-line. For the missing probability integrate the standard normal on \([.05\sqrt L,.05\sqrt L+1]\), giving at least \(e^{-(.05\sqrt L+1)^2/2}/3\ge n^{-.002}\). Thus the corresponding Gaussian box probability is at most \(\exp(-m n^{-.002})\), independently of its center.

Finally \(\Pr(\|Z\|_\infty\le .00005\sqrt L)\ge1/2\) by the coordinate union bound and the elementary Gaussian tail. Enlarge the radius of the box for \(X\) by this amount for \(Y\) and use independence. By (V10) and the tail estimate the left side of (V9) is at most
\(4\exp(-m n^{-.002})+2\exp(-n^{.06})\), proving (V9).

## 5. Conclusion and checks

**Proof of (V2).** On (V4), if the range of \(q_e\) is at most \(.0004\sqrt{L/n}\), all \(m\) scaled differences of the cosine sum are at most \(.0004\sqrt L+2n^{-.1}\le.00045\sqrt L\) in absolute value. The decomposition before (V8) turns this into one box test, whose probability given the conditioning, if the block count holds, is bounded by (V9). Add the failure probabilities from (V4) and the block count. This gives the claimed upper bound \(e^{-n^{.01}}\).

**Numerical.** scripts/typical.py and scripts/typical.out check the normalized polynomial, derivatives, forced equation and contour formula on systems with 4, 9, 18 and 35 gaps, and the product, edge, Gram and deletion estimates in rescaled cases. They also compare a finite binary sum with its smoothed density, test complex tilts and shifted Gaussian boxes, and check the large-scale power margins in logarithmic variables. The underlying edge decomposition and one-site estimates are also tested in scripts/rice.py. The small cases are separate from the proof, whose explicit starting dimension is much larger.

**Dependencies and limitation.** The auxiliary estimates used above are from NOTES.md, ENERGY.md §2, PARTNER.md §3, RICE.md §3.1 and DENSE.md §7 as specified. The Gaussian density comparison has been proved here. **Heuristic.** The exceptional phases may be important. The upper bound on their volume does not rule out optimizers attaining oscillation of order \(1/\sqrt n\), and the contour argument alone gives no obstruction to that possibility.
