# Exact period tuning for the scalar construction

**Proved.** The lower bound (B1) in [comb.md](comb.md) can be attained with a cell of side at most
\[
                   2^{74}\delta^{-2}\ln(2/\delta)
\]
in midgap wavelengths, in both scalar dimensions. In the notation of that proof the cell side in the coordinates of the construction is \(2^{55}N\). We tune the edges of the auxiliary spectra to put the straightened velocities exactly on a grid. The main step is a formula for moving the edges with a bound independent of the number of gaps. The edge motion preserves the mean over the torus. No inverse spectral theorem is assumed.

This file gives an alternative to the velocity rounding and comparison in §§4–5 of [comb.md](comb.md), using its §§1–3 and 6. All assertions in §§1–6 below are **proved**.

## 1. Variable spectra and an analytic integral

Use \(h=2/N,\ N\ge2^{16}\) odd, as in (B2). Allow the bottom \(E_0\), originally zero, and the \(2N\) edges \(l_j,u_j\), originally \((j-1/2\mp 3/8)h\), to move by at most \(h/512\) each. Put \(c_j=(l_j+u_j)/2,\ w_j=u_j-l_j\), so
\[
 .74 h\le w_j\le .76h,\qquad
   \operatorname{dist}([l_i,u_i],[l_j,u_j])\ge (|j-i|-.76)h
          \quad(i\ne j),\qquad l_1-E_0\ge .12h .
\]
The proof of (B2)–(B5) applies with \(\sqrt{z-E_0}\) replacing \(\sqrt z\) in \(a_j\), \(z-E_0\) in place of the initial factor \(z\) in \(R\), and
\[
             \mu_j=c_j+(w_j/2)\cos\phi_j,\qquad
             W=E_0-\sum_j w_j\cos\phi_j .
\]
Indeed the leading-coefficient calculation now adds \(E_0\) to the trace formula, and all interpolation and angle arguments use only the disjoint ordered gaps above the bottom. The excluded energies are below \(E_0\) and inside the \(N\) gaps. The straightened velocities are still \(\omega=2T^{-1}{\bf e}_N\), using the variable-edge version of (B5).

For \(\Im z>0\) define
\[
 D(z)=\sqrt{z-E_0}\prod_{j=1}^N R_j(z),\qquad
 R_j(z)=\sqrt{z-l_j}\sqrt{z-u_j},
\]
with the usual roots positive to the right of their branch points. Real arguments refer to the limits from above. For \(l_j<t<u_j\) write \(Y_j(t)=\sqrt{(t-l_j)(u_j-t)}\), so \(D(t)=i(-1)^{N-j}Y_j(t)a_j(t)\).

There is a unique real monic polynomial \(P\) of degree \(N\) with
\[
        \int_{l_j}^{u_j}\frac{P(t)}{Y_j(t)a_j(t)}\,dt=0
                             \quad(1\le j\le N).                 \tag{K1}
\]
Indeed the homogeneous equations on polynomials of degree below \(N\) force a root in each gap for a nonzero real solution. Solvability and uniqueness follow by linear algebra. The same sign argument for \(P\) shows its roots \(\gamma_j\) are simple, one in each open gap. All data depend smoothly on the edges in the given box, also on a neighborhood of it. For the integrals use \(t=c_j+(w_j/2)\cos\theta\) with \(0\le\theta\le\pi\) to remove \(dt/Y_j\), and for the roots use simplicity.

Define the analytic primitive \(p\) in the upper half-plane by
\[
       p'(z)=P(z)/(2D(z)),\qquad p(E_0)=0 .
\]
At each edge the singularity in the derivative is integrable and the primitive has an expansion in the square root of the distance, with constant term its edge value. The boundary value of \(p\) is real and increasing on the bands in \([E_0,\infty)\), and on the gaps has constant real part \(k_j=p(l_j)=p(u_j)\), with positive imaginary part. Indeed (K1) makes the integral over each gap zero, and on that gap
\[
          p'(t)=\frac{i(\gamma_j-t)}{2Y_j(t)} A_j(t),
       \qquad A_j(t)=\frac1{\sqrt{t-E_0}}
               \prod_{k\ne j}\frac{|t-\gamma_k|}
                         {\sqrt{(t-l_k)(t-u_k)}} .              \tag{K2}
\]
On \((-\infty,E_0)\), \(p\) is purely imaginary with positive imaginary part by the signs of the factors. At infinity
\[
   p(z)=\sqrt z-\frac{M}{2\sqrt z}+O(|z|^{-3/2}),\qquad
          M=E_0+\sum_j(l_j+u_j-2\gamma_j).                      \tag{K3}
\]
Expand \(p'\) at infinity and integrate. The possible constant is both real and purely imaginary by the boundary values on the two tails, hence zero. The expansion holds uniformly along large upper semicircles, by the convergent series there. Its coefficients and remainders can be differentiated in the edges locally, also by this series.

We have the two identities
\[
                  2 k_j=\omega_j,\qquad
       M=\mathbb E_{\alpha\ {\rm uniform}}\mathscr W(\alpha).
                                                                    \tag{K4}
\]
To prove the first, for a real polynomial \(f\) of degree at most \(N-1\) integrate \(p(z) f(z)/D(z)\) on a large upper half-disk. The imaginary part of the integral along the semicircle tends to \(\pi f_{N-1}\), with \(f_{N-1}\) the coefficient of \(z^{N-1}\). On the real line the only imaginary parts occur on the gaps and integrate to
\[
       -\sum_j k_j(-1)^{N-j}\int_{l_j}^{u_j}\frac{f(t)}{Y_j(t)a_j(t)}\,dt.
\]
The total is zero by the contour integral identity. Small semicircles at edges vanish by the inverse square-root bound. The real-line expression is \(-\pi f^t T k\) in coefficient-vector notation, proving the first part. All contour uses here follow just by integrating the Cauchy–Riemann equations over a region by slicing, with small disks removed at singularities as needed.

For the second identity the Haar density in \(\phi\) is proportional to \(\det Q(\phi)\) up to a constant sign, with \(Q\) from §2 of the comb proof. We have the polynomial identity
\[
         \mathbb E\prod_j(z-\mu_j)=P(z).
\]
Indeed for the integral in (K1) with the left polynomial, use the alternant in the \(N+1\) variables \(\mu_1,\ldots,\mu_N,t\) obtained by multiplying the Vandermonde determinant by \(\prod(t-\mu_j)\). The two variables \(t,\mu_i\) for the chosen gap \(i\) are integrated against the identical weights \(dt/(Y_i(t)a_i(t))\) up to constants, by the cosine substitution. Exchanging them changes the sign, hence the integral vanishes. Use uniqueness and compare coefficients of \(z^{N-1}\), then the trace formula for \(W\). This proves (K4).

## 2. Uniform estimates at the gaps

We need
\[
   \frac{\max A_j}{\min A_j}\le64,\qquad
   \min(\gamma_j-l_j,u_j-\gamma_j)\ge h/256,\qquad
                  \min A_j\ge2^{-22}                             \tag{K5}
\]
on each closed gap. The first inequality follows by estimating the oscillation of the logarithm. The initial factor has ratio at most \(\sqrt{1+.76/.12}<3\). For a factor from gap \(k\ne j\), of distance \(D_0\) to gap \(j\), the log oscillation is at most
\[
      \frac12\ln\!\left(1+\frac{w_jw_k}{D_0(D_0+w_j+w_k)}\right).
\]
Indeed, for two points in gap \(j\), the log of the ratio of their distances from \(\gamma_k\) lies between the log ratios at \(l_k,u_k\), by monotonicity, and one subtracts their average. The difference of the extreme log ratios is maximized by taking the two endpoints of gap \(j\). With \(m=|j-k|\), \(D_0/h\ge m-.76,\ (D_0+w_j+w_k)/h\ge m+.7\). For \(m\ge2\), \((m-.76)(m+.7)\ge.83m^2\). Summing the log bounds over both sides gives at most
\[
         \ln(1+.76^2/(.24\cdot1.7))
                     +(.76^2/.83)\sum_{m\ge2}m^{-2}<2 .
\]
Use \(\sum_{m\ge2}m^{-2}\le3/4\). This gives the ratio estimate. By (K1)–(K2), \(\gamma_j\) is the mean of \(t\) against \(A_j(t)\,dt/Y_j(t)\). Comparing to the unweighted arcsine mean gives both distances at least \(w_j/(2\cdot64)\), as required.

Here is a separate argument to prevent the product in (K2) from being too small. Use
\[
                     F_j(z)=(p(z)-k_j)/R_j(z).
\]
This function has real boundary values on gap \(j\), is bounded at the edges there by the square-root expansions and is \(O(|z|^{-1/2})\) at infinity. For \(l_j<t<u_j\),
\[
       \frac{\Im p(t)}{Y_j(t)}=F_j(t)
          =\frac1\pi\int_{\mathbb R\setminus[l_j,u_j]}
                    \frac{\Im p(s)}{R_j(s)(s-t)}\,ds .           \tag{K6}
\]
Indeed integrate \(F_j(z)/(z-t)\) over the upper half-disk, indenting at \(t\). The indentation gives \(-i\pi F_j(t)\) in the limit and the integrand on the gap away from \(t\) is real. The integrals at infinity converge by the decay. The integrand on the right is nonnegative, since \(R_j\) is negative to the left and positive to the right.

For \(s\le-4\) we have \(\Im p(s)\ge1/8\). In fact integrate \(|p'|\) on \([-4,-2]\), where the product in \(2|p'(u)|\sqrt{E_0-u}\) is bounded below by
\[
     \prod_k\sqrt{\frac{l_k-u}{u_k-u}}
               \ge\exp\!\left(-\sum_k\frac{w_k}{2(l_k-u)}\right)
               \ge\exp(-1/2).
\]
Use (K6) on \([-8,-4]\), with both denominator factors bounded by 11, to get \(F_j(t)\ge2^{-16}\). By (K2) the limit at \(l_j\) is \(A_j(l_j)(\gamma_j-l_j)/w_j\), by integrating the leading inverse square root. Thus \(A_j(l_j)\ge2^{-16}\). The ratio estimate proves (K5).

## 3. Moving the grid of frequencies

For any desired velocity \(v=(v_1,\ldots,v_N)\) of the **half-frequencies** \(k_j\) define
\[
 \begin{split}
    P_j(z)&=P(z)/(z-\gamma_j),\qquad
    \rho_j(t)=\frac{\Im D(t)}{P_j(t)}=\frac{Y_j(t)}{A_j(t)}
                            \quad(l_j<t<u_j),\\
    C_j(z)&=\frac1\pi\int_{l_j}^{u_j}
                       \frac{\rho_j(t)}{t-z}\,dt ,\\
    Z(z)&=\frac1{D(z)}\sum_j v_j P_j(z) C_j(z).
 \end{split}                                                       \tag{K7}
\]
Define **all** edge velocities, including the bottom, by the ordinary convergent integrals
\[
               \dot E=-2\sum_j v_j\,\frac{C_j(E)}{E-\gamma_j},
                     \quad E\in\{E_0,l_i,u_i:1\le i\le N\}.      \tag{K8}
\]
These real vector fields are smooth functions of the edges in the box, as follows from the cosine substitution also at a same-gap endpoint, where \(Y_j^2/(t-E)\) reduces to a linear factor. They satisfy
\[
      \max_E|\dot E|\le 2^{34}\max_j|v_j|,\qquad
                      \dot k_j=v_j,\quad \dot M=0 .              \tag{K9}
\]

To verify the bound use (K5). At a gap's own endpoints \(|C_j(E)|\le2^{22} w_j/2\) since \(\pi^{-1}\int Y_j(t)/|t-E|\,dt=w_j/2\). At other endpoints, put \(m=|i-j|\), using \(i=0\) for the bottom. Then \(|t-E|\ge mh/16\), and \(\int Y_j\,dt=\pi w_j^2/8\) gives \(|C_j(E)|\le 2^{23}h/m\). The same distance bound \(mh/16\) holds for \(|E-\gamma_j|\), and for own endpoints the second bound of (K5) applies. The series over \(m\) uses \(\sum_{m\ge1}m^{-2}\le2\). These bounds give the first inequality of (K9).

We prove the derivative identities. Each \(C_j\) is real on the complement of its gap and on its open gap has boundary imaginary part \(\rho_j\). It has expansion \(C_j(E)+O(\sqrt{|z-E|})\) near its own endpoints. Here is a direct check of these boundary properties. Write \(\rho_j(t)=Y_j(t)g_j(t)\) with \(g_j=1/A_j\) analytic in a neighborhood of the closed gap, extending the positive real formula there. In that neighborhood
\[
 C_j(z)=g_j(z)(R_j(z)-(z-c_j))+
     \frac1\pi\int_{l_j}^{u_j}Y_j(t)
                     \frac{g_j(t)-g_j(z)}{t-z}\,dt .
\]
The second term extends analytically and is real on the real part of the neighborhood. For the first use \(\pi^{-1}\int Y_j(t)/(t-z)\,dt=R_j(z)-(z-c_j)\), obtained by the cosine substitution and
\[
 \frac1\pi\int_0^\pi\frac{d\theta}{z-c_j-(w_j/2)\cos\theta}
                     =\frac1{R_j(z)}.
\]
The latter follows for \(z>u_j\) by substituting \(\tan(\theta/2)\) and then by analytic continuation. These formulas prove the stated properties with the indicated sign.

Consequently \(Z\) is real on the bands, has real part \(v_j\) on gap \(j\), and has real part zero to the left of the bottom. At infinity \(Z=O(|z|^{-5/2})\) by the degree \(N-1\) and decay of \(C_j\). The edge derivative \(\dot p\), at fixed \(z\), is also real on the bands and purely imaginary to the left of the bottom, and has real part \(\dot k_j\) on gap \(j\). At any edge \(E\) the leading singular term of \(\dot p\) is
\[
                    -\dot E\,\frac{P(E)}{2D(z)}
\]
up to a bounded term, by differentiating the local square-root expansion. Its coefficients are smooth in the edges by (K1), (K4) and the expansion of \(p'\). This singularity is exactly that of \(Z\) by (K8).

Thus \(B=\dot p-Z\) is bounded at every edge and is \(O(|z|^{-1/2})\) at infinity. Integrate \(B(z) f(z)/D(z)\) for the polynomials of §1 on the upper half-disk. This time the large arc tends to zero. Taking imaginary parts as in (K4) gives \(T(\dot k-v)=0\), so \(\dot k=v\). Now \(B^2\) has real boundary values away from the edges, is bounded at the edges and decays at infinity. It vanishes identically. For example, apply the Cauchy integral formula to \(B^2\) in the upper half-disk and to its reflected conjugate in the lower half-disk, with the pole of the Cauchy kernel at the fixed upper point in both integrals. The boundary values cancel and all other arc integrals vanish. This proves \(\dot p=Z\). Comparing at infinity in (K3) gives \(\dot M=0\). This finishes (K9).

## 4. Exact period and concentration

Take any
\[
                         2^{55}N\le L\le2^{56}N .
\]
Start at the original edges and use (K8) with \(v_j\) the change required to round \(k_j\) to the nearest multiple of \(\pi/L\). Solve for time one. Indeed \(\|v\|_\infty\le\pi/(2L)\), so (K9) gives displacement at most \(2^{34}\pi/(2L)<h/512\) throughout. The smooth finite-dimensional system therefore continues to time one. Explicitly on the compact box the vector field has finite Lipschitz constant for these fixed data. Iterating the integral equation is a contraction on a sufficiently short time interval inside a larger neighborhood, with uniform interval size on that box. The displacement estimate permits continuation.

By (K9) the required changes are exact. By (K4) all straightened velocities are now multiples of \(2\pi/L\). Thus
\[
                    U(x)=\mathscr W(\alpha_0+x\omega)
\]
is an **exact** auxiliary potential of period \(L\) with the perturbed edges and the exclusion of §1. Its Haar mean \(M\) in \(\alpha_0\) is the original one of [comb.md](comb.md), so (B7) gives
\[
        |M|\le\sqrt{(72/N)(1+\ln(16N))}
                           \le 10\sqrt{\ln N/N}.
\]
Indeed integrate the smaller of one and the tail bound for \(W^2\) to estimate its expectation.

For the new edges the full Haar density, including \(\prod_j(\mu_j-E_0)^{-1/2}\), has the same conditional influence calculation as (B8). The one-site multipliers cancel in the log oscillation. Use the larger enclosing intervals with original centers and lengths \(.76h\). Monotonicity of the ratios in both coordinates bounds the influence by
\(\frac14\ln(m^2/(m^2-.76^2))\) for \(m=|i-j|>0\). This still has row and column sums at most \(3/4\), since
\[
   \tfrac12\left(-\ln(1-.76^2)
             +\frac{.76^2}{1-.76^2/4}\cdot\tfrac34\right)<3/4.
\]
The conditioning argument of §3 of the comb proof, applied directly to this density about its mean \(M\), therefore uses range length at most \(8\max w_j<13/N\) for each increment. It gives
\[
          \mathbb P\{|\mathscr W-M|\ge s\}
                             \le 2\exp(-2Ns^2/169).
\]
The uniform speed bound \(\|\Psi\|_\infty\le24N^2\) of (B6) still holds. Indeed in its product estimate replace \(3/4\) by .76 using the enclosing intervals, and use \(\operatorname{arctanh}(.76)<1\) and \(\sqrt{\mu_j-E_0}\le1.5\). Hence \(|U'|\le64N^2\).

Take \(\alpha_0\) uniform and sample equally at \(\lceil LN^4\rceil\) points of one period. The probability that any of the deviations exceeds \(30\sqrt{\ln N/N}\) is at most
\[
                    2^{58} N^{5-1800/169}<1 .
\]
Interpolation costs at most \(64/N^2\), so there is a phase with \(\|U\|_\infty\le41\sqrt{\ln N/N}\), the same bound as in (B9).

## 5. The scalar lower bound

The permitted spectrum below \(3/2\) is within \(h(1/8+1/512)\le9h/64\) of \(h\mathbb Z\), directly by the positions of the edges and the bottom. Thus (B11) holds. Use §6 of the comb proof verbatim in its choice of \(N\) and estimates on the sums, with \(L=2^{55}N\) here for each period. We get (B1). The midpoint is at most 6, giving cell side at most
\[
            L\sqrt{6}/(2\pi)\le L\le2^{74}\delta^{-2}\ln(2/\delta)
\]
in the units of the question. One may use different prescribed periods in the orthogonal coordinates as long as each is at least \(2^{55}N\) in the coordinates of the construction. For periods above the interval in §4 take an integer divisor putting the resulting length in that interval, and then use repetitions. In detail, for desired length \(P_0\) use \(L=P_0/\lfloor P_0/(2^{55}N)\rfloor\). The phases may be chosen separately on the different axes. The grid and norm estimates are unchanged.

## 6. A necessary cell size in the separable class

For the class \(V=V_1(x')+V_2(x'')\) of §4 of [separable.md](separable.md), both groups of positive dimension, there is a complementary requirement on **every** gap, regardless of width. Assume \(0<\delta\le1/96\). In each group, every cell of periods of the respective summand has volume
\[
                     v_i\ge2^{-15}\delta^{-2}                    \tag{K10}
\]
in the units prescribed in the question. That is, a length is divided by \(2\pi/\sqrt{\lambda_c}\) in passing to these units. The summands give additive operators \(H_{W_i}\) in normalized coordinates with a sum avoiding \(E_*\) as in that proof. A nonprimitive cell is allowed. In particular for a sum of \(d\) scalar functions of separate orthogonal coordinates, **each period length** of each factor obeys (K10), and any full-rank cell for the medium, even skew, has volume at least \(2^{-15d}\delta^{-2d}\). The cell side estimate of §5 thus has the optimal power in contrast for such sums.

Here is the proof. Use exactly §4 and (A9) of the separable proof, with \(t_i=176e\epsilon_i\) in place of \(88e\epsilon_i\), \(e=\delta\). The sum of the two integrated bounds, after dividing by the respective powers of \(K=1.45\), is now at most \(\pi/352\). Thus the set of \(E\) in \([.17,.83]\) with
\[
 \begin{split}
 \operatorname{dist}(E,\sigma(H_{W_1}))&\le T_*,\\
 \operatorname{dist}(E_*-E,\sigma(H_{W_2}))&\le T_*,
                         \qquad T_*=184e^2
 \end{split}
\]
has length at least \(.2\). In fact the integral of (A9) is at least \(C(.53(.435-.08)+.13\cdot.48)\) and its maximum at most \(.62 C\), with \(C=.225/K^3\). Subtracting \(\pi/352\) from the integral leaves more than \(.2\cdot.62 C\).

The closed sets \(\sigma(H_{W_1})\) and \(E_*-\sigma(H_{W_2})\) are disjoint, by the tensor trial argument there. For each of the indicated \(E\), choose one point from each set in \([E-T_*,E+T_*]\). The interval joining them contains a boundary point of **each** closed set. In the coordinates of each factor before any reflection these points lie below 1, since \(.85+184/96^2<1\).

We give details of the boundary count used here. A periodic additive operator \(H_{W_i}\) has at most \(2(4v_i+1)\) boundary points of its spectrum below 1. On the chosen reciprocal cell in the normalized coordinates, the volume is \(1/v_i\). For an energy in the resolvent of the full operator, every fibre has a uniform gap at that energy by the finite-vector continuity argument in §2 of [winding.md](winding.md), which works in either dimension. The number of states below such an energy is constant in the base point, by the same contour argument for continuity of the finite-rank projection and connectedness of the whole base space. Distinct components of the open resolvent set on the real line have distinct such numbers. Indeed, if the counts were equal for two energies, no fibre could have spectrum between them. This would put the entire intervening interval in the resolvent of the full operator, by the uniform fibre bounds from the distances to the two ends and measurable inversion. For example take diagonal spectral calculus of the fibres as in §3 of NOTES.md, with the continuous resolvent function extended over the omitted interval.

For each component meeting \((-\infty,1)\), its label is at most the normalized average number of states below 1. This is at most
\[
               v_i\,b_{d_i}(1+e)^{d_i/2}\le4 v_i
\]
by comparison with free momenta and unfolding, where \(b_{d_i}\) is unit ball volume in group dimension 1 or 2. On each fibre the count bound follows by intersecting the spectral space with the complement of the free subspace at energies below \(1+e\). There are at most \(4v_i+1\) distinct nonnegative integer labels. The finitely many corresponding open intervals have at most twice this number of endpoints, covering all boundary points below 1.

Consequently \(.2\le4T_*(4v_i+1)\) for each factor. This yields (K10) since \(4\cdot 2^{-15}+1/96^2<.2/(4\cdot184)\). A zero or constant summand is allowed in the reasoning, in which case arbitrary small periods contradict (K10).

For complete separation apply the two-group result to each individual axis against the remainder. Every period of the full medium projects onto a period of each summand by the boundedness argument in §4 of the separable proof. All the nonzero projected periods on an axis therefore have length bounded below as in (K10). The additive group of these periods is generated by its least positive element. Indeed a sequence decreasing to the infimum must eventually be constant by the lower bound on nonzero differences, and one can subtract integer multiples of the least element. The original lattice is a sublattice of the product of these groups. Its cell volume is at least the product of their spacings, since the integer matrix in the product basis has nonzero determinant. This proves the asserted lower volume bound.

There is also an index interpretation. In the scalar question, for a cell of volume \(v\) in midgap wavelengths, the band index below any gap obeys
\[
                v\le b_d(1-\delta)^{d/2}v
                        \le b_{\rm gap}
                        \le b_d(1+\delta)^{d/2}v\le 8 v .
\]
Indeed this index is the negative count of \(H\) of (1) on a fibre. Mass conjugation preserves that count since its form is negative on the images of the negative subspaces, with an invertible change of vectors between form domains. The dimension of a largest such subspace equals the spectral count by intersection with its orthogonal spectral complement. The count is finite and constant by the same additive-operator argument just given. The free comparison above and below uses the balls of radii \(\sqrt{1\pm\delta}\), and the numerical bounds hold for \(d=2,3,\ \delta\le1/2\). Thus complete separation requires \(b_{\rm gap}\ge 2^{-15d}\delta^{-2d}\) for \(0<\delta\le1/96\), and the example of §5 gives \(b_{\rm gap}\le 8(2^{74}\delta^{-2}\ln(2/\delta))^d\).

## 7. Checks and limitations

**Numerical.** See check_periods.py and its output. I checked the band integrals against the straightened frequencies, the sign and product estimates, the velocity fields and derivatives of (K3)–(K4), the averaged divisor identity and the concentration constants. Direct differentiation by a small finite difference was sensitive to cancellation, so the recorded test uses regularized band integrals with the two endpoint factors canceled and Richardson extrapolation. Integrating the edge system for \(N=1,3,5,12\) with the much smaller experimental period \(500N\) put frequencies on the selected grid to the recorded precision. I also evolved the angle equation through a full period in the first two cases. The experimental edge changes need not fit the small displacement in the proof. The script check_cells_needed.py tests the covering argument, additive counts with one-dimensional Fourier matrices and the cell and index constants. These tests do not certify the continuum spectra.

**Heuristic / limitation.** Tuning the edges removes the loss in period length from the approximate orbit. The phase selection still uses a bound on a union of events and costs a logarithm in contrast. The cell obstruction here uses separability. It gives no restriction of the same strength on general media.

**Sources.** The starting trace formula and angular equations are credited to the supplied seed B in [comb.md](comb.md), where the required facts are proved. The integral, edge motion and period estimates are derived here. The operator prerequisites are the ones cited in NOTES.md.
