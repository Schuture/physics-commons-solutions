# Closing the orbit while keeping the areas of the gaps fixed

**Summary [proved].** For any finite system of open gaps, moving all the slit positions by at most \(h\) can be done with a change at most \(h\) of every endpoint in momentum, provided the endpoints have more than \(2h\) clearance. I use the areas under the imaginary part of the quasimomentum on the separate gaps as the other half of a coordinate system. The maximum principle for the imaginary part of a primitive proves the bound, with constant 1. In particular the exact period in the small-contrast construction CLIP.md can be reduced from \(2\cdot10^7 n\) to \(640n\).

## 1. Coordinates [proved]

Consider disjoint gaps \((a_i,b_i)\) with \(0<a_1<b_1<\cdots<a_n<b_n\). In momentum \(p\), use the intervals
\[
   J_i=(A_i,B_i)=(\sqrt{a_i},\sqrt{b_i}) ,\qquad
   D=\bigcup_i (J_i\cup(-J_i)).
\]
Throughout this proof the intervals in \(D\) come in reflected pairs. The term endpoint will refer to a signed momentum endpoint unless specified otherwise. Use the finite-gap construction of NOTES.md §§2–3, with \(b_i-a_i\) in place of the common length. In particular the linear frequency vector \(\omega\) satisfies
\[
    \sum_i\omega_i L_i(f)=2[z^{n-1}]f,\qquad
    L_i(f)=\frac{(-1)^{n-i}}{\pi}\int_{a_i}^{b_i}
                  \frac{f(t)}{\sqrt{-t R_*(t)}}\,dt,
    \qquad R_*(z)=\prod_i (z-a_i)(z-b_i)
                                                                        \tag{J1}
\]
for polynomials of degree below \(n\), by (P2) in PERIOD.md. The functionals are independent since one zero in every open gap is impossible for a nonzero polynomial of degree below \(n\) annihilated by all these integrals. There is a unique monic polynomial \(C\) of degree \(n\) annihilated by them, with a simple zero in each gap.

As in PERIOD.md §2 put
\[
 k'(p)=C(p^2)/\sqrt{R_*(p^2)},\qquad k(p)=p+O(1/p)
\]
in the open upper half-plane, using the product of the roots asymptotic to \(z\) at infinity in the variable \(z=p^2\). On the real line put \(v(p)=\operatorname{Im}k(p+\mathrm i0)\). Here are the properties needed. The expansion of \(k'\) at infinity starts with \(1+O(p^{-2})\), allowing this choice of primitive. It is real on the complement of the closed gaps and purely imaginary in their interiors. The integral of \(k'\) across each gap vanishes by the equations for \(C\). The inverse-square-root singularities are integrable, so \(k\) is continuous up to the real line. In particular \(v=0\) off \(D\), and \(v>0\) on \(D\) by the single sign change from positive to negative of the imaginary part of \(k'\) across each gap. Also \(k(-\bar p)=-\overline{k(p)}\). The bounded harmonic function \(\operatorname{Im}k(p+\mathrm i y)-y\) decays at infinity, so is the Poisson extension of \(v\) by the maximum principle. Its inward derivative on \(D\) is \(-1\).

Define
\[
       H_i=\operatorname{Re} k(p+\mathrm i0)\quad(p\in J_i),\qquad
       I_i=\int_{A_i}^{B_i} v(p)\,dp .
\]
The \(H_i\) are constant along their respective intervals. In fact
\[
                              H_i=\omega_i/2.                           \tag{J2}
\]
To see this, \(k\) extends analytically across the intervening bands by reflection, and is odd on the cut plane by its symmetry. In particular \(k(0)=0\). The function \(k(\sqrt z)/\sqrt z\) is therefore single-valued off the energy gaps, regular at zero and equal to \(1+O(1/z)\) at infinity. Multiply it by \(f(z)/\sqrt{R_*(z)}\) and integrate around all cuts counterclockwise, dividing the integral by \(2\pi\mathrm i\). The result from infinity is \([z^{n-1}]f\). On the upper bank of cut \(i\), the denominator square root is \(\mathrm i(-1)^{n-i}\sqrt{-R_*(t)}\), and on the lower bank it is the negative of that. The sum of the two values of \(k(\sqrt t)\) is \(2H_i\). Thus the same result is \(\sum_i H_i L_i(f)\), proving (J2).

## 2. The maximum principle for the differential [proved]

The map
\[
           (A_1,B_1,\ldots,A_n,B_n)\longmapsto(H_1,\ldots,H_n,I_1,\ldots,I_n)
                                                                        \tag{J3}
\]
is smooth throughout the indicated open region. The coefficients of \(C\) are smooth by the linear system and arcsine substitution in (J1). Values on the gaps can be computed by integration after the same change of variable or by integrating \(k'\) on fixed paths above the real axis and taking a local analytic continuation through interior points. At an endpoint \(b\), on the interior side with distance \(s\) from it,
\[
                   v=\sqrt s\,U_b(s),\qquad U_b(0)>0.                  \tag{J4}
\]
Here \(U_b\) is analytic near 0 with smoothly varying coefficients. This follows by integrating the locally convergent power series of \(k'\) times a square root of the distance. The same local square-root expansion in complex coordinates holds for \(k\). These facts give smoothness of the integrals after mapping each moving interval affinely to a fixed one.

Take any infinitesimal variation of the positive endpoints, with their reflections varying symmetrically. A dot denotes its differential at a fixed argument. We claim that
\[
        \dot I_i=0\ \text{for every }i
        \quad\Longrightarrow\quad
        \max_{b\text{ endpoint}} |\dot b|\le \max_i|\dot H_i| .           \tag{J5}
\]
By (J4), \(\dot k\) has at worst inverse-square-root singularities, and is \(O(p^{-1})\) at infinity with real leading coefficient. The integrals of \(\dot v\) over the separate intervals vanish, since the endpoint terms in differentiating the \(I_i\) are zero. This differentiation is justified by (J4), or directly by differentiating on truncated intervals and sending the truncated lengths to zero. For the expansion of \(\dot k\) at infinity, the coefficient of \(1/p\) is zero as well. Indeed the Poisson formula, or a contour around the cuts, gives
\[
       k(p)=p+\frac1\pi\int_D\frac{v(t)}{t-p}\,dt ,
\]
whose coefficient at \(1/p\) is \(-2\sum I_i/\pi\). Termwise differentiation at infinity is justified by the smooth coefficients of the expansion of \(k'\). Thus \(\dot k=O(p^{-2})\).

Take the primitive \(F\) of \(\dot k\) in the upper half-plane, vanishing at infinity. It is continuous up to the line, and its imaginary part there, denoted by \(w\), vanishes off \(D\) by the zero separate integrals. On any component \((a,b)\) of \(D\),
\[
       w(p)=\int_a^p \dot v(t)\,dt=-\int_p^b \dot v(t)\,dt .
\]
In particular \(w/v\) tends at either endpoint to **minus the velocity of that endpoint**, by (J4). Its leading singular contribution in \(\dot v\) comes from differentiating the square root of distance while keeping its argument fixed in momentum.

Put \(U=\max_i|\dot H_i|\). The harmonic function
\[
      \operatorname{Im}F(p+\mathrm i y)
         -U\big(\operatorname{Im} k(p+\mathrm i y)-y\big)
\]
has boundary value \(w-Uv\), zero outside \(D\), decays at infinity and has inward derivative \(\dot H_i+U\ge0\) on \(J_i\), \(-\dot H_i+U\ge0\) on its reflection. If its boundary value had a positive maximum, the maximum would be inside one component. Its inward derivative there would be strictly negative, by the Poisson representation. Indeed in the difference quotient from the maximum all contributions are nonpositive and the quotient from any fixed remote interval outside \(D\) has strictly negative limit. Both harmonic functions in this comparison are Poisson extensions by their decay. This contradiction proves \(w\le Uv\). Using \(-F\) likewise gives \(-w\le Uv\), establishing (J5).

In particular (J3) has invertible differential since its kernel is zero and it is square. The bound (J5) is independent of the number of gaps, their lengths and their locations.

## 3. Exact period and consequences [proved]

Round each \(H_i\) to the nearest multiple of \(\pi/P\), with displacement \(u_i\). Move endpoints using the inverse of the differential of (J3) at the current point applied to \((u,0)\), for one time unit. Put \(h=\pi/(2P)\). If
\[
   A_1> h,\qquad B_i-A_i>2h,\qquad A_{i+1}-B_i>2h                       \tag{J6}
\]
for all applicable indices initially, the ODE is smooth and cannot leave the compact box of radius \(h\) about the initial endpoints by (J5). This box lies inside the open region defining (J3), so continuation gives the full time unit. Thus all \(I_i\) are unchanged and the final \(\omega\) is in \((2\pi/P)\mathbb Z^n\). For every initial phase the exact orbit is periodic with period \(P\). If an initial energy endpoint is \(E\), the new energy differs from it by at most
\[
                      2h\sqrt{E}+h^2.                                 \tag{J7}
\]

For the grid \(a_i=(i-r)/n, b_i=i/n\) with \(0<r<1\), it suffices that \(P=C_0 n\) and \(2\pi/C_0<\min(r,1-r)\). Indeed the positive spacings are at least \(\min(r,1-r)/(2n)\), including the first endpoint's distance from zero. For \(r=.75, C_0=640\), (J7) is below \(.005/n\) for every \(n\). No other estimate on the period map is needed for CLIP.md. One can take \(P=640 n\) in that proof, since its positive powers of the period used in upper estimates still apply, and the few reciprocal bounds are verified there.

**A more precise sum estimate.** For the same grid put \(\Gamma=3r-2>0\), \(\Lambda=1-\Gamma/(2n)\). On the negative side of each moved gap the original upper endpoints of the allowed bands are \((i-r)/n\). On its positive side the original lower endpoints are \(i/n\). Three allowed energies with allowed-band indices summing to at most \(n-1\) have sum at most
\[
             1-\Gamma/n +2\sqrt3\,h+3h^2.
\]
Indeed the original upper endpoints sum to at most \(1-\Gamma/n\), so their square roots sum to at most \(\sqrt3\). At index sum at least \(n\), reduce indices to nonnegative ones summing to \(n\), using monotonicity, and apply the lower bound in (J7) to their finite lower endpoints. The zero endpoint is fixed. Thus the sum is at least \(1-2\sqrt3\,h-3h^2\), including the case of a point above the last gap. The tensor operator with test energy \(\Lambda\) therefore has spectral distance at least
\[
          \frac1{2n}\left(\Gamma-\frac{2\sqrt3\pi}{C_0}
                              -\frac{3\pi^2}{2 C_0^2 n}\right).        \tag{J8}
\]

## 4. Checks and sources

**Numerical.** scripts/slit_action.py computes the slit positions by quadrature of \(k'\) on momentum bands and by (J1). It checks the derivative matrix, (J5) including the interior primitive inequality, and area-preserving ODEs for 1 to 16 gaps. For regular and irregular examples up to 40 gaps, observed inverse row norms with areas fixed were below 1. In contrast, in scripts/exploration/slits.py holding the slit heights fixed gave norms above 1 in some tests. scripts/tilt_momentum.py checks the area preservation and the triple sum estimate. Matching outputs are in the same directories.

**Dependencies [proved as used].** This proof uses only the formulas in NOTES.md §§2–3 and (J1), with elementary complex analysis and smooth finite-dimensional ODEs. In particular no global parametrization theorem for comb domains is needed.
