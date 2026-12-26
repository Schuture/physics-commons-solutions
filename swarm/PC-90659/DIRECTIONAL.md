# Structure factor in resolved momentum regions

**Proved (written corollary).** The bounds in this part strengthen (Q4)–(Q5) of [SCREENING.md](SCREENING.md) in three respects. They keep the direction of the momentum, give a bound for the integral of the squared error where that error is moderate, and hold uniformly over the population fractions. The test resolution can be any fixed power of \(g\). We vary only the pressure lower bound. Two details useful for this argument are an average over **translations of the localization partition** in the original state, and a perturbation with bounded supremum but small \(L^2\) norm.

## Y1. Result

Use the scaled variables and \(S_N(q)\) of Q2, with the same point self term. Take normalized states in any of the sequences in S1 with energy excess per particle tending to zero in the box limit at each fixed \(g,\zeta\), in particular ground states. For \(u>0,\ t\in\mathbb R^3\setminus\{0\}\) use \(F(u)\) in (S1), counting the two radii with multiplicity, and put
\[
 {\cal S}_*(t)=\frac{3|t|}{\pi}\int_0^\infty
     \frac{F(u)}{1+4F(u)/(\pi|t|^2)}\,du,\qquad
 D_N(t)=\frac{S_N(\sqrt g\, t)}{\sqrt g}-{\cal S}_*(t).
\]
Fix \(0<c<C<\infty\), an annulus \(K=\{c\le |t|\le C\}\), and a nonnegative smooth function \(\varphi\) of mass one supported in the unit ball in three dimensions. Use \(\varphi_\ell(t)=\ell^{-3}\varphi(t/\ell)\). For any fixed \(p\ge2\), put \(\ell=g^p\). Then
\[
 \limsup_{N\to\infty}
  \int_K\min\{|\varphi_\ell*D_N|^2,\,|\varphi_\ell*D_N|\}\,dt
       \lesssim_{K,p,\varphi} g .                                      \tag{Y1}
\]
The bound holds also with the profile subtracted **after** smoothing the data. In particular it implies an \(O(\sqrt g)\) bound on the \(L^1(K)\) error. Also, for the family of all Euclidean balls \(B\subset K\),
\[
 \limsup_{N\to\infty}\ \sup_{B\subset K}
    \frac{|\int_B D_N(t)\,dt|}{g+\sqrt{g\,|B|}}\lesssim_K 1 .         \tag{Y2}
\]
The same holds for rectangular boxes instead of balls. Thus the average on a ball of radius \(g^\delta\) for \(0<\delta<1/3\) has error \(O_K(g^{(1-3\delta)/2})\) relative to the **average** of the displayed profile, in absolute units. The average of the profile differs from its value at the center by \(O_K(g^{2\delta})\), since two derivatives on a slightly enlarged positive annulus are bounded by differentiating against a constant times \(F\). Here \(\int F=\pi\sum_a a^2/8\) by Q3.3 and scaling. These statements involve physical ground states, with no average over their rotations or choice in a degenerate eigenspace. They concern integrals, leaving convergence at individual momenta open. All small-\(g\) constants and thresholds in (Y1)–(Y2) are uniform in the spin ratio.

## Y2. Admissible signed tests

Use a slightly enlarged fixed annulus \(K'\) with positive inner radius. Let \(H\) be real, smooth, even and supported there, with
\[
 \|H\|_\infty\le1/8,\quad \|H\|_{L^2(dt)}\le\sqrt g,\qquad
 \|\partial^\gamma H\|_\infty\le C_j g^{-pj}\quad (1\le j=|\gamma|\le64). \tag{Y3}
\]
The \(C_j\) are fixed. We prove
\[
 \limsup_{N\to\infty}\ \sup_H
   \left|\int H(t)D_N(t)\,\frac{dt}{|t|^2}\right|\lesssim g .           \tag{Y4}
\]
Here and below constants may depend on the annuli, \(p\) and \(C_j\). Write
\[
 U(q)=\frac{4\pi g}{|q|^2}H(q/\sqrt g),\qquad
 U^\vee(x)=\int e^{iq\cdot x}U(q)d\bar q,\qquad d\bar q=d^3q/(2\pi)^3.
\]
Set the value at zero to zero for \(U\). Change the scaled energy by the full neutral quadratic with this multiplier, so in our state the change per particle is
\[
 \tfrac12\int U(q)S_N(q)\,d\bar q=
 \frac{g^2}{4\pi^2}\int H(t)\frac{S_N(\sqrt g\,t)}{\sqrt g}
                        \frac{dt}{|t|^2}.                              \tag{Y5}
\]
In particular we include \(U^\vee(0)/2\) per particle in addition to distinct-particle interactions and the background. We will bound this perturbed energy **in the original approximate ground state** below by
\[
 g^2(e_{{\rm FS},*}+R_*+X+I_*)+
       \frac{g^2}{4\pi^2}\int H(t){\cal S}_*(t)\frac{dt}{|t|^2}
       -O(g^3)-o_{N\to\infty}(1).                                      \tag{Y6}
\]
The last error is uniform over the tests at fixed \(g,\zeta\) and population sequence. That is sufficient to prove (Y4) by subtracting the upper bound in (W1) and using both signs of \(H\).

For the lower estimate use (L1) with
\[
 m=g^5,\quad M=50p,\quad L=g^{-M},\quad w_{\rm pad}=g^{-M/5},\quad
 {\cal P}=g^{-10M},\quad {\mathfrak d}=g^{-50M}.
\]
Here \(w_{\rm pad}\) is the width called \(w\) in L3. The letter \(M\) in this file is a size exponent, distinct from the Taylor order in P7.2. The time mesh uses the prescription of L4.1 with this \(\mathfrak d\). At \(p=2\) these are precisely the old parameters. The small momentum projection \(P_0\), temperature and all band parameters in the determinant argument are unchanged. The lower comparisons still work at these larger powers. Specifically, \(\mathcal P^2\) dominates the square-completion loss in L3 since \(V^4=g^{-12M}\). The single-slice dimensions are at most \(O(g^{-33M})\) and \(\sup|E|\lesssim g^{-20M}\), so the same \(\mathfrak d\)-power allowances in L4.1 cover them. All logarithms of polynomial dimensions are \(O_p(1+|\log g|)\). High-block truncation lengths and Taylor orders can be increased after fixing \(p\). Powers used to bound exceptional Gaussian tails beat every fixed polynomial, and a smaller spatial mesh \(h=2\pi/L\) meets all shell-count requirements. In the proof below only the quadratures on the test annulus involve new derivatives.

## Y3. Localization of a signed, directional perturbation

Retain \(j_m(x)=g\,{\rm erfc}(m|x|)/|x|\) as in L3. We handle the sign of \(j_m+U^\vee\) by averaging the localization. There are two uniform estimates.

1. In the original approximate ground state the expectation of the **unperiodized** sum of \(j_m\) over distinct unordered pairs is at most \(C g^{-9}N\) for sufficiently large \(N\) at each \(g,\zeta\). Indeed the original total scaled energy is at most \(C N\) by (W1) and the bounded scaled sea energy, using also (S3). In the lower estimate of that energy discard the nonnegative kinetic energy and the short background self term. The discarded long-range interaction including its background costs at most \(Ngm/\sqrt\pi\), and the short attraction costs at most \(C g^{-9}N\), as in L3. This proves the bound. Divide space into unit cubes and write \(n_i\) for the number of particles in cube \(i\) in a configuration. Since \(j_m\ge c' g\) inside a common cube, this gives \(\mathbb E\sum_i n_i^2\lesssim g^{-10}N\). Hence for any \(R\ge1\)
\[
 \mathbb E\,\#\{i\ne j:|x_i-x_j|\le R\}\lesssim R^3g^{-10}N .           \tag{Y7}
\]
Indeed at most \(C'R^3\) cubes can be near any given cube, and use \(2ab\le a^2+b^2\) on their counts.
2. The Fourier formula and integration by parts in a largest component of \(x\) give
\[
 |U^\vee(x)|\le C g^{3/2}\min\{1,(g^{p+1/2}|x|)^{-64}\}.             \tag{Y8}
\]
This uses \(q=\sqrt g\,t\), the compact support and (Y3). Thus the potential is integrable uniformly over the tests at each fixed \(g\), with integral zero. In physical cubes both background terms for \(U^\vee\) cost \(o(N)\) uniformly over the tests. For precision, the background-background term follows by dominated convergence against the intersection volume divided by the volume, subtracting 1 there. For the electron-background term use the bound by the \(L^1\) norm on particles a distance \(\le R\) from the boundary. Their expected number is at most \(C(\#\text{ unit cubes in the strip})^{1/2}(g^{-10}N)^{1/2}=o(N)\) at fixed \(R,g\), by the count proof of (Y7). For the others use the tail integral in (Y8) since the integral on the whole space is zero. Let \(R\) increase after the box limit. This step does not require a uniform bound on the particle density.

Translate the partition in L3 by a uniform vector in one period of side \(D_{\rm cell}=L-6w_{\rm pad}\). Let \(P(x,y)=\sum_j\chi_j(x)^2\chi_j(y)^2\) for that partition. It is between zero and one. At distance at most \(R_0=g^{-M/10}\), the translation average of \(1-P\) is \(O((w_{\rm pad}+R_0)/D_{\rm cell})=O(g^{.8M})\). Indeed except on intervals of this relative length in any one of the three coordinates, both points are in the same flat part of the same translate. Thus replacing the distinct-particle \(U^\vee\) interaction by the one retained in the summands costs in expectation per electron at most
\[
 C g^{3/2-10}R_0^3\left[g^{.8M}+
              (g^{p+1/2}R_0)^{-64}\right]=o(g^3).                       \tag{Y9}
\]
Here use (Y7)–(Y8), summing dyadic shells beyond \(R_0\) with ratio \(2^{3-64}\). For \(j_m\) dropping the intercell part always gives a lower bound.

For periodization, any retained pair has original distance at most \(\sqrt3 L\), and all image distances are at least \(5w_{\rm pad}\). Summing (Y8) over nontrivial images costs at most \(C g^{3/2}(g^{p+1/2}w_{\rm pad})^{-64}\) per such pair by the summable power, including the finitely many nearest images. Multiply by \(C g^{-10}L^3\) by (Y7), giving \(o(g^3)\) per particle, since \(64(M/5-p-1/2)>3M+12\). The \(j_m\) images are smaller than every fixed power even after that count. These comparisons are pointwise before expectation except for the partition average and the pair count. The weights for the same original pair sum to \(P\le1\), so no number of cells multiplies the image allowance. The periodized perturbation has the Fourier coefficients \(U(q)\) on the grid by absolute convergence and Fourier inversion.

We can now use (L11) with \(v+U\) in the retained pressure Hamiltonian. This application keeps the original chemical potentials, including the empty-species prescription when necessary. The pieces \(u,l\) in L2–L3 are unchanged. There is no factor \(1/(1+\epsilon)\) needed here, by the direct control of the images. The kinetic cost \(O(N/w_{\rm pad}^2)\), cell counts, tangents and sea comparisons used there are uniform in the translation. Their errors have the same allowances as in L3. Integrating that estimate over translations and adding the point self term proves the necessary transfer from the cell bound. We next evaluate it.


## Y4. Pressure comparison over the tests

Use [UNIFORM.md](UNIFORM.md), including its modification of the one-body dispersion. In the following formulas \(v\) is the projected smooth-range multiplier of (L2) with its small-transfer cutoff. Write \(v'=v+U\). For small \(g\) the test shell \(\sqrt g K'\) lies in the hard range \(r\ge g^{.51}\). On this shell \(v\) is bounded above and below by positive constants depending on \(K'\), and \(v/(4\pi g/r^2)\) tends uniformly to one. Hence \(v/2\le v'\le2v\), and both are real even functions with the same tail. Also
\[
 \int_q |U(q)|\lesssim g^2,\qquad
 \int_q\sup_s |w'(q,s)-w(q,s)|\lesssim g^2,                             \tag{Y10}
\]
where \(w'=v'/(1+v'\chi_*)\) uses the same doubled half-sum of the two responses as in (V11) with (W7). Indeed on the shell the first estimate follows by rescaling and \(\|H\|_1\lesssim\sqrt g\). It holds also on the mesh, since \(\|\nabla U\|_\infty\lesssim g^{-p-1/2}\) gives error \(O(hg^{-p-1/2})\) even with bounded enclosing volume. The second estimate follows from the exact difference \(U/[(1+v\chi_*)(1+v'\chi_*)]\) and the lower bound of \(1/2\) for the denominators by T1.

We spell out why the pressure bound (V12) with (V15) still holds, with \(v',w'\) and uniform constants.

* L2 is unchanged. The large momentum reduction in L3 uses positivity of the Fourier coefficients and the total multiplier mass. In the transfer and cutoff (V3)–(V10), the bounds are on the maximum of the multiplier, its support and the upper bounds on each shell. All are preserved up to bounded factors. In particular the frame estimate uses only an upper bound, so it works for this anisotropic multiplier. The reality, inversion and time-reversal properties used in P2–P7 and V1–V5 are preserved because \(U\) is real and even in spatial momentum and independent of frequency.
* All free propagators are unchanged, including their occupation, contact and time identities. The change in the discrepancy in (T16) and W4.1 is at most \(C g^2\) by (Y10), so the first line of (V27) uses the new sea expectation to precision \(O(g^3)\). In (W10) for \(|p|\le4\), the change in the convolution \(d(P)\) is \(O_z(g^2)\) by (Y10) and \(\int_t |G|\lesssim z\). Its product with \(G\) has supremum \(O_z(g^{1/2})\) and squared integral \(O_z(g^4)\). For \(|p|>4\) separate the instantaneous part \(U\) in \(w'-w\). Its contraction is exponentially small by (T3) since a shift on the shell preserves a positive lower bound for the energy at these momenta. The rest is bounded by \(C|U|r^2/(r^2+s^2)\) by (T8) and the difference formula, apart from the time error bounded in L4.1. Its integral in \(q,s\) is \(O(g^{5/2})\) since \(r\asymp\sqrt g\ge\vartheta\), and \(|G(P+Q)|\lesssim |p|^{-2}\) on this shell. Thus the high momentum bound after (W10) is preserved, also in the smaller projection. These estimates use the radial proof of (W10) only for the unchanged part.
* In D1–D6, W5, W6 and V5 all upper estimates use the preceding contraction bounds, \(0\le w'\le C v\), the high cancellations for an instantaneous interaction, and the bound \(O(g^{3/2})\) for \(\int_q\sup_s |v'-w_h'|\) from T5.1 and (Y10). The instantaneous part can always be taken to be \(v'\). In (D10) the upper bound for the absolute product in (T10) uses \(v'\le2v\) as in W3.1. None of the operator estimates, graph ranks, powers or Gaussian comparisons require angular regularity. The same argument gives (V15) and hence the pressure upper bound with the same allowances. If one species is absent its empty determinant is estimated as in V3.
* The resulting retained \({\cal L}_{4,a}(w'_h,w'_h)\) differs from the old one by \(o(g^3)\). Write \(w'_h=w_h+\delta w\) and \(w_h=v-u\), with \(u\) as in (T11). In \({\cal L}_{4,a}(v,\delta w)\) sum the two independent pair frequencies as in (T19). Estimate the resulting expression by the second bound of (Y10) times the maximum on the test shell of \(\int_s\int_{i,j} v_{i-j}|B_i B_j|\). This is at most \(C_z g^2 g^{3/2}\) by (T10) and W3.1. This bound applies directly to the projected lattice expression, using the positive majorants as in D5. In the terms with \(u,\delta w\) and \(\delta w,\delta w\) discard the all-high term by T5.1 before bounding by the product of spatial masses of frequency suprema times \(C_z\), as done there with a bounded spatial label. This gives \(O_z(g^{7/2})\) or better. This proves the needed form of the third line of (V27) without recomputing the exchange integral.

Consequently the changes left to compute for the lower energy are in the sea, including the self term, and in the subtracted logarithm in (V27). The terms without perturbation already have the uniform evaluations of W4.

## Y5. Identification of the variation

At radius \(r=|q|\), let \(S_{{\rm FS},*}(r)\) denote the continuum free structure factor with self term. By the cap computation in Q3.1,
\[
 S_{{\rm FS},*}(r)=
 \tfrac12\sum_a a^3
 \begin{cases}
   3r/(4a)-r^3/(16a^3),& r\le 2a,\\
   1,&r>2a
 \end{cases}
 =\tfrac38 r\sum_a a^2+O(r^3)
\]
uniformly even when \(a\) crosses \(r/2\). The actual additional sea term is \(\tfrac12\int U(q)S_{{\rm FS},*}(|q|)\,d\bar q\) up to negligible error, since all exchange contractions are within one species. For the sea quadrature, use the derivative bound in (Y10), the spherical strips of U9.1 and \(h=2\pi g^{50p}\). Thus in the normalization \(g^2/(4\pi^2)\) of (Y5) the profile from the sea is \(3|t|\sum_a a^2/8\) up to an integrated \(O(g)\) error.

For the subtracted logarithm we can use both frequency quadratures and replace the occupations by their seas and remove the extra floor with total cost \(O(g^3)\) per scaled volume by W4.1. The proof uses only \(v'\asymp v\) and monotonicity of the responses in absolute frequency, after the time error of T1. Spatial comparisons in T2 have the same allowances up to \(O(hg^{-60-p-1})=o(g^3)\), since in the difference of the two logarithms the only new outer change within a cube is \(O(hg^{-p-1/2})\). More explicitly the derivative of the subtracted log in a shell multiplier \(v_1\) is \(-v_1\chi_*^2/(1+v_1\chi_*)\) with integrable frequency majorant by (T8), and the free bubble quadrature is unchanged. There is no angular approximation in the remaining scalar integrals.

Take \(q=\sqrt g\,t,\ s=|q|u\) at positive frequency. In the difference of logarithms on this shell replace the bubble by \(F(u)/\pi^2\). Indeed W4.1 gives an error \(O_z(g)\) in \(L^1(du)\) for dropping the Fock dispersion and kinetic change after removal of the floor. The free expression \(L_*(|q|,u)/\pi^2\) has error \(O(g)\) in that norm by (S4). The bubbles are uniformly bounded by the static estimate. In the shell multiplier \(v\), use \(4\pi/|t|^2\) at error \(O(g/B^2)\) in supremum, \(B\) as in L1. The derivative in \(v_1\) just given is uniformly Lipschitz in the bubble. The second derivative in \(v_1\) is bounded in absolute value by \(\chi_*^2\). Integrating over the change \(U\) as in Q3.3, the replacements thus cost \(O_z(g^2 g\|H\|_1)=o(g^3)\).

Put \(Y=4F(u)/(\pi|t|^2)\). The change of the subtracted ring per particle, in scaled energy units, is therefore
\[
 \begin{split}
 &\frac{3g^2}{16\pi^2}\int |t|\,dt\int_0^\infty
      \left[\log\left(1+H(t)Y/(1+Y)\right)-H(t)Y\right]du+O(g^3)\\
 &\qquad=-\frac{3g^2}{16\pi^2}\int |t| H(t)\,dt
              \int_0^\infty\frac{Y^2}{1+Y}\,du+O(g^3).
 \end{split}
\]
The prefactor uses \(1/(2\rho_*)\), \(d^3q/(2\pi)^3\) and \(ds/\pi\) on \(s>0\). Taylor's remainder is bounded by \(C g^2\int H^2\,dt\int F^2\,du\), at most \(C' g^3\), by (Y3) and the uniform bound \(F(u)\lesssim(1+u^2)^{-1}\). The sea gives the same magnitude of prefactor with the positive integrand \(Y\), since \(\int F=\pi\sum a^2/8\). Their sum reduces to \(Y/(1+Y)\). This proves exactly (Y6), and therefore (Y4).

## Y6. Passing from the tests to (Y1) and (Y2)

Set \(D_\ell=\varphi_\ell*D_N\), \(A_N=\int_K\min(|D_\ell|^2,|D_\ell|)\) and
\[
 u_N={\bf1}_K\max(-1,\min(1,D_\ell)),\qquad
 c_N=\min(1,\sqrt{g/A_N})
\]
with \(c_N=1\) if \(A_N=0\). Thus \(\int u_N D_\ell=A_N,\ \|u_N\|_2^2\le A_N\). Write \(\check\varphi_\ell(t)=\varphi_\ell(-t)\). Take \(H\) to be the even part of
\[
 c_0 |t|^2 c_N (\check\varphi_\ell*u_N)(t)
\]
for a sufficiently small fixed \(c_0>0\) depending on the annuli. This satisfies (Y3). Indeed Young's inequality here follows by averaging translated functions with the probability kernel, and its derivative bounds in \(L^1\) are \(C_j g^{-pj}\). The factor \(|t|^2\) has bounded derivatives on the enlarged compact set. The integral against \(D_N(t)/|t|^2\) is unchanged by symmetrization since \(D_N\) is even, without any assumption on the state. By Fubini we obtain \(\limsup_N c_N A_N\lesssim g\) from (Y4). Since \(c_N A_N=\min(A_N,\sqrt{g A_N})\), this gives (Y1). On a slightly enlarged annulus \({\cal S}_*\) is uniformly Lipschitz, so using the unsmoothed profile with the smoothed data changes the left side by \(O(\ell)\) by the Lipschitz constant 2 of \(x\mapsto\min(|x|^2,|x|)\).

For any measurable \(E\) in that enlarged annulus the integral of the absolute smoothed error over \(E\) is bounded by \(A_N+\sqrt{|E|A_N}\), splitting at absolute error one and using Cauchy–Schwarz. This statement uses the version of \(A_N\) with the enlarged annulus and, if desired, the unsmoothed profile. Take \(p=2\) and fix a single smooth probability kernel. By positivity of \(S_N\), its integral in rescaled variables over a ball is between the integrals of its smoothing over the contraction and enlargement of the ball by \(\ell\), with the contraction empty if necessary. The same holds with each face displaced outward or inward for boxes. The volumes of the changes are \(O_K(\ell)\), since all the sets are bounded, so for the profile the corresponding error is \(O_K(\ell)\). Applying the preceding smoothed error bound gives (Y2), since \(\ell=g^2\) and \(\sqrt{\ell g}\le g\). All these comparisons hold before taking the supremum and limsup.

**Numerical.** [directional.py](audit/directional.py) checks the derivative and spin normalizations, anisotropic Fourier formula on signed point configurations, neighbor counts, translation losses, and the dual test including a nonsymmetric smoothing kernel. See [directional.out](audit/directional.out). These tests do not simulate a thermodynamic ground state.

