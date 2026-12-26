# A uniform estimate up to loss of the minority Fermi sea

**Proved (written argument).** This part strengthens (V2). Use [SPIN.md](SPIN.md) for the notation (S1)–(S3), including the actual polarized sea in the subtraction. There are \(C<\infty\) and \(g_0>0\) independent of \(\zeta\) such that for all \(0<g=\alpha r_s<g_0\), all \(-1\le\zeta\le1\), and either box limit along any of the population sequences specified in S1,
\[
 \left| e^\pm_{c,*}-(R_*+X+I_*)\right|\le Cg .\tag{W1}
\]
In particular this is uniform even if the smaller of the two radii is comparable to \(g^{1/2}\). By the uniform integral estimate (S3) this proves
\[
 e^\pm_{c,*}
 = A_*\log r_s+C_*
    -2r_s\sum_{a>0}D_a\log_+(a/\sqrt{\kappa})+
      J_* r_s\log r_s+O(r_s).
 \tag{W2}
\]
Here \(a\) in a sum runs over the two spin radii with multiplicity, omitting zero. The volume limit still comes first. The two limits coincide by the separate packing argument of [SECTORS.md](SECTORS.md). In particular constants in quantities tending to zero in the volume at fixed \(g,\zeta\) need not be uniform.

For example if the smaller radius is \(a_{\min}=g^\delta\), \(\delta>0\) fixed, subtract the instantaneous \(A_*\log r_s+C_*\) and divide by \(r_s\log r_s\). The limit is
\[
 \Lambda_*(1)+(1-2\delta)_+\,\frac{\alpha\,2^{-1/3}}{8\pi^3}.
 \tag{W3}
\]
Indeed (S6) is the limiting contribution of the smaller radius to the direct coefficient through positive radii, and \(-2\log_+(a_{\min}/\sqrt\kappa)/\log r_s\to(1-2\delta)_+\). This gives a two-sided transition formula for the ground-state energy. In contrast with (W2), substituting \(\Lambda_*(\zeta) r_s\log r_s\) for both logarithmic terms of order \(r_s\) does not yield a uniform \(O(r_s)\) error. For example take \(a_{\min}=g\) in (W3).

The proof will use the estimates of U1–U10 for the trial and the **cutoff** pressure argument V1–V6 for the lower bound. We detail changes to their parameters, shell geometry and powers below. In particular one cannot simply take the supremum of the constants in the fixed-spin proof. Use \(z=1+|\log g|\) and \(C_z=C z^C\) as in P1. Constants at any fixed degree of a polynomial are allowed to depend on that degree. Throughout this part the constants, including the exponents in \(C_z\), can be taken independent of the radii. Exact absence of one species already follows from (S2) and (V1) with just that one fixed choice of positive radius. It therefore suffices to prove (W1) for all **positive** radii with uniform estimates.

## W1. Changes on the trial side

We use S3. First take both radii at least \(\sqrt g\). Only the upper trial in this section uses (U1), including \(h=g^{4096},\ \lambda=g^{20}\). Write \(a\) for either radius. At least one radius is at least one, and both are at most \(2^{1/3}\).

### W1.1 Different operator norm cutoffs for the two spin graphs

The counts and bounds in (U7) hold uniformly on the union, using the larger radius for the lower bound on \(\varepsilon_k\). On the individual list of radius \(a\), the normalized count is \(O(\min(a^2 r,a^3))\) and the normalized sum of \(D_i^{-1}\) is \(O(a)\). Indeed the same disk difference is at most \(2\pi r u\), with longitudinal coordinate \(u\le a+r/2\), and at \(r>4a\) the gap is at least \(r^2/4\). For the count use the layer of width \(r\) at the boundary of the ball. Errors in the cubical approximations of U2.2 are smaller than \(g^{4000}\), as before. The lower bound on \(\varepsilon_k\) at \(r\le1\) still follows by using the fixed slice \(1/4\le u\le1/2\) in the larger ball.

Use a subscript \(aa\) for compression of the joint \(A\) in (U3) to the individual spin list. Dropping screening at \(r\ge\sqrt g\), and using the small-\(r\) diagonal bound in U2.2 otherwise, gives
\[
 \operatorname{tr}(A_k)_{aa}
 \lesssim \begin{cases}
  ga/r^2,&r\ge\sqrt g,\\
  a+a^2\sqrt g/r,&g\le r<\sqrt g.
 \end{cases} \tag{W4}
\]
In particular use **separate** balls in both the ket and the bra, of operator radii \(b_a=t g^{1/3}/\sqrt a\) with a common \(1/2\le t\le1\). They are all \(O(g^{1/12})\). The covariance \(\mathscr C\) of (U14) on the direct sum has the same unweighted bounds (U8), by (U7) on the union. Let \(H_b\) multiply each spin component on each copy by its \(b_a\). Then
\[
 \|H_b\mathscr C H_b\|\lesssim g^{1/6}.
\]
Indeed \(0\le\mathscr C\le2\operatorname{diag}(A,A)\), and the trace of each transfer block of \(H_b A H_b\) satisfies this bound by (W4). Conversely the absolute Hessian form of \(F_0\) on a joint increment \(w\) is bounded by \(C\|H_b w\|^2\), since the log overlap is a sum of spin traces and (U15) applies on each with the changed factors in S3. Thus on the Gaussian range the Hessian conjugated by \(\mathscr C^{1/2}\) is \(O(g^{1/6})\) in norm. This is sufficient for the same even log-concave tilt relative to covariance \(2\mathscr C\) as in U4.

For the variance bound (U9) on spin \(a\), scaling both momenta by \(a\) replaces the volume by \(Va^3\), the coupling by \(g/a\), and the floor by \(\lambda/a^2\). Indeed the diagonal entry is bounded by \(C g/(V r^2 D_i)\), and these are exactly the changes in this upper bound. The lower transfer threshold is now \(g/a\) and the normalized mesh \(h/a\). The proof of (U9) on bounded rescaled momenta uses only the logarithm of the distance to the rescaled unit sphere plus that floor. Its powers have uniformly bounded radial integrals. On the tail the fourth power decay still applies. The Riemann errors in that proof stay negligible since \(a\ge\sqrt g,\ \lambda/a^2\gtrsim g^{20}\), so the inverse floor and the Lipschitz bounds have the same power allowances as there. In particular
\[
 \sum_{p\text{ of spin }a}\sigma_p^j
      \lesssim_j V g^j a^{3-j}\qquad(j\ge1).
 \tag{W5}
\]
The projections at large **unscaled** momenta in (U17) have the original bounds, since there the entry estimate is \(C g/(V |p|^4)\) for the particle momentum \(p\) of length at least 2.

By (U10)–(U12), the bound on the right of (W5) also holds for the mean \(2j\)-th power of the Schatten \(2j\)-norm on that spin. For \(j=1,2,3\) this gives all of (U16) used in the energy bounds with the original uniform powers. For the boundary argument, division by the \(2j\)-th power of \(g^{1/3}/(2\sqrt a)\) gives at most \(C_j V a^3 g^{j/3}\). The choice of arbitrarily large fixed \(j\) thus still makes the loss smaller than every fixed power. Apply U4.1 to the variable \(t\), using the maximum of the four operator norms divided by \(g^{1/3}/\sqrt a\) in the ramps. The extra Lipschitz constant is polynomial. All of (U18)–(U19) follow as before. This verifies S3.1 with uniform bounds.

### W1.2 Energy, small transfers and missing populations

The estimates in U5–U6 use (U8), (U16) for the first three moments just checked, (U17) and the shift bounds, now with \(\sum_{j\in I_a}v_{p-j}\lesssim g\) uniformly by inclusion in a ball of radius 2. In (U25)–(U26) one may start the large-transfer estimates at 8 and take the two balls about \(\pm k\) to have radius 2. As in S3.2 the first shell \(s=1\) in (U26) includes all smaller momenta below radius 2. Equation (U28) still uses the count on the entire union.

For U7.1, take the larger of the two transfer lengths \(r\le 1/16\). For the discarded tails use the same disk bound \(2\pi |k|u\) for each spin. For the retained overlap, when \(r\le a/16\), the proof on rays applies in units of \(a\), multiplying the two time variables by \(a^2\). The product of the rescaled time and rescaled transfer length is at most \(aT_*\). Thus the overlap divided by \(V\) is at most \(C a^3(r/a)^2(1+a T_*)\) plus the cube error of U7.1. Equivalently make the cube replacement first in the original variables, for which the exponential Lipschitz bounds and strip volumes are uniform. If \(r>a/16\), the volume bound \(C a^3\le C' r^3\) already suffices. This proves (U35) and the summation step with uniform constants.

In U8–U9 take the interior transfer range up to \(R-\max a\), with the same large-\(r\) bounds at \(r>8\). Quadrature uses the absolute floor throughout and strips about spheres of bounded radii, or the fixed outer cutoff, so all powers are unchanged. For the direct and insertion floor errors use the same \(C r u\) slice bound and \(u\le a+r/2\), with the tail starting at 8. In the \(X_h\) estimate use the scaling factor \(a^3/2\) in S3.2. Thus at radius \(a\) the small-transfer omission in its coefficient costs \(O(a^3(g/a)^2)\), the large-transfer tail \(O(a^3(a/R)^3)\), and the gap-floor error \(O(a^3(\lambda/a^2)z)\), by Section 3 of the notes. For the product in (U38), the integral of \(K\min(1,(g/a^2)/r^2)^2\) in the rescaled variables is \(O(g/a^2)\) by U9.2 since \(g/a^2\le1\). Include the same factor \(a^3/2\). The tails of the first-order insertion use
\[
 \|P(r/a,\cdot/a)\|_1\lesssim a\min(1,(a/r)^3)
\]
by Section 7. This proves (S8) uniformly for the two active species.

If the minority radius is \(a<\sqrt g\), use the joint construction with just the majority radius active, and a free minority Slater determinant filling its own ball. Here “active” refers to the spin in the construction. The transfer threshold in the trial is still \(g\). The minority does not change the mean-zero periodic interaction of the other species since the two states are independent with constant densities. We now bound what has been omitted from the comparison. The exchange coefficient omitted is \(a^3 X/2=O(g)\). For the ring use the derivative of its integrand in \(L_*\), in absolute value bounded by \(C\min(q/g,1/q)\) since \(L_*\lesssim1\). The omitted \(aL(q/a,u/a)/2\) has \(L^1(du)\) norm at most \(C a^2\min(1,a/q)\) by the large-\(q\) bound in S2. Integrating up to and above \(\sqrt g\) gives \(O(a^2+a^3/\sqrt g)=O(g)\). In the insertion, changing \(L_*\) inside \(l/(1+\kappa l/q^2)\) costs at most \(C\min(a,q^2/g)\) pointwise. Against the majority \(P\) this costs \(O(g a(1+|\log a|+z))=O(g)\) using its integrable large-\(q\) bound. The omitted minority \(P\) costs at most
\[
 Cg\int_0^\infty \min(1,q^2/g)\,a\min(1,(a/q)^3)\,\frac{dq}{q}\lesssim g
\]
by splitting at \(a,\sqrt g\). This proves the same comparison. If \(a<g^5\) use an empty minority sea on this cell. The change in the mean density is \(O(g^{15})\) and the omitted sea moments are \(O(a^5+g a^4)\) in scaled units.

Finally (U43) uses the unweighted covariance bound and the rank of the full occupied space. The free Slater determinant, if present, is included as a constant transition projector. All the bounds in U10.2–U10.3 thus hold uniformly. For the fillers in S3.3, if \(a\ge g^5\) at least \(c n g^{15}\) spins can be converted per cell in either direction by the uniform lattice count, so the limiting fraction of fillers needed is \(O(hg^{-15})\). If \(a<g^5\) start from all majority and the fraction needed is \(O(g^{15})\). The dilation error in this last case also allows \(O(g^{15})\) in the relative cell size, paid even with the \(O(R^2+1)\) energy bound. The flux proof of S3.3 is uniform. This completes the upper bound in (W1).


## W2. A change to the finite pressure for the lower bound

Return now to the parameters of (L1) and use the proof through (V15), including the Fourier cutoff (V8). For clarity the notation \(a\) below is always a spin radius. In estimates from P2–P7 use \(d,e,f\) as low band sizes. Put
\[
 \vartheta=g^{3/2},\qquad
 A=\max(g^{3/5},\min(1,a)),\qquad D=\vartheta/\sqrt A .
 \tag{W6}
\]
These \(A,D\) are local to the lower-bound proof in this file. For \(\vartheta\le D\le d\le1\) define
\[
 j_d=\max(A,\sqrt d),\qquad m_d=d/j_d .
\]
In particular \(D\le A^2,\ j_D=A\). Write \(t_p=(|p|^2-a^2)/2,\ \delta_p=|t_p|\). Replace the one-body dispersion \(E_a\) of V1 by
\[
 E_a^\sharp(p)=E_a(p)+\tfrac14\operatorname{sgn}_F(t_p)(D-\delta_p)_+,
 \qquad \operatorname{sgn}_F(t)=
 \begin{cases}1&t>0,\\-1&t\le0.\end{cases}
 \tag{W7}
\]
Keep \(c_a=-\sigma_a\). The counterterm cancels the original Fock term just as before. The point of (W7) is to use a larger lower bound on the gap when the smaller sphere no longer gives the uniform cap estimate (T9) in its original form.

Here are the requisite counting facts. For \(D\le d\le1\), the shell \(\delta_p\le C_0 d\) has spatial volume \(O(d j_d)\), and its intersection with any ball of radius \(l\ge h\) has volume
\[
 \lesssim\min(l^3,d l^2/j_d,d j_d).
 \tag{W8}
\]
These bounds hold also for the normalized lattice counts. Indeed the shell has outer radius \(O(j_d)\) and thickness \(O(d/j_d)\). If \(a<g^{3/5}\), then \(D=A^2\) and one uses just the ball of radius \(C\sqrt d\). The claims follow by the cap bound in T2 and thickening the sets by \(2h\). For two such shells at a nonzero displacement of length \(r\) the bound \(Cde/r\) for widths \(d,e\) still holds. In parallel and squared-transverse coordinates the two signed energies have constant Jacobian of modulus \(r/2\), with the area factor \(\pi\) from integrating the angle. These arguments include shells touching the origin. More generally the volume of \(\delta_p\le d\), for \(g^4\le d\le 2\), is \(O(d)\) uniformly, also with L1's mesh.

It follows that (L4) and the reduction in S4.1 through (L13) are uniform. In particular (L7) uses only the last count, and the empty portions of a thin shell cause no loss. The estimate \(\|\rho_q F\|^2\lesssim V|q|\) at small nonzero shifts uses a boundary strip of actual spatial width \(|q|\) in each ball, valid also for \(|q|\ge a\). The sea moments and the tangent error use only bounded radii. Changing the finite Hamiltonian in (L3) by (W7) costs in operator norm per volume at most
\[
 C\sum_a D^2 A\le C' g^3
\]
by (W8) and exclusion, for **all** particle numbers. The same bound controls the change in its sea expectation and in its pressure by eigenvalue comparison. This justifies using the modified pressure even though we have no control on the number of excited particles in an individual spin.

In the new dispersion the slope in signed kinetic energy, in the sense of difference quotients, is at least \(1/2\) by monotonicity of \(\sigma_a\). Also \(|E_a^\sharp|\gtrsim D+\delta_p\), with the same sign as \(t_p\) using the convention in (W7). Thus (T6) holds with \(D\) replacing the floor in its first bound. The finite one-slice proofs (L14), (V3)–(V10), the algebra in (V11)–(V14) and (T1)–(T5) all apply with unchanged allowances. Neither the size of the spatial cutoff nor the time mesh is changed. The independent Gaussian in (V14) again uses the common screened covariance, formed with these two dispersions.

We give details of the modifications to the remaining estimates, retaining the notation of those estimates for objects computed with (W7). In particular comparisons with the zero-temperature **free** dispersions will remove the extra term.

## W3. Thermal bounds

### W3.1 Occupations, response and cap estimates

Let \(N\) be the Fermi function of \(E_a^\sharp\) and \(n\) the sea of radius \(a\). Outside \(\delta_p\le C z^2 D\), \(N-n\) is negligible to every fixed power, with exponential decay on the unbounded tail. Its integral is \(O(D A)\) by summing \(\exp(-c\delta_p/\vartheta)\) with (W8), starting with the whole first band. In these estimates one can also use a support statement in ordinary **radius**. If \(A\ge g^{1/4}\), then \(a\) is comparable with \(A\) and the layer has width \(O(z^2 D/A)=o(g)\). If \(A<g^{1/4}\), even at the jump the difference is negligible to every fixed power since \(D/\vartheta=1/\sqrt A\). In the latter case one can use the original sea for support estimates. The derivative of the Fermi function in energy on the exceptional tails has the same negligibility, including its possible factor \(\beta\).

For \(r=|q|\ge g\), use the mixture of balls as in T2. In that mixture, the radii have moments of every fixed positive integer order \(k\) bounded by \(C_k A^k\), by the preceding support estimate, or directly from the tails at \(|p|>2a+C\sqrt D\). The static integral for each ball of radius \(a'\) is at most \(C a'\) by the slice proof of T2 for \(r\le4a'\) and the gap bound otherwise. Thus the static bound for a single spin, either occupation, is \(O(A)\). At \(r>5\) retain also \(O(r^{-2})\). For the first moment of the gap with \(r\le5\), the difference of the Fock terms is bounded by \(C g r(1+|\log r|)\) at \(r<1/2\), uniformly in \(a\). This follows by scaling (T7) when \(r<a/2\) and using the bound \(C g a\) otherwise. The additional difference due to (W7) is \(O(D)=O(g)\). Thus on bounded momenta the entire gap is \(O(r)\) for \(r\ge g\), and the lune mass is \(O(r)\). For \(r>5\) the large transfer proof of T2 is unchanged. These bounds prove (T8) uniformly for the sum and therefore (T13) for the common multiplier. The statement about thermal static values at zero gap uses the derivative convention of (T5), or the spatial comparison below.

For the mesh replacements in T2, the jump in (W7) only adds a spherical strip to the exceptional cubes. Elsewhere its extra term is Lipschitz with bounded slope in energy and the uniform modulus for the Fock term just proved suffices. Thus the same time and spatial error allowances there apply, including the comparison with the radial continuum response in T3. In particular we can use the static integral bounds in lattice estimates. At transfer radii past the comparison range, the Gaussian multiplier tail suffices in sums involving \(v_q\). For a large transfer estimate directly in a lattice bubble, the region with one argument in the ball of radius 2 uses the lower gap \(c r^2\) for \(r\) sufficiently large and the occupation mass bound. The rest uses the exponentially small derivative bound on the interval of energies when both arguments are outside that ball. Such tails beat polynomial dimensions and cutoff radii here.

With the kernel \(B_p(Q)\) of (T5), (T9)–(T10) are replaced or verified as follows. For the thermal occupation, the argument by the gap or the derivative gives \(|B_p|\lesssim(D+\delta_p)^{-1}\) since \(|E_a^\sharp(p)|\gtrsim D+\delta_p\). This bound holds also with \(p+q\). Consequently
\[
 \sup_i\int_j v_{i-j}|B_j(Q)|\lesssim C_z g/A,\qquad
 \int_p |B_p(Q)|\lesssim \min(A,r^{-2}).
 \tag{W9}
\]
For the first bound, use (W8) on bands \(d\) with \(v\) on dyadic balls to get \(C_z g d/j_d\) for the weighted shell, then divide by \(d\) and sum. The large spatial tail uses T2's integrable convolution. The second bound follows from the static estimate. At \(r>5\) the first bound improves to \(C g/r^2\) as in (T20). These estimates work for the lattice and continuum and for the lattice projection used in D5 by extending nonnegative bounds. Their product proves the supremum estimate of (T10), allowing powers of \(z\). For the frequency integral, both contributing labels of a \(B\) pair are within a shell of ordinary width \(O(r)\) at \(r\le1\), up to the tails just checked. The integral of \(v\) over such a shell is at most \(C_z g r\), uniformly by the cap area estimate with the ordinary width. Apply the square bound on \(B_p\) in T2 and the static integral. At \(r>1\) use the two bounded balls. Thus both bounds of (T10) hold, also for the absolute product majorants. All coincidence terms of the frequency sum use the original temperature \(\vartheta\), which is at most \(D\).

### W3.2 Adjacent contractions with a small sphere

With \(d(P)\) defined by (T11) for this spin, (T12) takes the form
\[
 \sup_P |d(P)|\le C_z g^{3/2},\qquad
 \sup_P |d(P)G(P)|\le C_z g^{.01},\qquad
 \int_P|d(P)G(P)|^2\le Cg^3 .
 \tag{W10}
\]
The last bound has **no** logarithmic loss. Use the projections and spatial ranges of (T12). For the frequency-independent part of the convolution the discrepancy between the Fermi and sea occupations against \(v\) is \(O_z(g D/A)\) by the cap bound, with the extra factor \(\exp(-c D/\vartheta)\) from the energy floor on the whole layer. This extra factor absorbs every power of \(1/A\) since \(D/\vartheta=1/\sqrt A\). The tails outside \(z^2D\) are negligible. Equivalently this follows by summing the thermal derivative bounds over shells. Thus this cost is \(O_z(g\vartheta)\). Removing the missing ball and the Gaussian factor costs \(O(g^2+g/B^2)\). At \(|p|>4\) the occupation contribution to the error has the improved bound \(C_z g\vartheta/|p|^2\). The cutoff \(r<g^b\) of the hard reference and the large-\(r\) terms in T3 give the same costs as there. In particular at \(|p|>4\),
\[
 |d(P)|\lesssim g/B^2+C_z g^2/|p|^2.
\]
Indeed the low-\(r\) convolution with \(v-w\) there uses its \(L^1\) bound in all variables and the high momentum estimate for \(G\). At \(|p|\le4\), apart from \(U(P)\) of (T14) the bound is \(C_z(g^{1+b}+g^2)\), \(b=.51\).

For \(U\) the bound \(C_z g^{3/2}\) follows at once from \(\int_q\sup_s|v_q-w(Q)|\lesssim g^{3/2}\) on its support and the time \(L^1\) bound. Put \(d_*=\max(D,\delta_p,|t|)\) at the external label and use \(H=\sqrt g\). For \(d_*\ge g^{1/4}\) we can use
\[
 |U(P)|\le C_z g^2/\min(1,d_*).
 \tag{W11}
\]
Indeed for \(d_0=\min(1,d_*)\), transfers with \(r\) or \(|s|\) at least \(c d_0\), with sufficiently small fixed \(c\), cost at most the stated amount by integrating the spatial supremum of (T13) on this part and using the time \(L^1\) estimate. For example the frequency tail uses \(\int_0^1 g^2/(r^2+c^2d_0^2)\,dr\). On the rest the energy distance or the cyclic time distance at the other label is at least \(c' d_0\), and \(\int_{q,s}|v_q-w(Q)|\lesssim C_z g^2\) on the range of (T14).

For \(d_*<g^{1/4}\) and \(A\le g^{1/10}\), use the initial bound \(C_z g^{3/2}\). Here \(|G|\le C/D\le C g^{-3/2+.05}\). Also the space-time volume per dyadic band \(d\) is \(O(d^2 j_d)\) by (W8), where \(j_d\lesssim g^{1/10}\). This absorbs logarithms in the square integral.

Finally suppose \(d_*<g^{1/4},\ A>g^{1/10}\). Then \(|p|\asymp a\asymp A\). In a shell \(r\asymp l\) the angular slope of the signed energy is now comparable with \(A l\). In the proof of (T15), when \(d_*\le A H\) the sum of the opposite denominators before inversion is \(O(d_*+l^2+g z l)\). The two extra terms in (W7) are \(O(D)\), already included. The integrated power \(-3/2\) is at most \(C(A l)^{-1/2}\) by the same time sum and angular integration. With \(M_l=g^2 l/(g+l^2)\), the shell bound becomes
\[
 C M_l\left(\sqrt{d_* /(A l)}+\sqrt{l/A}+\sqrt{g z/A}\right).
\]
Summing gives
\[
 |U(P)|\lesssim g^{3/2}
      \left(\sqrt{d_* /(A H)}+\sqrt{H/A}+\sqrt{g z/A}\right)
      +O(g^{10}) . \tag{W12}
\]
When \(A H\le d_*\le H\) use the aligned time sum and angular estimate of T3 with \(A l\) in the angular denominator, giving \(C g^{3/2}(1+|\log A|)\) after summing. When \(d_*>H\) use this same bound times \(\sqrt{H/d_*}\). For the latter claim the estimates at \(L_l=\max(l,H)\le c d_*\) in T3 use only the bounded upper spatial slope of the kinetic energy, except that the aligned tail logarithm is bounded now by \(C(1+\log_+(d_*/l)+|\log A|)\). Summation costs at most \(C g^2(1+\log(d_*/H)+|\log A|)/d_*\), sufficient as stated.

These estimates give \(|U G|\lesssim C_z g^{.01}\), using \(D\ge\vartheta,\ A\ge g^{1/10}\) in (W12). For the square integral below \(d_*=g^{1/4}\) with \(A>g^{1/10}\), the band factor after \(|G|^2\) is \(O(A)\). The geometric parts of the bounds sum with at most \(C A(1+|\log A|)^3\) in the coefficient of \(g^3\), including the intervening band range of length \(O(1+|\log A|)\) on a log scale. The constant terms from (W12) cost at most \(C_z(H+g)\) in this coefficient. The region of (W11) is harmless by its strict power and the time tail of \(|G|^2\). The high spatial tail and the remaining terms of \(d(P)\) use the proof at the end of T3, with \(D\ge\vartheta\). This proves (W10).


## W4. Uniformity in the evaluation of the pressure terms

Here we prove the estimates of (V27) with absolute \(O(g^3)\) errors for the modified pressures. The Hamiltonian in that equation can be taken either with or without the change (W7). For later use the estimates of (T10) and (W10) are with (W7), and will be used in estimating the remaining Taylor terms as well.

### W4.1 Free and ring terms

In (T16) the free-pressure correction follows by integrating \(\vartheta e^{-c\delta_p/\vartheta}\), bounded in integral by \(C\vartheta D A\lesssim g^3\), using (W8) up from \(D\). In the terms linear and quadratic in \(N-n\), use
\[
 \int|N-n|\lesssim D A,\qquad
 \sup_i\int_j v_{i-j}|N(j)-n_j|\le C_z g\vartheta,\qquad
 \sup_i|c_a(i)-\int_j v_{i-j}n_j|\lesssim g^2
\]
by W3. The first bound is at most \(C\vartheta\). Thus the errors here are \(o(g^3)\), leaving the exact sea terms with the multiplicities of (V27).

In (T17) use the monotone frequency comparison for the sum of the two spins, again at total cost \(O(g^3)\). For each spin replace the thermal occupation by its sea as in T4 and **then remove** the floor perturbation (W7). Both steps change the response in \(L^1(ds)\) by at most \(C D A\). For the second step the two integrands differ only if an argument is in the shell of width \(D\). Use \(\int_{\mathbb R}|x|/(x^2+s^2)\,ds=\pi\) for nonzero \(x\), with the vanishing numerator at zero gap on the sea. The static estimates at the intermediate values are still bounded since both dispersions have slope bounded below and the occupations are radial nonincreasing. Consequently the total change in the log remainder is \(O(g^3)\), using the integral of \(v\min(1,v)\) as before. The removal of the multiplier cutoffs uses the same uniform \(O(\min(r,1))\) lune volume.

For clarity write \(x=r y>0\) for the free gap on a positive lune, and \(x'=(1-\lambda)x+d_1\), \(d_1=\sigma_a(p+q)-\sigma_a(p)\ge0\), now with no floor. For \(g\le r\le5,\ j=\max(a,r)\),
\[
 0\le d_1/x\ \lesssim\ (g/j)(1+|\log x|).
 \tag{W13}
\]
Indeed for \(r\le5a\) use (T7) in units of \(a\). Since \(x\le C a^2\), \(|\log(x/a^2)|\le C+|\log x|\). For \(r>5a\) use \(x\gtrsim r^2\) and \(d_1\lesssim g a\). For \(r>5\) the same last argument with \(x\gtrsim r^2\) works since \(a\le 2^{1/3}\).

Now use the derivative estimates in T4. The slice area is at most \(2\pi x\), and \(0<y\le Cj\). In supremum for the first difference of the response the bound at \(r\le5\) is
\[
 C\int_0^{Cj}\left[\lambda+\frac{g}{j}(1+|\log(ry)|)\right]dy\le C_zg .
\]
In \(L^1(ds)\) one has an extra factor \(x\) under this integral and the result is at most \(C_zg r\). In \(L^1\) for the first-variation remainder the integral has this extra \(x\) and a square on the second summand, giving \(C_z(\lambda+g^2)r\). Indeed \(r j\ge g^2\) and the integrals of the first two powers of the absolute logarithm after rescaling \(y\) by \(j\) are finite. The intermediate gaps in Taylor's formula are at least \(x/2\), which is sufficient even where (W13) is large. For \(r>5\) the estimates are those of T4. Hence the log error estimates there remain valid. To bound the pressure cost of omitting the first variation below \(g\) by \(O_z(g^4)\), use (P) of the notes and the large transfer bound there, which give
\[
 \int_0^\infty |P_i(r/a,u/a)|\,du
       \lesssim a(1+\log_+(a/r)),\qquad i={\rm se},{\rm v}.
\]
Use also \(L_* /(1+\kappa L_*/r^2)\le r^2/\kappa\). The exact normalization (V28) therefore proves the second line of (V27) uniformly.

### W4.2 Thermal and floor changes in the crossed trace

Apply (T19), with \(u\) common. The part \(g\le r<g^b\) of the mixed trace again allows replacing \(u\) by \(vW\) at cost \(O_z(g^{2+2b})\) by W3.1. The mesh in frequency can be removed as in T5, costing \(O_z(g^2\vartheta)\) by (W9) and the resulting supremum estimate for \(V_1\), using the improved bounds at \(r>5\). In detail the logarithmic derivative bounds away from zero in T5 apply without change, including to the common \(W\) since the response is a sum of positive terms. Absolute tails can be cut at any sufficiently large polynomial frequency, since \(B_p\) is bounded by the absolute occupation difference divided by \(|s|\), with both \(L^1(dp)\) and convolution bounds on the numerator.

Let \(B_p^0\) use \(n\) and \(x'\) (on the negative lune reverse the sign of the gap). For \(|s|\ge\vartheta\), we have
\[
 \int_p |B_p-B_p^0|\le C D A /|s|,
 \quad
 \sup_i \int_j v_{i-j}(|B_j|+|B_j^0|)
   \le C_z g/\widetilde A,\qquad
 \widetilde A=\max(a,\sqrt\vartheta).
 \tag{W14}
\]
The first estimate follows from the occupation change and the volume of the shell supporting (W7), using \(1/|s|\) for both inverses. For the second, (W9) suffices for \(B_j\), since \(\widetilde A\lesssim A\). On the signed support for the sea the gap controls \(\delta_j\). Thus one can use \(C/(\vartheta+\delta_j)\), and the proof of (W8)–(W9) works with floor \(\vartheta\) and \(\widetilde A\) in place of \(D,A\). At \(r>5\) use the improved \(C g/r^2\). Below \(\vartheta\), for \(0<|s|<\vartheta\), use instead \(\max(a,\sqrt{|s|})\) in this argument for the sea, in the continuum, with a logarithmic factor \(C(1+|\log |s||)^2\) from the shells. Since \(\int_p |B_p^0|\lesssim\min(a,r^{-2})\) by the static integral, the absolute product in \(V_1^0\) costs at most \(C g (1+|\log |s||)^2\min(1,r^{-2})\).

This proves that changing the two \(B\)'s in either integral of (T19) costs at most
\[
 C_z g^2(\vartheta+D A/\widetilde A)
 \le C_z g^{3.05}.
 \tag{W15}
\]
Indeed \(D A=\vartheta\sqrt A\). At \(a\ge g^{.6}\) the ratio \(\sqrt A/\widetilde A\) is at most \(g^{-.3}\), and at smaller \(a\) it is at most \(g^{.3-.75}\). The frequency integration above \(\vartheta\) uses (W14) up to a polynomial cutoff. The tails are treated as for the thermal expression. For changing the common \(W\), the pointwise error is bounded by \(\min(1,C v_q\vartheta/|s|)\) by the first estimate of (W14) applied to each species. Above \(\vartheta\) integrate this against \(v_q\) times the \(V_1\) bound, using \(\int_{r\ge g} v_q^2\,d^3q=O(g)\). Below \(\vartheta\) use the absolute log bound just obtained. This costs \(O_z(g^2\vartheta)\).

### W4.3 Dispersion and multiplier corrections in the crossed trace

For the trace with both interactions \(v\), perform the zero-temperature frequency integral as in T5. In the rescaled unit sphere variables it has weight \(a^3\) after removal of \(g^2\) and constant normalizations. The error on replacing the denominator by free gaps is bounded relative to the free integrand by
\[
 C\big(\lambda+(g/a)(1+|\log \tilde x|+|\log\tilde y|)\big),
\]
where \(\tilde x,\tilde y\) are now the **two free gaps in the rescaled variables**. This is (T7) at unit radius with Fock coupling \(g/a\), using \(x'\ge x/2\). The logarithms integrate against the exchange kernel with a uniform bound by (S) and the argument of T5. Thus the cost before restoring \(g^2\) is \(O(a^3\lambda+a^2g)=O(g)\). The small-transfer and Gaussian errors similarly cost at most \(C a^3\min(1,(g/a)^2)+C a^5/B^2\) by (E) and symmetry. The \(m\)-regularization of L2 is exponentially accurate on the retained region. This proves the exchange term of (V27) with an \(O(g^3)\) error.

For the mixed trace, change the dispersion in \(W\) using the **absolute** bound \(C_zg v_q\) for the change by W4.1. Indeed the response change is \(O_z(g)\) in supremum. This costs \(O_z(g^4)\) since \(\int_q v_q^2\int_s|V_1^0|\lesssim C_z g^3\) using the \(O_z(g r)\) bound up to 1 and the large transfer bound. The estimate (T10) in this use holds also for the absolute sea product, by its proof in continuum frequency. More precisely at \(g\le r\le5\) the absolute product integrated in frequency is at most
\[
 C_z g r a .\tag{W16}
\]
Here use \(\int_p |B_p^0(q,0)|\le Ca\), and in the other argument the ordinary-width \(r\) shell on the signed support for \(r\le1\), or the two bounded balls otherwise. The estimate holds for both the free dispersion and \(x'\).

To change \(B_p^0\) itself, first omit \(|s|<\vartheta\) in both integrals at the cost already proved. By (W13) the pointwise change on the rest is at most \(C_z(g/j)\) times the absolute value with the free dispersion, \(j=\max(a,r)\) at \(r\le5\). For \(x<\vartheta\) use \(x(1+|\log x|)/\vartheta\le C z\). In all cases \(|B_p^0|\) is at most twice the absolute free value. Consequently the error in the product integral (W16) is at most \(C_z g^2 r\) since \(a\le j\). This costs \(O_z(g^4)\) against \(v W_0\), using \(W_0\lesssim \min(1,g/r^2)\). Above 5 the relative changes are \(O(g+\lambda)\) and the tail estimates of T5 suffice.

The inner multiplier correction has integrated norm \(O(g^2+g/B^2)\) on either occupied support, giving the bound of T5 by its square argument. The outer Gaussian correction uses (W16) and the \(r^{-2}\) frequency-integral bound for \(V_1\) at large \(r\), exactly as there. The omitted part below \(r=g\) obeys the estimate at the end of W4.1. This proves the uniform mixed comparison, with \(V_{1,a}=-g P_{\rm v}(r/a,u/a)/(2\pi^3)\) and the prefactor of V6.

Finally, for two changed interactions T5.1 works with the new lowest dyadic band \(D\). The all-high time argument only uses energies above a fixed positive constant. The remaining arguments there use the upper bounds \(C d\) on shell volume, \(C d^2/r\) on a two-shell intersection and the bounded slope of the **free** signed kinetic energy on the bounded spatial set, all uniform by W2. The bound for the frequency sum of three independent frequencies still holds since \(D\ge\vartheta\). Thus this term is \(O(g^3)\) without any logarithmic loss. We have proved the uniform version of (V27).


## W5. The Taylor bounds at the Gaussian in (V16)

Use the same Wick and mark conventions of D1, with (W10) in place of (T12). We detail the changes to the scale estimates to make sure that constants in the graph bounds are uniform. Each graph argument concerns one spin, including the pair of circles in a squared norm by V4.

### W5.1 A second range of lower thresholds

Take the lowest band to have size \(D\), keeping 1 for the division into low and high scales. One may insert \(D,A^2,1\) as extra endpoints in dyadic partitions. Products of scale ratios across thresholds telescope as in D2, with the shortened intervals at the endpoints costing bounded factors. In the estimate of D2 a low **base** now has spatial volume at most \(C d j_d\). A low nonbase pivot with transfer radius \(l\) has bound
\[
 C_M(g/l^2)\min(l^3,d l^2/j_d,d j_d)
   \le C_M g\,m_d\min(1,l/m_d).
 \tag{W17}
\]
The sum of the left side over \(l\) is at most \(C_M g m_d(1+|\log d|)\), splitting at \(m_d,j_d\). Here \(d\le m_d\le\sqrt d\le j_d\le1\). In particular the logarithm does not depend on a smaller radius at fixed \(d\). For high pivots continue to put \(m_d=\sqrt d\). All rank and assignment arguments of D2 are unchanged.

Thus (D5) has \(d^2 j_d\) at selected low bases and \(d^2/j_d\) at the other selected low edges in place of \(d^2\). Fix a nonempty lower set of \(s\) edges determined by a scale threshold, containing \(B_0\) bases. Let \(c\) be the number of connected components left when these edges are deleted, \(r=s+1-c\) the rank of these edges by (D4). The exponents at the threshold, including all original denominators but before extra marks or gains, are
\[
 2r-s\quad(D\le t<A^2),\qquad
 L=\tfrac32 r-s+B_0=\tfrac12 s+\tfrac32(1-c)+B_0
                       \quad(A^2\le t\le1).
 \tag{W18}
\]
Indeed \(j_d\) has power zero in the first range and \(1/2\) in the second. A loss of \(h\ge0\) in the second exponent costs at most \(A^{-2h}\) in the answer, up to logarithms. High exponents are those of (D6).

Use the cut inequality \(s\ge2c-\delta\) when \(c\ge2\), with the \(\delta\)'s of D2.1. We list the consequences for \(L\), using also \(c\le v'\), the number of vertices.
* On a primitive circle of \(m\ge2\) pairs, \(B_0=1,\ \delta=0,\ v'=m\), so \(L\ge\min(3/2,(5-m)/2)\). The first alternative uses \(c=1\).
* On an open irreducible interval of \(m\ge2\) pairs, \(B_0=0,\ \delta=1,\ v'=m\), so \(L\ge(2-m)/2\).
* At a fixed prescribed transfer with \(m\ge1\) internal pairs after the removals in D5, \(B_0=1,\ \delta=2,\ v'=m+2\), so \(L\ge(1-m)/2\).
* In D6 let \(n\ge4\) be the number of pairs. We have \(\delta=0,\ v'=n\). When \(c\ge2,\ B_0=2\) gives \(L\ge(7-n)/2\). If \(B_0=1\), the untouched circle connects at least four vertices, so \(c\le n-3\), yielding \(L\ge(8-n)/2\). When \(c=1\) simply use \(L=s/2+B_0\).

All cuts here have at least one base whenever a closed circle contributes any low edge, by the choice of the smallest scale. At thresholds below \(A^2\) use the original inequalities of D2.1.

### W5.2 Marks and unprescribed traces

In (D8) the bound becomes \(C_z g/A\) by (W8) and the time sum of \(|G|^2\). At \(|p|>4\) one still has \(C_z g\), since on the singular shells at \(|p+q|\le2\) the potential is bounded by \(C g\) and the remaining spatial tail is uniformly integrable against \(v_q/|p+q|^2\). We replace (D7) by
\[
 |S(P)|\le C_z g^{1.9},\qquad
 |S(P)|\le C_z(g^2/|p|+g^{2.4})\quad (|p|>4).
 \tag{W19}
\]
Indeed use D3's induction. The one-pair case costs \(C_z g^{5/2}/A\le C_z g^{1.9}\) with the improvement just stated for \(|p|>4\). The \(m\ge2\) interval without proper paired subintervals costs \(C_z g^m A^{-(m-2)}\) by (W18) and D3, at most \(C_z g^{2.4}\) for \(m\ge3\). For \(m=2\) with at least one bounded spatial momentum the cost \(C_z g^2\max(1,\sqrt{d_2})/d_3\) of D3 still holds by \(m_d\le1\) for \(d\le1\). When all three spatial momenta are high, the use of (D8) for a changed weight in D3 can be restricted to \(|p+q|>4\) in that estimate, giving the original \(C_z g\) by the tail bound alone, irrespective of the outside argument. The term with both weights \(v\) has the same high cancellation. These arguments apply with the inductive marks because (W19) gives \(|G S|\le C_z g^{.4}\), and (W10) holds.

Both bounds in (D9) are unchanged. For the first one on the high tail, the term with \(g^{2.4}P_0\) from (W19) has exponent \(2.4-.69>1.5\). The remaining powers and the spatial count for bounded momenta in that proof suffice. This proves all required properties of marks.

In D4 the scalar-only circles cost \(O(g^3)\) by (W10) including the integral without a log. A remaining pair with marks in both gaps costs \(C_z g^4/A\), using the changed (D8) and (D9). The nonprimitive circles cost \(C_z g^{3.8}(z+P_0)=o(g^3)\) by (W19). Primitive unmarked circles with \(m\ge4\) cost at most \(C_z g^m A^{-(m-5)_+}=o(g^3)\), using the all-high cancellation of T5.1 first as in D4. For \(m=3\) we need a constant without logs. Here the exponent in (W18) is at least one in **both** ranges. The last refinement of D2 therefore applies with (W17). In the full high time set there is the same additional saving of \(1/2\) by a spatially bounded row, chosen first for spatial selection when all the time-energy scales exceed one. This yields \(O(g^3)\). With a mark counted explicitly, one subtracts at most one from the lower exponents, giving \(C_z g^{m+3/2} A^{-(m-3)_+}\) for \(m\ge3\). For \(m=2\) both low exponents before that subtraction are at least one and the full high cost is as in D4, giving at most \(C_z(g^{7/2}+g^4 P_0)\). This proves the first line of (V16) with the stated fourth-order trace.

### W5.3 Designated fields and two circles

For fixed external transfer in D5 with \(m\ge1\) internal pairs remaining, the modified (D11) is
\[
 \sup_Q |H(Q)|\le C_z g^m A^{-(m-1)}\le C_z g.
\]
This is sufficient for every use of that estimate. For the special unmarked \(m=1\) term the proof using (T10) holds by W3.1 including the projected version, and the change term uses only a bounded spatial label, \(\int_t|G|\le C_z\), \(\int_{|p|\le4} (D+\delta_p)^{-1}\le C_z\), and the unchanged integral estimate for \(u\). For \(m=0\), the proof uses the same (D9) and the shell intersection of (W8). Thus the strict gains in these cases in V4 hold.

To implement V4's extra soft gain in the other unmarked terms, let \(n=m+1\ge3\) count the pairs after fusing. Retain at the soft transfer pivot the gain
\[
 \min(1,l/m_d)\le g^{b/2}\min(1,d_{\min})^{-1/2}
       \qquad (l\le g^b)
\]
by \(m_d\ge\min(1,d)\). This reduces the lower exponents by at most \(1/2\), so the bound including the weights is \(C_z g^{n+b/2} A^{-(n-4)_+}\) by W5.1, with all-high cancellation as in V4. This is \(o(g^3)\) even after any fixed power of the logarithm. Marked terms were already strictly better than order 3 in W5.2. For the hard squared cost use \(w_h^2\lesssim g^{1-2b}v\) and the new (D11), as in D5. These arguments give (D10) with the needed gain on the soft part.

In D6 order the scales \(d_1\le d_2\le\cdots\). The function \(m_d\) is increasing, so at least two independent crossing transfer pivots have \(m_d\ge m_{d_2}\). Using their gains as there, the cost of the dependent weight apart from its \(g\) is at most \(C/m_{d_2}^2\). At thresholds with \(s\ge2\) this costs two units of lower exponent below \(A^2\) and one unit above it. At thresholds with \(s=1\) it costs nothing. Thus the first low exponent remains nonnegative by D2.1. The second one is at least \(\min(1/2,(5-n)/2)\) by W5.1. The high analysis of D6 is unchanged, since \(m_d=\sqrt d\) there. We obtain
\[
 C_z g^n(1+P_0)A^{-(n-5)_+}\lesssim C_z g^{3.31}.
\]
This proves (V16), using the same half-sum, the frequency cancellation of the two fixed soft labels, and the diagonal bound (V9) as in V4.


## W6. Matrices at the hard and soft backgrounds

Use the cutoff proof V5 and its notation for the fields. In the following estimates \(A\) without indices or argument denotes **only** the number in (W6). Matrices will be written \(A(\xi),A(\eta),A(\psi)\) or with block indices. We verify the powers in P2–P7 needed by V5.

### W6.1 Bare and hard Gaussian blocks

In P2 use the lowest band \(D\), grouping the remaining low spatial labels into the top band 1 as there. Use the new low \(m_d\) from W2 and retain \(a_d=d\) for the energy size of a low band. The high sizes and weights are unchanged. The spatial support of a low band has volume at most \(C d j_d\), the integral of \(|G_d|\) costs \(C_z d j_d\), and the integral of the spatial multiplier on this support at any shift is at most \(C_z g m_d\), all by (W8). The top band uses a fixed ball. This gives (P5), (P7) for \(\xi\), (P10) for Wick products and the first bound of (P9) with \(d m_i\) sharpened to \(d j_d m_i\). In particular if \(d\le e\le1\) then
\[
 \|A(\xi)_{de}\|\le C_z\sqrt{g m_e/d},\qquad
 \|A(\xi)_{de}\|_2\le C_z\sqrt{{\cal V} g d e}
 \tag{W20}
\]
since \(d j_d m_e\le d e\). The same applies in reverse. For the other fields V5.1 still gives (V17), the high and low-high assertions there and (P8) for the soft field. The second Hilbert–Schmidt estimate of (P9) still follows by the upper bound \(C d\) for low spatial volume and the mass of the soft transfers, now from (V9) directly. Nothing changes in P2.2.

Here are the estimates for (P13), where we use \(C_z g^{.08}\) instead of \(C_z g^{.1}\) for the bound on \(D_y\). We give them first at unit size of \(y\), ignoring factors \(C_z\). To check the inequalities substitute \(A=g^x,\ 0\le x\le.6,\ D=g^{1.5-x/2}\).

* The diagonal \(Z\) costs \(\sqrt{g/A}\le g^{.2}\). Monotone two-edge products cost \(g/\sqrt{A D}\le g^{.1}\) by (W20), \(m_e/e\le1/A\), \(m_f\le1\). The term \(L C_l U\) costs \(g^2/(A D)\le g^{.2}\).
* In (P10) when all interior sizes are at least \(s=\min(d,f)\) for low endpoints, the endpoints times the maximal reciprocal in that formula give at most \(1/s\), since \(d m_d\) is increasing and \(m_{\max(d,f)}\le1\). Each interior ratio costs at most \(1/A\). Thus the two- and three-factor Wick products required in (P14) and its high corrections cost \(g/\sqrt{A D}\) and \(g^{3/2}/(A\sqrt D)\le g^{.3}\), respectively. In two factors with a high interior the bound is \(g/\sqrt s\) since the ratio is at most 1.
* Nonadjacent contractions in the cubic terms have multiplier at most \(C_z g/A\) by the revised (D8). Multiplying by the one-factor Gaussian estimate costs at most \(C_z g^{3/2}/(A\sqrt D)\). For adjacent contractions the error omitting bands at or below the external size \(e\) is at most \(C_z g/A\), by \(m_e/e\le1/A\). Its product with \(L\) or \(U\) has the same cubic bound. The product of a triangular block with the full diagonal costs at most \(C_z g^2/(D\sqrt A)\) by (W10), using the bare norm \(C_z\sqrt{g m_e/d}\) times \(C_z g^{3/2}/e\). The latter cost is \(C_zg^{1/2}\). The signs and surviving diagonal are exactly those of P3.

For P3.1, (P15) holds unchanged. In particular with low endpoint \(d\) and high \(Q\ge R\) the factor \(m_d\) cancels from (P10), leaving \(m_R m_Q/(d Q^2)\le1/d\) apart from \(g^2\). Equation (P16) uses only high bands and the bound on \(u\). Thus the length \(n\ge4\) paths there give the same bounds, since \(D\ge\vartheta\). An extra triangular factor on a bound having \(1/\sqrt{df}\) costs at most \(C_z\sqrt{g/A}\), with the new endpoint used in the denominator. For length three with one such factor the bound is therefore at most
\[
 C_z g^2\sqrt B/(D\sqrt A)=C_z g^{.16}
\]
by \(B=g^{-.68}\). A further factor improves this bound. For length two with both triangular factors the bound is \(C_z g^2/(D A)\) by the high-interior Wick estimate above and the mean estimate of (P16).

In (P17), for the reference row and column with high inverse, we use
\[
 \|(Y(y)-yA(\xi)_{lH})_{dH}\|
       \le C_z g^{.66-.001}/\sqrt{d A}.
 \tag{W21}
\]
At \(y=1\) omit \(-.001\) in the exponent. Indeed only the product \(L A(\xi)_{lH}\) needs the extra \(1/\sqrt A\), by (W20) and (P15). In restoring \(C_H\) by the difference of inverses as in P3.2 the leading-leading cost is unchanged. With one or two such remainders the costs before allowing for \(y\) are respectively
\[
 C_z g^{1.82}/(D\sqrt A)=C_z g^{.32},\qquad
 C_z g^{2.32}/(D A)\le C_z g^{.52}.
\]
Consequently the losses for \(|y|\le g^{-.0001}\) specified at the end of P3.2 are harmless with the new target exponent .08. Together with (W10) this proves invertibility on the entire disk, and both inverse blocks in (P18) still differ from identity by \(O_z(g^{.01})\).

### W6.2 Corrected blocks and one soft factor

Both (P19) and (P20) hold with the original gains. For \(L_{de}J_e\), the operator norm has a gain \(\sqrt{g/A}\) relative to \(1/\sqrt d\) by (W20), and the Hilbert–Schmidt gain is at least \(\sqrt g\) relative to \(\sqrt{{\cal V}d}\). The high part in operator norm retains its gain \(g^{.16}\) since \(g^{.66}/\sqrt A\le g^{.36}\). For (P20) the use of the triangular Hilbert–Schmidt estimate is unchanged by (W20), and \(\|A(\xi)_{dH}\|_2\le C_z \sqrt{{\cal V}g d B}\) by (P9). The column argument using (P6) is unchanged.

In V5.2 the estimates (V18)–(V20) hold since the upper spatial volume is at most \(C d\) and the time kernel proof for size \(d\) uses only \(d\ge\vartheta\), variation in time frequency and the denominator lower bound. For the operator norm of one triangular correction followed by a soft block we now have
\[
 \|A(\xi)_{de} A(\eta)_{ef}\|
    \le C_z\sqrt{g/A}\,\tau/\sqrt{\min(d,f)}\qquad (d<e).
 \tag{W22}
\]
Indeed the input variance bound of (V21) uses \(g m_d/e\) in place of \(g d/e\). The output variance uses \(g m_e\) in place of \(g e\) for the translated projection. Each loses at most a factor \(1/A\) in the variance, giving (W22) including the reversed version.

We check all other terms of (P21). For two triangular factors around a low soft edge, the bound is
\[
 C_z g\tau\sqrt{\frac{m_e m_j}{df\min(e,j)}}\le
 C_z\frac{g\tau}{\sqrt{A d f}}
 \le C_z g^{.1}\frac{\tau}{\sqrt{\min(d,f)}} .
\]
For at least one high factor, write the correction as in (W21), leading part \(A(\xi)_{dR}\) of cost \(C_z\sqrt{g m_R/d}\) and remainder \(C_z g^{.66}/\sqrt{A d}\). The soft edge from high to low must end at low size 1 and bounded high radius. Therefore one such high correction costs \(C_z\tau(\sqrt g+g^{.66}/\sqrt A)/\sqrt d\), with any other low triangular factor contributing at most \(C_z\sqrt{g/f}\) as it ends at 1. If there are two high corrections, use the \(C_z\tau/R\) bound for the soft edge between comparable high radii. With two leading terms this gives \(C_z g\tau/\sqrt{df}\). With one remainder and one leading term the bound is \(C_z g^{1.16}\tau/\sqrt{A d f}\) since \(\sqrt{m_R}/R\lesssim1\). With two remainders use \(C_z g^{1.32}\tau/(A\sqrt{df})\). Compared with \(\tau/\sqrt{\min(d,f)}\) the latter two have gains at least \(g^{.26}\) and \(g^{.12}\), respectively, by \(\max(d,f)\ge D\).

For a transformed low-high soft block \(C_d\) with bare value \(C_d^0\) as in (V22), the same estimates give
\[
 \|C_d-C_d^0\|\le C_z\frac{\tau}{\sqrt d}
                   \left(\sqrt g+\frac{g^{.66}}{\sqrt A}\right),
 \qquad
 \|C_d\|\le C_z g^{.505}.
 \tag{W23}
\]
Indeed the triangular correction uses size 1, and the leading high correction next to the soft high edge uses \(\sqrt{m_R}/R\) as above. The second bound follows using \(d\ge D\) *before* maximizing over \(A\). Its two exponents for the correction are \(.505+x/4\) and \(.665-x/4\).

These estimates prove the operator bound of (P21) with at least its stated \(g^{.06}\) gain for differences. The rank and top-band arguments there prove the Hilbert–Schmidt and fourth Schatten bounds with the same gains, since the rank at \(d<1\) is at most \(C{\cal V}d^2 j_d\le C{\cal V}d^2\) and (P20) was verified above.

### W6.3 Hard variation and the last trace estimate

The bare Hilbert–Schmidt bounds (P26)–(P27) need only the \(C d\) spatial volume, the \(Cde/r\) intersection in W2 and the original high bounds. In V5.3 the first line of (P28) uses (W23) in place of (V23), so the power is again \(.505-.345=.16\) when the high-high Hilbert–Schmidt loss occurs. For the second line the new exponent .08 on the remainder in (P13) is greater than .06. The diagonal bounds are (W10), and (P21), (V20) have the same powers. This gives (P28) by that proof. For (P29), in the part with \(T,T'\) the operator bound \(C_zg^{.16}/\sqrt d\) on a transformed low-high block with field \(\psi\) still holds. Its triangular term gains \(\sqrt{g/A}\) over this bound by (W20), and the high correction uses \(\|Y_{\xi,dH}\|\le C_zg^{.16}/\sqrt d\). The Hilbert–Schmidt bound uses (P19), and the terms with \(T_e-T\) use (W23). This proves (P29). The estimate for the square in (V24) uses only (V17) and the same intersection estimates. Thus the deduction of (P3) applies.

Finally the second bound in (V25) is valid with gain \(g^{.015}\) in place of \(g^{.155}\). In fact (W23) yields a factor \(g^{.36}\) relative to \(\tau/\sqrt d\) and (P26) loses \(g^{-.345}\). For \(C_d^0\) the proof using (V26) is unchanged. The first bound of (V25) follows with no loss. The new gain is strictly better than \(g^{.01}\) as required in the degree-two difference of V5.5. This is why the sum over high radii next to the soft edge in (W23) used \(\sqrt{m_R}/R\), keeping the leading term independent of \(B\).

The proof of (P32)–(P34) in V5.5 applies with these bounds. In the finite truncation P7.2, the choices of accuracies and of polynomial bounds prior to fixing the Taylor order \(M\) can all be made uniformly, since the sizes of all spaces, the inverses on the analytic disk after transformation, the entries of (W7) on the cutoff and the typical field estimates are polynomially bounded independently of the radii. The Gaussian moment estimates conditional on a fixed soft field are uniform on the specified support. This proves (P3)–(P4) for the half-sum, with (V13) instead of (P1) for the final upper estimate. By W5, (V14) and the square estimate of P1, (V15) follows with uniform \(O(g^3)\) error.
 
**Computer-assisted (certified).** [FlowMinority.lean](lean/FlowMinority.lean) uses the incidence rank and boundary hypotheses of D2.1 to check the bounds for (W18), with the additional four-connected-vertices hypothesis for the case of just one base in the pair of circles. This means that four specified vertices belong to a single component after deletion. The checks include the extra costs for a mark, a soft pivot and the dependent crossing weight. [MinorityBands.lean](lean/MinorityBands.lean) checks the exponent arithmetic in W6, using real exponents of \(g\) for the sizes of the low bands and the definitions in (W6). This includes the two Wick bounds, the double triangular and monotone bounds and the remaining hard and soft power comparisons. The analytic estimates supplying those powers and the proof for the Hamiltonian are written arguments. Run `bash submission/lean/flow.sh` for the [checks](audit/flow_lean.out).

## W7. Conclusion

Inserting W4's evaluation into (V12) with (V15) gives the pressure bound in (L3) with \(\rho_*g^2(R_*+X+I_*)\) for the correlation term. Remove the extra term of (W7) by the operator bound of W2. This incurs at most a further \(C g^3\) per scaled volume. The localization already checked in W2 and the passage to prescribed populations give the lower side of (W1). Together with W1.1–W1.2 and (S3) this proves (W1)–(W3).

**Numerical.** [uniform_spin.py](audit/uniform_spin.py) tests the floor, cap and Fock estimates, the costs for omitted populations and small transfers, the cut exponents of W5 on finite words, and the band powers used in W6. Its [output](audit/uniform_spin.out) is a check on the scalings only. The result here uses written bounds at all sufficiently small \(g\), with no cutoff on the ratio of positive spin densities.

