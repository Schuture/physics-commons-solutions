# Thermal sums and the terms to retain in the pressure

**Proved (written proof).** This part estimates the deterministic sums in the lower bound. Notation is as in L1–L4 of [LOWER.md](LOWER.md). In particular \(v_q\) here does not include the volume factor. An integral symbol with a momentum subscript includes the factor \(1/V\) and a frequency subscript includes \(1/\beta\). Write \(P=(p,t)\) for a fermion momentum and a half-odd-integer frequency, \(Q=(q,s)\) for a field momentum and an integer frequency, in units \(2\pi/\beta\). The frequencies are taken cyclically, with the representative of smallest absolute value. Write \(\vartheta=\beta^{-1}=g^{3/2}\). Let \(O_z(g^a)\) mean \(O(g^a z^C)\) with a fixed finite \(C\). In particular a strict gain in a power pays for any finite loss of this kind.

## T1. The bubble and the change of Gaussian

The exact functions used are
\[
 \chi(Q)=-2\int_P G(P)G(P+Q),\quad
 w(Q)=\frac{v_q}{1+v_q\chi(Q)},\quad
 W(Q)=\frac{v_q\chi(Q)}{1+v_q\chi(Q)}.
 \tag{T1}
\]
Both fermion labels are required to be present. The symmetries imply \(\chi\) is real and even in momentum and frequency separately. In the logarithm of (L15) the quadratic part in the field with no counterterm is \(-\langle\phi,\chi\phi\rangle/2\). This follows from the second-order term of the log determinant, or by writing out the two indices of the trace in Fourier space. Set
\[
 R(\phi)={\cal L}(\phi)+\langle\phi,\chi\phi\rangle/2.
\]
Whenever \(1+v\chi>0\), the pressure upper expression in (L15), before its negligible time error, is exactly
\[
 p_0-\tfrac12\int_Q\log(1+v_q\chi(Q))+
 {\cal V}^{-1}\log\mathbb E_{\gamma_w}e^{R(\phi)}.
 \tag{T2}
\]
Counting all Fourier labels gives the real dimension, because a pair of conjugate labels contributes two real coordinates. The law tilted by \(R\) relative to \(\gamma_w\) is exactly \(\nu\) of L4.

Here are details justifying this change and the frequency convention. Put \(a=1-\Delta E(p)\), \(a'=1-\Delta E(p+q)\), \(l=e^{is\Delta}\), and \(m(a)=a^{n_t}/(1+a^{n_t})\). All \(a\)'s are positive. Summing the partial fractions with \(e^{it\Delta}\) running over the roots of \(x^{n_t}+1\) gives
\[
 \int_t G(p,t)=-m(a)/a,\quad
 \int_t G(P)G(P+Q)=
 \frac{-(m(a)-m(a'))}{a[(l-1)a/\Delta+E(p+q)-E(p)]}
       +\frac{\Delta m(a')}{aa'} .
 \tag{T3}
\]
Indeed the product before summation is \(\Delta(G(P)-l G(P+Q))/(la-a')\). At coincident roots the expression means the continuous extension. In particular the contact in the second term of (T3) must not be dropped in the **linear** term of (T2). Its exact sum, including the first term, gives
\[
 -\tfrac12\int_Q v_q\chi(Q)
   =\int_{p,j} v_{p-j}\frac{m(a_p)m(a_j)}{a_p a_j}.
 \tag{T4}
\]
In all formulas place \(G=0\) outside the cutoff.

**Computer-assisted (certified).** The frequency identities in (T3)–(T4) for \(n=n_t\ge1\) are checked in [Matsubara.lean](lean/Matsubara.lean), including the diagonal value \(\Delta[m(a)-nm(a)(1-m(a))]/a^2\). Here is a direct positivity check for (T2). Writing \(S\) for the product sum in (T3), one has
\[
 \Re S\le \frac{\Delta}{aa'}\max(m(a),m(a')).
\]
Indeed \(aa'S/\Delta=m(a')+(m(a')-m(a))a'/(la-a')\). For \(a\le a'\) the real part of this last fraction is nonpositive, and for \(a\ge a'\) it is at least \(-1\), since \(\Re(la/(la-a'))=a(a-a'\Re l)/|la-a'|^2\ge0\). Use monotonicity of \(m\) and the diagonal value. See [BubbleUpper.lean](lean/BubbleUpper.lean), theorem `bubble_upper`. In particular \(\chi\ge-C\Delta\int_p m(a_p)\) when \(a_p\ge1/2\), with the sum bounded even by the polynomial volume of the cutoff. This already gives \(1+v_q\chi\ge1/2\) at sufficiently small time step.

Define \(N(p)=(1+e^{\beta E(p)})^{-1}\), \(D=E(p+q)-E(p)\) and
\[
 B_p(Q)=\frac{N(p)-N(p+q)}{D+is},
 \qquad \chi_c(Q)=2\int_p\frac{(N(p)-N(p+q))D}{D^2+s^2}.
 \tag{T5}
\]
At \(s=D=0\) take the negative derivative of the Fermi function. Then the second expression in (T3) including both terms is \(-B_p(Q)+O(\Delta\,{\rm poly}(1/g))\) uniformly, and \(\chi=\chi_c+O(\Delta\,{\rm poly}(1/g))\). For this estimate use \(|la-a'|^2=(a-a')^2+2aa'(1-\cos(s\Delta))\) and \(|(l-1)/\Delta-is|\le s^2\Delta/2\). Also \(m(1-\Delta x)\) and its first derivative differ from the thermal occupation and its derivative by \(O(\Delta\,{\rm poly}(1/g))\) throughout the retained energy interval, by the expansion of \(\Delta^{-1}\log(1-\Delta x)\) and bounded derivatives of the logistic function. These facts together with the mean-value theorem on the numerator give the uniform error. The integral of the square of the error over frequency is \(O(\Delta\,{\rm poly}(1/g))\). The same bound up to a logarithm holds for the error times any function bounded by \(C_g/(1+|s|)\) with \(C_g\) polynomial. It is in these products, or in a denominator with a separately integrable factor, that the replacement is used. Since \(\chi_c\ge0,\ v_q\le C/g\), this also proves \(0\le w\le2v\) on choosing the time step sufficiently small.

In formulas where all internal frequencies have been summed as in (T3), \(\int_s\) times the error bound above means the discrete sum up to \(\pi/\Delta\). Extending the comparison functions which decay at least quadratically in \(|s|\) to all Matsubara points costs \(O(\Delta\,{\rm poly}(1/g))\). In the estimates on \(G\) itself we can use
\[
 |G(p,t)|\lesssim(\vartheta+||p|^2-1|+|t|)^{-1},\qquad
 |G(p,t)-(E(p)+it)^{-1}|\lesssim\Delta.
 \tag{T6}
\]
The first follows by the same cosine inequality. For the lower bound on \(|E|\) used here, \(\sigma\) is radially increasing, as follows by integrating the overlaps of concentric and translated balls in the layer-cake representation of \(1/r^2\). Direct angular integration gives
\[
 \sigma(p)=-\frac{g}{\pi}\left[1+
       \frac{1-|p|^2}{2|p|}\log\left|\frac{1+|p|}{1-|p|}\right|\right].
 \tag{T7}
\]
Use continuous values at \(0,1\). In particular \(\sigma\) has modulus of continuity \(Cg\,d(1+|\log d|)\) for increments \(0<d<1/2\), also as a function of \(|p|^2/2\). This follows by differentiating away from radius one, using the convergent power series near radius zero, and integrating the logarithmic derivative bound across the singularity.

## T2. Estimates and quadratures

Here and below transfer estimates concern \(|q|=r\ge g\). Up to a negligible time error we have
\[
 \begin{array}{ll}
 0\le\chi_c(Q)\lesssim r^2/(r^2+s^2)& (r\le 5),\\
 0\le\chi_c(Q)\lesssim r^2/(r^4+s^2)& (r\ge 5).
 \end{array} \tag{T8}
\]
In using such estimates for the determinant one can retain an additive error smaller than any specified fixed power from a time discretization, or the error with frequency dependence in the proof below. In sums multiplied by \(v\) the range \(r>g^{-.69}\) can be omitted at any polynomial accuracy by Gaussian decay.

For verification first use spatial integrals. \(N\) is a mixture of characteristic functions of balls, by writing \(N(p)=\int_0^1{\bf1}_{N(p)>u}\,du\). The mixing weight outside radii \([1/2,2]\) has exponentially small moments of every fixed order by (T6) and monotonicity. For such a ball of radius \(a\), use the lune and its reflection. With \(y=p_\parallel+r/2\) on the positive lune, the free gap is \(r y\) and the area is bounded by \(2\pi r y\), since the two transverse squared radii differ by \(2ry\). The static integral is bounded by \(C\int_0^{a+r/2}dy\) since \(D\ge(1-\lambda)r y\). For \(r>4a\) the stronger bound is \(Ca^3/r^2\) by the volume and gap. At \(r\ge5,\ a\le2\) the same bound holds with another constant. The first moment in gap for \(r\le5\) is at most \(C r^2\) for \(a\) in the indicated interval. Indeed integrate the slice estimate times \(C r y(1+g|\log(r y)|)\) for \(r y\) small by (T7), and \(C r y\) for larger gaps. The bound \(g|\log r|\le g z\) suffices. For \(r\ge5\) use the volume and \(D\lesssim r^2\). All bounds on exceptional radii have at most polynomial growth in \(a,r\). Using the smaller of the static integral and the first moment divided by \(s^2\) proves (T8). Truncating the positive integrand to the allowed labels cannot increase it.

We give details on the precision needed in passing between spatial sums and integrals. The elementary shell and ball estimates of U2 apply to all thicknesses \(\ge\vartheta/10\) and transfer radii \(\ge g/10\) on the mesh (L1). For example, in a bounded region, the normalized volume of a shell of energy width \(d\) intersected with a ball of radius \(l\) is at most
\[
 C\min(l^3,d l^2,d) \quad(\vartheta\le d\le1,\ h\le l\le10).
 \tag{T9}
\]
Thicken each set by \(2h\) and slice into spheres. The area of a cap of a sphere in a ball of radius \(l\) is at most \(C l^2\), by the cap formula, and the shells about the Fermi sphere have thickness \(O(d)\). For the broadest bands containing the origin just use the ball volume. Thus the integral of \(v_{p-j}\) over a shell of this kind in \(j\) is at most \(Cgz d\), by dyadic radii. These estimates also hold with fixed linear rescalings and translated grids, with constants allowed to depend on the rescaling.

For the few scalar continuum replacements in T2–T5 below we can work on \(|p|,|q|\le C g^{-.69}\). In expressions with \(N\) or its differences, the occupied argument outside a ball of radius 2 is exponentially suppressed. For larger transfers in estimates of the covariance use the trivial polynomial bound and the Gaussian decay of \(v\). At a shifted cube center the error in \(E\) is \(O(z h g^{-1})\) on the smaller region by (T7). For \(s=0\) use the representation of the divided difference in (T5) as the integral of a derivative along a segment. For \(s\ne0\) use \(|s|\ge2\pi\vartheta\). In both cases the size of \(B_p\) is bounded by \(C g^{-3}/(1+|s|)\) and its change on a cube, including a change of \(q\) by one cube, by \(C h g^{-7}/(1+|s|)\). For the real part defining \(\chi_c\) one can use an extra inverse power at infinity at a further cost \(C g^{-4}\), from its numerator \(D\). Multipliers \(v\) away from their indicator boundary have size \(C/g\) and Lipschitz constant \(C/g^2\). Use the spherical strips of U9.1 at membership boundaries including \(|p-j|=g\), of measure \(O(hg^{-2})\) in one variable. The associated continuum domains have volume \(O(g^{-3})\) per momentum argument. Thus in (T8) the continuum replacement costs at most \(C h g^{-16}/(1+s^2)\), negligible compared with the displayed bounds up to \(r=g^{-.69}\). In products of two bubbles and the outer multipliers, including \(v/(1+v\chi_c)\), the same comparisons give an integrated allowance \(O(h g^{-60})\). This follows by adding one term per changed factor and using \(1+v\chi_c\ge1\) in the difference of the fractions. For (T2) after linear subtraction use \(|(\log(1+x)-x)'|\le x\) for \(x\ge0\). No cube approximation at a zero-temperature pole is required.

The following second estimate for the bubble kernel will be useful. Let
\[
 V_1(Q)=\int_{p,j} v_{p-j} B_p(Q)B_j(Q).
\]
Then in the continuum
\[
 \begin{split}
 \sup_s |V_1(q,s)|&\lesssim g z^2 \min(1,r^{-2}),\\
 \int_{\mathbb R}|V_1(q,s)|\,ds &\lesssim
 \begin{cases}g z^C r,& g\le r\le1,\\
              g z^C\min(1,r^{-2}),&r>1 .
 \end{cases}
 \end{split} \tag{T10}
\]
The bounds on the frequency integral hold for the normalized discrete sum as well. To see the supremum bound, put \(\delta_p=||p|^2-1|/2\). Then
\[
 |B_p|\lesssim (\vartheta+\delta_p)^{-1}
\]
and the same holds with \(p+q\) instead of \(p\). Indeed if the gap exceeds half the energy distance of the first argument, use the gap and the thermal Lipschitz bound. Otherwise both energies have the same sign and the derivative on their interval is exponentially small in the distance divided by temperature. On bounded momenta apply (T9) on dyadic bands to see \(\int_j v_{p-j}|B_j|\lesssim g z^2\). The tail \(|j|>4\) is bounded by integrating \(C g |p-j|^{-2}|j|^{-2}\) there, uniformly in \(p\) by splitting at \(|p-j|=|j|/2\). The other \(B_p\) integrates in \(p\) to at most the static bound in (T8).

For the frequency integral truncate \(N\) to a mixture of sharp balls of radii within \(C_0 z^2\vartheta\) of one, allowing negligible errors as described next. On a contributing pair, the unshifted argument lies within distance \(r+C_0 z^2\vartheta\) of the unit sphere when \(r\le1\). For arbitrary \(r\) the support is contained in two balls of bounded radius. If \(a_p=N(p)-N(p+q)\), then
\[
 \int_s |B_p(Q)|^2\lesssim |a_p|^2/|D|
             +\vartheta |B_p(q,0)|^2\lesssim |B_p(q,0)|
\]
by monotonicity in \(|s|\) and the derivative bound. The same estimate holds in the continuum. Bound \(|B_p B_j|\le(|B_p|^2+|B_j|^2)/2\) on the support and use (T9) in the other argument and (T8) in the first one. For precision one may use the full occupation throughout and restrict to these supports only for this estimate. Outside them both occupations are within \(O(e^{-c z^2})\) of the same zero-temperature value, with an exponentially small divided difference by the mean-value theorem. The exponentially small region times any polynomial cutoff volume is negligible, and spatial tails are handled by the further Gaussian decay of the thermal occupation. This proves (T10).



## T3. Adjacent contractions

In what follows put \(b=51/100,\ H=\sqrt g\), and split the Gaussian reference into independent spatial transfers \(r\ge g^b\) and \(r<g^b\) at every frequency. Write
\[
 w_h(Q)={\bf1}_{r\ge g^b}w(Q),\qquad u(Q)=v_q-w_h(Q),
 \quad d(P)=c(p)+\int_Q w_h(Q)G(P+Q).
 \tag{T11}
\]
Here \(u\) is unrelated to the short-range \(u\) of L2. For \(|p|\le 2g^{-.69}\) and also with a projection of fermion lines at \(g^{-.69}\) in place of the full projection, we need
\[
 \begin{split}
 &\sup_P |d(P)|\lesssim g^{3/2},\quad
       \sup_P |d(P)G(P)|=O_z(g^{1/100}),\\
 &\int_P|d(P) G(P)|^2\lesssim g^3 .
 \end{split} \tag{T12}
\]
The integral here is only over the stated spatial range. Additional bounds used below are
\[
 |d(P)|\lesssim g^{1+b}+g^2 z^C\quad (|p|\le4)
 \quad\text{apart from the term }U(P)\text{ in (T14)},\qquad
 |d(P)|\lesssim g/B^2+g^2 z^C/|p|^2\quad (|p|>4).
\]
All assertions use the same projection on both sides of a line.

Here is a proof. First sum the part with \(v_q\) over frequency by (T3). The discrepancy \(c(p)-\int_j v_{j-p}N(j)\) is bounded by \(C(g^2+g/B^2+g\vartheta z^C)\) for \(|p|\le4\). This follows by (T9), replacing \(N\) by \(n\) within a layer of thickness \(C\vartheta z^2\), then removing the missing ball \(r<g\) at cost \(O(g^2)\) and the Gaussian factor at cost \(O(g/B^2)\) by \(1-e^{-x}\le x\). The term with \(m\) is negligible because \(r\ge g\). For \(|p|>4\) the first cost is negligible and the occupation difference costs \(C g\vartheta z^2/|p|^2\). All replacements are within the cubical errors above. The part of \(u\) at \(r<g^b\) has frequency-independent multiplier \(v_q\). Its sum against \(G\) costs \(O(g^{1+b})\) by (T3), with exponential decay when \(|p|>4\).

For the other transfers we have the bounds
\[
 \begin{array}{ll}
 |v_q-w(Q)|\lesssim g^2/[r^2(g+r^2+s^2)]& (g\le r\le5),\\
 |v_q-w(Q)|\lesssim g^2/[r^2(r^4+s^2)]&(r>5)
 \end{array} \tag{T13}
\]
up to the pointwise \(O(\Delta\,{\rm poly}(1/g))\) error, by (T8) and \(0\le x/(1+x)\le\min(1,x)\). We may use the continuum spatial radial version \(\chi_c\) here, even in the convolution with \(G\). The errors are as in T2 times at most a polynomial since \(\int_t|G|\lesssim z\). This last bound follows by summing (T6) to the polynomial cutoff. Thus the part with \(r>1\) costs \(O_z(g^2)\) in \(d\), simply by taking the supremum in \(s\) of the right side of (T13). For \(|p|>4\) use \(r<|p|/2\) and \(r\ge |p|/2\) separately. On the first use \(|G|\lesssim |p|^{-2}\) and \(\int_Q |v_q-w(Q)|=O_z(g^2)\) for the majorants of (T13), by first integrating in frequency. On the second, the integrated supremum in \(s\) of the large-\(r\) majorant is \(O(g^2/|p|^3)\). This also proves the stated high spatial bound for \(d\), allowing the omitted thermal terms.

It remains to bound
\[
 U(P)=\int_{g^b\le r\le1}\int_s
      (v_q-w(Q)) G(P+Q),\qquad |p|\le4 .
 \tag{T14}
\]
Replacing the spatial sum by an integral is justified as in T2, using also \(|G|\le C/\vartheta\) and the resolvent difference identity. The multiplier can be taken radial in \(q\) and even in \(s\), with (T13). For \(|p|\) outside \([1/2,2]\) the range \(r\le1/4\) has the other fermion energy bounded away from zero, so the answer is \(O_z(g^2)\). For the remaining \(|p|\) put \(D_*=\max(\vartheta,\delta_p,|t|)\). We claim
\[
 |U(P)|\lesssim g^{3/2}\min\{(D_*/H)^{1/2},(H/D_*)^{1/2}\}
                     +O_z(g^{7/4}). \tag{T15}
\]

For details, use a dyadic shell \(r\asymp l\) with \(l\le 2\), and set \(L_l=\max(l,H)\). The supremum bound of the multiplier times the shell volume is \(C M_l=C g^2 l/(g+l^2)\), and its frequency decay relative to this bound is \(L_l^2/(L_l^2+s^2)\) up to constants. In angular averages the signed kinetic energy \((|p+q|^2-1)/2\) is affine in the polar cosine with slope \(|p|r\asymp l\). For \(D_*\le H\), replace the frequency resolvent by \(1/(E+i(t+s))\) on the central frequency interval \(|s|<\pi/(2\Delta)\), using (T6). The remaining frequencies are negligible by (T13). Average simultaneously over \((q,s)\) and \((-q,-s)\). The sum of the two complex denominators before inversion is bounded by
\(C(D_*+l^2+g z l)\).
Indeed the opposite linear increments cancel and (T7) bounds the Fock increments. For any two complex denominators \(v_1,v_2\) we have
\[
 |1/v_1+1/v_2|\lesssim
 |v_1+v_2|^{1/2}(|v_1|^{-3/2}+|v_2|^{-3/2})
\]
by taking the geometric mean of the two elementary bounds. For either sign the angular average of the normalized sum in \(s\) of the power \(-3/2\) is at most \(C l^{-1/2}\). To check it, integrate the frequency first at distances on the half-odd lattice to get \(C(\vartheta+\delta_{p\pm q})^{-1/2}\), and use the angular slope. Thus the shell costs
\(C M_l[(D_*/l)^{1/2}+\sqrt l+\sqrt{g z}]\).
Summation to either side of \(H\) proves (T15) in this case.

For \(D_*\ge H\), the average over angles of the frequency sum of \(|G(P+Q)|\) with the relative decay just given is bounded by \(C(1+\log_+(L_l/l))\). Indeed the sum is largest for the two peaks aligned up to a half lattice spacing, by writing nonnegative decreasing even functions as sums of their nested interval indicators and intersecting the intervals on the time circle. The aligned sum is at most \(C(1+\log_+(L_l/(\delta_{p+q}+\vartheta)))\), whose angular average has the claimed bound. If \(L_l\le c_0 D_*\) with small absolute \(c_0\), there is an improved bound \(C L_l/D_*\) when the energy distance dominates, from \(\delta_{p+q}\gtrsim D_*\). When time dominates, restrict first to \(|s|\le D_*/2\), where the time distance to the pole is at least \(D_*/2\) even on the circle. The rest costs at most
\(C (L_l/D_*)^2(1+\log_+(D_*/l))\)
by applying the preceding interval estimate with width \(D_*\). Multiply by \(M_l\) and sum. For \(l\le H\), \(M_l\le Cg l\) and the log of \(H/l\) is summable with this factor. For \(l>H\), \(M_l\le Cg^2/l\) and summation costs at most \(C g^2(1+\log(D_*/H))/D_*\), increasing the constant on the comparable shells. This is within (T15). These bounds use no continuum replacement in frequency at the small gap.

The first line of (T12) follows by dividing (T15) by \(D_*\) when estimating the product. On each dyadic \(D_*\le1\) the measure is \(O(D_*^2)\), which cancels \(|G|^2\) in the second line. The squared minimum in (T15) sums geometrically. The term \(g^{1+b}\) costs \(O(g^{2+2b}z)\). Higher frequencies are integrable against \(|G|^2\). For the high spatial tail use \(\int_t |G|^2\lesssim |p|^{-2}\) and the high spatial bound for \(d\) up to \(2g^{-.69}\). This proves (T12).



## T4. The free determinant, first contraction and ring

The linear counterterm in the log is \(2\operatorname{Tr} Gc\). The free pressure is \(p_0=2\vartheta\int_p\log(1+e^{-E/\vartheta})+O(g^{10})\). Here and in this section estimates per volume include the inverse time length for traces. At the sea it differs from \(-2\int_p n_p E\) by \(O(\vartheta^2)+O(g^{10})\), by integrating \(C\vartheta e^{-c\delta_p/\vartheta}\) in shells. It follows from (T3)–(T4) that
\[
 p_0+\frac2{\cal V}\operatorname{Tr}Gc-\tfrac12\int_Q v_q\chi(Q)
 =-\langle{\cal H}\rangle_F/V+O(g^3).
 \tag{T16}
\]
Indeed replacing \(N\) by \(n\) in the two correction terms has linear cost bounded by
\(2\int_p |N-n||c(p)-\int_j v_{p-j}n_j|\),
which is \(O(g^2\vartheta)\) by T3. The quadratic cost is \(O_z(g\vartheta^2)\) by the shell bound (T9). At the sea the exchange part of \(\langle W_v\rangle_F/V\) is \(-\int_{p,j}n_p v_{p-j}n_j\) and \(v_0=0\).

For the rest of the log in (T2) one has
\[
 \tfrac12\int_Q[\log(1+v_q\chi)-v_q\chi]
 =\rho_*g^2(e_{\rm ring}+\mathcal I_g(P_{\rm se}))+O(g^3).
 \tag{T17}
\]
Here are details of the error including the change in dispersion. We may take spatial integrals and (T5) by T1–T2. As a function of \(|s|\), the absolute integrand is nonincreasing since all the summands of (T5) are nonnegative and nonincreasing. Hence the frequency quadrature error is bounded by \(C\vartheta\int_q v_q\min(1,v_q)\), using the bound at \(s=0\). The latter integral is \(O(g^{3/2})\) by integration on the two sides of \(\sqrt g\). This costs \(O(g^3)\). Replacing \(N\) by \(n\) with the same dispersion changes \(\chi_c\) in \(L^1(ds)\) by at most \(C\int_p|N-n|\lesssim\vartheta\), since the absolute frequency integral for each gap is bounded. The derivative of the subtracted log with respect to the bubble is bounded by \(C v_q\min(1,v_q)\), since the static bounds hold also at zero temperature. This is again sufficient. We now use \(ds/(2\pi)\) on the entire real line.

Removing the multiplier cutoff above \(g\) and restoring the region below \(g\) costs \(O(g^3)\). Below \(g\) use the linear bound and the \(O(r)\) volume of the lune. Above \(g\), the absolute multiplier difference is at most \(C g/B^2\) plus an exponentially small term. Use \(\int ds\,\chi_c\lesssim\min(r,1)\) from lune volume and \(\sup_s\chi_c\lesssim\min(1,r^{-2})\) to estimate the change by
\[
 C(g/B^2)\int_0^\infty r^2\min(r,1)\min(1,g/r^2,g/r^4)\,dr
 =O(g^2/B^2).
\]
For the first-order expansion it suffices to work at \(r\ge g\).

Let \(D_0=(|p+q|^2-|p|^2)/2\) on the positive lune and \(d_1=\sigma(p+q)-\sigma(p)\ge0\). Then \(D=(1-\lambda)D_0+d_1\). On \(r\le5\), \(d_1/D_0\lesssim g(1+|\log D_0|)\) by (T7). For \(r>5\) it is \(O(g/r^2)\). Expand \(D/(D^2+s^2)\) around \(D_0\) to first order in \(d_1\), accounting for \(-\lambda D_0\) as an error. Derivatives of order \(j=0,1,2\) of the rational function have frequency \(L^1\) norm at most \(C_j D^{-j}\) and supremum at most \(C_j D^{-1-j}\). Throughout this expansion \(D\ge D_0/2\). The change \(\Delta\chi\) for \(g\le r\le5\) is \(O_z(g)\) in supremum and \(O_z(gr)\) in frequency \(L^1\), by integrating the slice \(2\pi r y\), \(D_0=r y\). The remainder after the first variation is \(O((\lambda+g^2 z^2)r)\) in that \(L^1\) estimate. For \(r>5\) use \(O(\lambda+g/r^2)\) in \(L^1\) with an additional \(O(r^{-2})\) factor in supremum, and \(O(\lambda+g^2/r^4)\) in \(L^1\) for the remainder. Multiplying the remainder by \(C v\min(1,v)\), \(v=4\pi g/r^2\), integrating in \(q\), costs \(O_z(g^2(\lambda+g^2))=o(g^3)\). The second derivative in the bubble is bounded by \(v^2\), so the log Taylor error is at most \(C\int_q v^2\|\Delta\chi\|_\infty\|\Delta\chi\|_1=O_z(g^4)\).

The signed first variation of \(\chi\) is \(-gP_{\rm se}(r,s/r)/\pi^3\), by (F) of the notes (the susceptibility here is the negative of the polarization). The derivative of the subtracted log is \(-v W_0\), with \(W_0\) the zero-temperature, free-dispersion screening factor. Thus the linear correction is
\(\frac12\int_q\int v W_0(g/\pi^3)P_{\rm se}\,ds/(2\pi)\).
By the prefactor calculation in U9.3 this is precisely \(\rho_*g^2\mathcal I_g(P_{\rm se})\). The omitted part below \(r=g\) of this correction costs \(O_z(g^4)\) by (P) and \(L/(1+\kappa L/r^2)\le r^2/\kappa\). The zeroth-order integral is the ring by U9.2, proving (T17).

## T5. The crossed trace

For two even multipliers let
\[
 {\cal L}_4(x,y)=\int_{P,Q,K}
   x(Q)y(K)\,G(P)G(P+Q)G(P+K)G(P+Q+K).
\]
This trace is symmetric in \(x,y\). We prove
\[
 \frac12{\cal L}_4(w_h,w_h)
       =\rho_* g^2(X+\mathcal I_g(P_{\rm v}))+O(g^3).
 \tag{T18}
\]
In this formula either the full projection or the smaller spatial cutoff \(g^{-.69}\) suffices. We give details because a bound using only \(\max |u|\) for the removed part of the interaction is inadequate.

First,
\[
 {\cal L}_4(v,v)=\int_Q v_q V_1(Q)+O(g^{10}),\qquad
 {\cal L}_4(v,u)=\int_Q u(Q) V_1(Q)+O(g^{10}).
 \tag{T19}
\]
One may decrease the negligible time tolerance in all uses. For these identities perform the free frequency sum on the two lines differing by \(Q\) and independently on the other two. This gives (T3) twice, with the possible transfer sign reversed in one spatial variable only, since \(v\) is even. Thus the two factors have the same frequency orientation. T1 justifies the replacements. Take spatial integrals as in T2. In the second identity the portion \(g\le r<g^b\) costs \(O_z(g^{2+2b})\) by (T10). We can therefore use \(u=v W\) throughout in this term.

We spell out why we can use zero-temperature free denominators in these integrals. Write \(B_p^0\) for the kernel with sea occupations and with the actual dispersion \(E\). The following estimates bound absolute values even when taking the real part would improve the high-frequency behavior. For either occupation,
\[
 \sup_i\int_j v_{i-j}|B_j|\ \lesssim\
 \begin{cases}
 g z^2,& r\le5,\\
 C g/r^2,& r>5
 \end{cases}
 \quad\text{if } |s|\ge\vartheta/2 ,
 \tag{T20}
\]
and the same estimates hold at all \(s\) for thermal occupations. Indeed for bounded momenta use the proof of (T10), replacing \(\vartheta\) in the sea estimate by \(|s|\) for small \(|s|>0\). For \(r>5\) the two occupied balls have gaps of order \(r^2\), with exponentially small thermal tails outside radius 2. Use \(\sup_i\int_{|j-a|\le2} v_{i-j}\lesssim g\) for each center. In the zero-temperature estimate one can use \(C g(1+|\log |s||)^2\) below \(\vartheta\) by the same shell argument. Also \(\int_p |B_p|\le C\min(1,r^{-2})\).

To remove the frequency mesh at thermal occupations, use \(|\partial_s B_p|\le |B_p|/|s|\) for \(s\ne0\), and the same inequality with factor 2 for \(\chi_c\) and \(W\), by positivity in (T5). On \(|s|\le C\vartheta\) use (T20) directly. On larger frequencies integrate the derivative bound up to a large polynomial cutoff. The resulting logarithm is \(O(z)\). Tails beyond the cutoff are negligible by the product of two inverse frequency factors. This proves a total quadrature cost \(O_z(g^2\vartheta)\) since both weights in (T19) are bounded by \(C v_q\) after taking \(\chi_c\), and the large-\(r\) decay is integrable. At \(|s|\ge\vartheta\), \(\int_p |B_p-B_p^0|\le C\vartheta/|s|\). Thus (T20) gives the same cost for replacing both occupation factors, including the logarithmic integration. Below \(\vartheta\) the integrable log bound just stated suffices. The change of \(W\) is bounded by \(\min(1,Cv_q\vartheta/|s|)\). Integrated against \(v_q|V_1|\) by (T10), this costs at most
\(C_z g\vartheta\int_{r\ge g}v_q^2\min(1,r^{-2})\,d^3q=O_z(g^2\vartheta)\),
where \(C_z\) denotes at most a fixed power of \(z\). The elementary integral uses \(r\ge g\).

At zero temperature the first integral of (T19) can now be evaluated exactly in frequency. For gaps \(x,y>0\), the integral of \((x+is)^{-1}(y-is)^{-1}\) with \(ds/(2\pi)\) is \(1/(x+y)\), and with the same signs it is zero, by partial fractions. The two orientations of the signed support therefore give
\[
 \frac12{\cal L}_4(v,v)
 =\int\frac{v_k v_{i+k-j}}{D_i^k+D_j^{-k}}
   {\bf1}_{i,j\ {\rm holes},\ i+k,j-k\ {\rm particles}}\,
    d\bar k\,d\bar i\,d\bar j+O_z(g^2\vartheta)
\]
with \(D\) computed from \(E\), and \(d\bar p=d^3p/(2\pi)^3\). In this and subsequent continuum formulas \(v_k\) denotes the function in (L2), without a volume factor. To bound the cost of replacing \(D\) by free gaps in the exchange integral by \(O(g^3)\), apply (S) in the notes to the relative error \(C(\lambda+g(1+|\log(r y)|+|\log(r y')|))\) for \(r\le5\), with the two longitudinal variables \(y,y'\). These logarithms are integrable in the estimate because \(\int_0^\infty y y'/(y+y')^3\,dy'=1/2\) and \(\int_0^4 r|\log r|\,dr<\infty\). On the remaining tail the relative error is \(O(g+\lambda)\). Restoring both multipliers also costs \(O(g^3)\) by (E), symmetry and the finiteness of \(\int r^2 K\) from the \(r^{-6}\) tail. Thus half the first trace is \(\rho_*g^2 X+O(g^3)\).

In the second integral the pointwise change of each \(B^0\) on replacing \(E\) by the free dispersion is bounded by its free absolute value times \(C_z g\) for \(|s|\ge\vartheta\). Indeed when the gap is smaller than \(\vartheta\) use \(D_0(1+|\log D_0|)/\vartheta\) in this bound, and otherwise use the relative estimate. The change in \(W\) costs the same relative factor since \(\chi_c\) has positive summands of the form \(D/(D^2+s^2)\). More explicitly the ratio bound on the integrand of \(\chi_c\) uses the relative gap change, which need not be bounded by \(C_z g\) at arbitrarily small gaps. Split those gaps at \(g^{10}\). The integrand and its variation for \(D_0<g^{10}\) are bounded by \(C_z g^{10}/\vartheta^2\), yielding negligible absolute error even multiplied by \(\sup v\). For all larger gaps the relative estimate holds. Frequencies below \(\vartheta\) cost \(O_z(g^2\vartheta)\) as before. By (T10) and the proof there with absolute values, \(\int v W |V_1|=O_z(g^3)\), since the additional factor is bounded by \(\min(1,Cg/r^2)\) and \(\int_g^1 r\min(1,g/r^2)\,dr=O_z(g)\). Hence changing the dispersion costs \(o(g^3)\). The removal of the outer Gaussian factor in \(vW\) costs \(O_z(g^2/B^2)\) using \(1-e^{-x}\le x\), (T10) and the bound on the derivative of \(vW\) by \(2W\), retaining \(W\lesssim g/r^4\) at infinity. For the inner potential \(v_{i-j}\) the uniform integral in the other variable of its absolute change on the occupied support is \(O(g^2+g/B^2)\) by the missing ball and the Gaussian estimate. Using the proof of (T10) with this bound costs \(O_z((g^2+g/B^2)g^{3/2})\). Finally the missing small outer transfers are negligible by (P), just as in T4. In the free continuum formula \(V_1=-g P_{\rm v}(r,s/r)/(2\pi^3)\) by (F). Therefore
\[
 {\cal L}_4(v,u)=-\rho_*g^2\mathcal I_g(P_{\rm v})+O(g^3).
 \tag{T21}
\]



### T5.1 The term with two changed interactions

We verify \({\cal L}_4(u,u)=O(g^3)\). In (T21) and this estimate an error \(O(\Delta\,{\rm poly}(1/g))\) in one of the decaying interaction multipliers can be discarded in a product of the four \(G\)'s. Indeed the three independent time sums can be taken on three of the propagators with \(L^1\) cost \(O(z)\) each and the fourth has supremum \(O(1/\vartheta)\).

A useful observation for any fixed length is the following. The sum of a closed fermion loop with **all** its spatial labels outside radius 4 costs less than every fixed power, with any polynomially bounded frequency factors on its transfers. In this assertion one sums the base time frequency without taking absolute values first. For fixed transfer frequencies, write
\(G(p,t)=\Delta\sum_{j\ge1}(1-\Delta E(p))^{j-1}e^{-ijt\Delta}\).
The shift of \(t\) by a transfer only contributes a phase. All the geometric factors have \(0<1-\Delta E\le 1-c\Delta\). Summation in \(t\) requires the sum of the \(j\)'s to be a positive multiple of \(n_t\), giving a factor \(O(e^{-c'\beta})\) on retaining half of the geometric decay for summation. The remaining time and space dimensions are polynomial. The same argument with repeated factors applies to time-independent insertions. Thus one can require at least one spatial label of modulus \(\le4\) in this four-line loop.

**Computer-assisted (certified).** Alternatively the precise cyclic bound for a loop of length \(m\ge1\), shifts \(s_i\) and \(0\le a_i\le b\le1\) is
\[
 \left|\int_t\prod_{i=1}^m\frac{\Delta}{e^{i(t+s_i)\Delta}-a_i}\right|
    \le \beta^{m-1} b^{(n_t-m)_+}.
\]
For \(n=n_t,\ x^n=-1\), write each propagator as
\(-\Delta\sum_{d=0}^{n-1}x^d a_i^{n-1-d}/(1+a_i^n)\)
at its shifted root. The unshifted frequency sum requires \(\sum d_i\equiv 0\bmod n\), leaving at most \(n^{m-1}\) tuples and forcing \(\sum d_i\le(m-1)n\). Thus the \(a_i\) exponents sum to at least \(n-m\). Including the \(n/\beta\) from the sum proves the bound. Theorems `high_loop_sum` and `high_loop_exp` in [HighLoop.lean](lean/HighLoop.lean) check this and the exponential form with \(b=1-c\Delta\), using length \(m+1\) instead of \(m\) there. See the [replay log](audit/time_lean.out) for all three discrete frequency modules.

By (T13), the spatial integral of \(\sup_s |u(Q)|\) is \(O(g^{3/2})\), with the portions \(r<g^b\) and \(r>1\) costing \(O(g^{1+b})\) and \(O(g^2)\), respectively. With a bounded spatial label, the integral over the base spatial variable and all three frequencies of the absolute product of the four \(G\)'s costs at most \(C z^4\). Use the three \(L^1\) estimates just described and integrate the reciprocal of \(\max(\vartheta,\delta_p)\) on the bounded marked label. Thus either exceptional portion already gives \(o(g^3)\).

For both spatial transfers between \(g^b\) and 1 let \(r\) now be the larger radius and set \(D_*=\max(r,H)\). All spatial labels are bounded. Use the supremum majorants of (T13) times relative frequency bounds \(C D_*^2/(D_*^2+s^2)\) on both transfers. When the energy distance of the base label exceeds \(C_0 D_*\), with \(C_0\) sufficiently large, all four energy distances are comparable. Hölder on the base time variable gives at most \(C/\delta_p^3\), uniformly in the shifts, by (T6). The two frequency weights sum to \(O(D_*^2)\) and integration in the spatial label costs a bounded factor.

For the remaining base labels decompose each \(\max(\vartheta,\delta_{p_i},|t_i|)\) into dyadic scales with maximum \(d\), and drop both frequency weights. At fixed spatial shifts and fixed four scales the time volume is bounded by \(C\) times the product of the three smaller scales (any three frequencies are independent). Thus after the four denominators it costs at most \(C/d\). To sum the remaining scale choices without a log loss, use the spatial restrictions as well. The normalized spatial volume is bounded by \(C\min(d_{\min},D_*)\), where \(d_{\min}\) is the smallest of the four scales, by intersecting the marked base shell with the shell of the smallest gap. It is also bounded by \(C d^2/r\) when \(d\le1\), since two of the labels differ by the larger spatial transfer. The latter follows by slicing in that direction using the difference of squared radii to obtain a width \(C d/r\) and then a transverse area \(C d\). The thickened-cube bounds give the same estimate on the mesh. If \(d\le r\) use the geometric mean of \(C d_{\min}\) and \(C d^2/r\). This gives a bound
\[
 C(d_{\min}/d)^{1/2}(d/r)^{1/2}
\]
including denominators. For \(r<d<D_*\) use \(C d_{\min}/d\). For \(d\ge D_*\) use \(C(d_{\min}/d)^{1/2}(D_*/d)^{1/2}\). The dyadic sums in the three smaller scales converge uniformly by the positive power of their minimum relative to the largest. The result after summing the maxima is \(C(1+\log_+(H/r))\). The additional log is integrable uniformly in the rescaled radial measures of (T13), as the spatial mass per dyadic shell \(l\le H\) is \(O(g l)\). This gives \(O(g^3)\), as claimed. Expanding the two multipliers in \({\cal L}_4(v-u,v-u)\) proves (T18).

## T6. Deterministic conclusion

Combining (T16)–(T18), it suffices in (T2) to prove
\[
 \frac1{\cal V}\log\mathbb E_{\gamma_w}e^R
 \ \le\ \frac{2}{\cal V}\operatorname{Tr}Gc
       -\frac12{\cal L}_4(w_h,w_h)+O(g^3).
 \tag{T22}
\]
The nontrivial assertion is that the tilted expectation has the indicated expansion through the fourth-order term after the rank-one screening has been incorporated. All coefficients and the subtraction on the right have been specified before that assertion.


