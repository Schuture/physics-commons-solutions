# Why the inside of a two-dimensional spectrum matters

**Additional exact result (proved).** One can hide the difference between launches from *every* harmonic spectral moment at every initial position, from exterior transmission-log probes at launch, and even from the entire freely streamed intensity movie. The same difference is visible in the interacting intensity. This gives a stronger obstruction to identifying the local state by ordinary moments alone. Here and below harmonic moments mean integrals of harmonic test functions of the spectral variable against the DOS. The statement is about the Euler limit. It does not assert equality of the instantaneous fields, or blindness of every possible local field statistic.

There are two parts to the result. First there is a general variation formula for the kinetic momentum flux. Second we use the formula to construct a pair with the above properties. [The preparation theorem](proof.md) applies directly to each member of the pair.

## A flux identity

Use \(G,K,f,v,s,\eta\) as in the proof. At any smooth subcritical state define
\[
 u=\eta-Gf,\quad w=\eta v-G(fs)=us,\quad
 P=\int\eta v f\,dA,\qquad Q=\int\eta v s f\,dA .
\]
Here \(u,w\) are functions on the spectral half-plane. The density \(P\) is normalized so that the mean intensity \(I=4\int\eta f\,dA\) satisfies \(I_T=-4P_X\). Indeed, by symmetry the double integral in the velocity equation cancels in \(\int\eta s f\). Also \(P_T=-Q_X\) by the continuity equation. In particular
\[
 I_{TT}=4 Q_{XX}.                                                        \tag{1}
\]
All differentiations in this supplement may be made with smooth compact densities, or sufficient spatial differentiability, by differentiating the implicit equation in §2 of the proof. Identities between derivatives also hold distributionally.

At fixed \(X,T\) perturb \(f\) in a smooth direction \(g\). The first variation obeys
\[
 \delta Q=\int W g\,dA,\qquad W= u s^2+G(fs^2),\qquad
 \boxed{\ \Delta_z W=2u|\nabla_z s|^2\ }.                            \tag{2}
\]
To prove it let \(L_f a=(1-K f)a+K(fa)\), a symmetric operator for weight \(\eta f\) by Green symmetry. Invertibility on continuous functions on the spectral compact follows as in §2 of the proof, after factoring the positive multiplication (put \(b=(1-Kf)a\), so the equation is \(b+K[(f/(1-Kf))b]=\text{rhs}\)). Since \(L_f s=v\), differentiation gives
\(L_f\delta s=s K g-K(sg)\).
Move \(L_f\) to \(\delta s\) in \(\int\eta f v\delta s\), use Green symmetry, and add the direct term \(\int\eta v s g\). The result is
\(W=\eta v s+G(f s^2)-sG(fs)\), as asserted. Next, \(\eta\) and \(\eta v=-4\eta\xi\) are harmonic, so \(\Delta u=2\pi f\), \(\Delta w=2\pi fs\). Expanding \(\Delta(w^2/u)\) gives \(2s\Delta w-s^2\Delta u+2u|\nabla s|^2\). The remaining source cancels against \(\Delta G(fs^2)\). This proves (2). In particular
\[
 g=\Delta_z\Phi,\quad \Phi\text{ compactly supported in }\mathbb H
 \quad\Longrightarrow\quad \delta Q=2\int\Phi u |\nabla s|^2\,dA.        \tag{3}
\]
The integration by parts is valid for compactly supported \(C^2\) potentials. The current responds to redistributions which integrate to zero against every harmonic function.

## A pair with matching moments and all-distance free intensity

Fix distinct positive heights \(H_1,H_2\), with centers \(iH_j\), and disjoint disks of common radius \(a<\min(1,H_1,H_2)\). In the unit disk let \(p_{\rm in},p_{\rm out}\) be two smooth radial probability densities, the first supported strictly inside the second's inner radius. Use their translates and dilates
\[
 g_{j,k}(z)=a^{-2}p_k((z-iH_j)/a),\quad
 D_j=g_{j,\rm out}-g_{j,\rm in},\quad
 J=D_1-(H_1/H_2)D_2 .
\]
Write \(D_j=\Delta\Phi_j\), with
\[
 \Phi_j(z)=\Phi((z-iH_j)/a),\qquad
 \Phi(\omega)=\frac1{2\pi}\int\log|\omega-\zeta|\,
 [p_{\rm out}(\zeta)-p_{\rm in}(\zeta)]\,dA(\zeta).
\]
The circle mean of the log at radius \(r\) is \(\log\max(r,|\omega|)\). Thus \(\Phi\ge0\) and it is positive near zero and vanishes outside the disk.

Consider two launch densities differing by a multiple of \(d(X)J(z)\), where \(d\) is smooth compactly supported, nonconstant, and has zero integral. Their global spectral densities agree. Their local harmonic moments agree because both radial densities integrate a harmonic function to its central value. This applies in particular to every real and imaginary part of a spectral power and to every \(G(z,\cdot)\) for exterior probes, since the image singularity is below the real axis. By the fixed-probe result preceding (5) of the main proof, or the integrated version of (5), the leading transmission logs per length of the initial windows agree at such probes.

For each fixed real part \(\xi\), integrating \(\eta D_j(\xi+i\eta)\) over \(\eta\) gives \(H_j\) times the same function of \(\xi\), by evenness about the two heights. Therefore \(\int\eta J\,d\eta=0\) pointwise in \(\xi\). Since \(v=-4\xi\), for *every* \(X,T\)
\[
 \int\eta\,d(X-vT)J(z)\,dA(z)=0.                                        \tag{4}
\]
This is an exact null test under free motion.

### Why nonlinear transport separates them

Here is one rigorous parameter regime. Let \(B=\log(1/a)\), take fixed \(0<\kappa_2<\kappa_1<1\), and a smooth compact envelope \(E\in[0,1]\) equal to one on the support of \(d\). For \(-1\le\theta\le1\) put
\[
 f_0^\theta(X,z)=\sum_{j=1}^2
   \frac{\kappa_j H_j}{2B} E(X)(g_{j,\rm out}+g_{j,\rm in})
       + \frac{\theta \alpha}{B}d(X)J(z),                              \tag{5}
\]
with \(\alpha>0\) small enough for nonnegativity. Take the two endpoints. The following estimates are uniform in \(\theta\) and on the plateau. On disk \(j\),
\[
 K f_0^\theta=\kappa_j+O(a+B^{-1}),\qquad
 u=H_j(1-\kappa_j)+O(a+B^{-1}),\qquad
 \nabla_z s=\frac{(-4,0)}{1-\kappa_j}+O(a+B^{-1}).                       \tag{6}
\]
For the first two estimates scale \(z=iH_j+a\omega\). The within-disk kernel is \(B+\log|2iH_j+a(\omega-\bar\zeta)|-\log|\omega-\zeta|\). After the constant the integral against either fixed probability profile is uniformly bounded, as is its first derivative in scaled coordinates, since \(1/|\omega-\zeta|\) is locally integrable. The other disk's contribution has a bounded kernel. Off the plateau the same estimate replaces \(\kappa_j\) by \(E\kappa_j\). This proves uniform subcriticality for sufficiently small fixed \(a\), at finite nonvanishing filling fractions.

For the last estimate write the equation for \(s/a\) on the two scaled unit disks. In sup operator norm \(L_f\) differs by \(O(a+B^{-1})\) from the direct sum of
\[
 (1-\kappa_j)I+\kappa_j P_j ,
\]
where \(P_j\) averages over that disk's normalized current mixture of the two radial profiles and returns a constant. This follows from the same kernel bound, also with a bounded factor in the integral. These operators have uniformly bounded inverses since \(P_j^2=P_j\). The forcing \(-4\Re\omega\) has zero average. Hence \(s/a=-4\Re\omega/(1-\kappa_j)+O(a+B^{-1})\) in sup norm. Differentiating the quotient \(s/a=(\eta v/a-G(f s/a))/u\) in \(\omega\), the constant kernel \(B\) has zero derivative and the remaining integral derivatives cost \(O(B^{-1})\) as above. This gives the gradient estimate.

By (3) and (6) at launch,
\[
 \frac{\partial Q^\theta}{\partial\theta}
 =\frac{32\alpha H_1 a^2}{B}\,d(X)
 \left[\left(\frac1{1-\kappa_1}-\frac1{1-\kappa_2}\right)
          \int\Phi\,dA + O(a+B^{-1})\right].                          \tag{7}
\]
The bracket is strictly positive for small enough \(a\). Integration over \(\theta\) shows that the flux difference is nonzero and compactly supported in space. Its second spatial derivative cannot vanish identically. The intensity and its first derivative agree initially by harmonic moment equality. Equation (1) proves a difference at sufficiently small positive times on a spatial interval. More formally, test against a smooth spatial function pairing nontrivially with the second derivative. The resulting difference has a nonzero second time derivative at zero, hence is nonzero for all sufficiently small positive times. Continuity gives an interval on which the intensity difference has a fixed sign. Both supporting disks have an area distribution at every fixed \(a\) in the indicated regime. The existence proof takes \(a\) small to exhibit a sign, fixes it, then uses the large-field theorem. It does not require a singular spectral distribution in that theorem.

The failure of a description by harmonic moments here differs from the [soliton shielding result](https://arxiv.org/abs/2112.05985) for smoothly weighted continuum scattering data. In (5) the *initial averaged harmonic tests* cannot see an internal rearrangement, while scattering tests crossing the spectral support can. This use of the word moment concerns the spectral measure. No claim about equality of higher pointwise intensity statistics is needed.
