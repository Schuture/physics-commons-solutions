# Widths, phase-only launches and a saturated control

**Status: proof.** This extension addresses the role of arbitrarily broad solitons and independently checks a uniform preparation in the literature. It also covers a singular case in which the compression factor vanishes on the entire occupied spectrum and every dressing position is identical. Only independent uniform **phases** are needed. The results here concern measured intensity and spectral limits. The stronger fluctuation, edge, stability and computational results in the other supplements have their own hypotheses.

There are two ingredients that avoid assuming a small fraction of labels are close to a channel boundary.

* The norm of a transmitted column is a ratio of Gram volumes, with one set of moduli shifted. The mean log volume over the phases is convex in the shift, so a large-scale energy comparison controls the order-one shift.
* For the scalar projection, varying one phase suffices away from a narrow vertical strip. A nonreal Blaschke factor obstructs cancellation along a whole circle of phases.

## 1. General version of the measurement test

Use the conventions of [the main proof](proof.md). Replace \(m(z)dA(z)\) by a positive Borel measure \(m(dz)\) of total mass \(M>0\) in a bounded subset of the open upper half-plane, possibly accumulating on the real line. Assume there are \(\alpha>0,C<\infty\) such that
\[
 \sup_z m(B(z,r))+m(\{0<\eta<r\})\le C r^\alpha,\qquad 0<r<1.         \tag{W1}
\]
The operators \(G,K\) may act on measures. Draw independent labels with spectral distribution \(m/M\), bounded real dressing coordinate \(Y\) and possibly further random marks. The joint distribution is the same per label. Use (2) of the proof with \(b_j=e^{2\eta_j L Y_j}\zeta_j\), \(L=N/M\). Conditional on all these data and the radii, the phases of \(\zeta_j\) must be independent uniform. Any radii bounded above and bounded away from zero suffice.

At each specified macroscopic cut \((X,T)\), suppose the following *one-label test* succeeds for a proposed cumulative spectral measure \(F\) with \(0\le F\le m\). There is a choice \(I\in\{0,1\}\) depending only on the label and the cut, independent of the extra phases, with
\[
 M\Pr\{z\in dz,\ I=1\}=F(dz),\qquad
 h(z)=X-K(F-m/2)(z),\qquad
              (2I-1)\,[h(z)-Y-v(z)T]\ge 0\quad\text{a.s.}               \tag{W2}
\]
In particular in a tie one can use a latent position mark. For two cuts \(A<B\) at the same time require \(F_B\ge F_A\) and
\[
 \Im z\,(h_B(z)-h_A(z))\ge0\quad(z\in\mathbb H).                       \tag{W3}
\]
Define \(E=N^{3/4}\log N\), for \(N\) large. At bounded deterministic cuts, for \(\ell=L(B-A)\gg E\), the intensity assertion (6) holds with \(E\) replacing \(E_N\). On probe compacts with
\[
                   \Im z\, (h_B-h_A)\ge c_D(B-A)>0,                     \tag{W4}
\]
the spectral assertions (5),(7) also hold with \(E\) and the indicated integrals against measures. The failure probabilities are \(O(N^{-P})\) for every prescribed \(P>0\), with constants allowed to depend on it. The normalized angular version of (5) holds on fixed circles satisfying (W4).

There is a useful variant when (W4) is true off a **fixed relatively closed null set** \(K_0\) in the open half-plane, with possibly different constants on each compact away from \(K_0\). Then the error in (5) is \(o(\ell)\) on *all* fixed interior compacts, almost surely along deterministic sequences. Thus the limiting local spectrum can itself be supported on \(K_0\). For circle means in this variant require angular measure zero of the intersection with \(K_0\). This argument does not cover arbitrary open regions of equality in (W3).

### Proof

At one cut, use \(S_1=\{j:I_j=1\}\), \(S_2=S_1^c\), and \(r_N=\sqrt N\log N\). By (W1) the same exponential moment, concentration and separation arguments of §4 of [proof.md](proof.md) apply, with possibly larger \(b\) in the separation \(N^{-b}\). Include \(\eta_j\ge N^{-b}\). The Green term exceeds \(s\) at a bounded probe only if the distance is at most \(C e^{-s}\). Thus its exponential moment is bounded uniformly for each parameter below \(\alpha\). The one-label bracket in (15) is
\[
      2\eta_j L[h(z_j)-Y_j-v_j T]+O(r_N) .
\]
The leading term need only have the sign prescribed in (W2), allowing zero. Smear charges on circles of radius \(N^{-2b-5}\). For any competing assignment, \(\delta_i=1_{i\text{ in its first channel}}-1_{i\in S_1}\), let \(\mathcal E_\delta\ge0\) denote its signed Green energy, including the diagonal self terms of these circles. Formula (14) and the expansion preceding (15) now give
\[
         \log(w_{I'}/w_{S_1})\le C N r_N-\mathcal E_\delta.              \tag{W5}
\]
The self costs are \(O(\log N)\) each. This estimate holds also with one label removed, keeping reference signs on the rest. At a separated probe \(z\) in a fixed compact or at an omitted spectral point we have
\[
             \left|\sum_i\delta_i G(z,z_i)\right|
                \le C\sqrt{\log N}\sqrt{\mathcal E_\delta} .             \tag{W6}
\]
Use energy Cauchy–Schwarz with one more small circle about the probe, whose self term is \(O(\log N)\). Likewise \(|\sum_i\eta_i\delta_i|\le C\sqrt{\mathcal E_\delta}\). For this bound take a smooth compact cutoff of the function \(\eta\), equal to \(\eta\) on the bounded region containing all circles and vanishing on the real axis. Pair its gradient against the gradient of the potential by Green's formula and use Cauchy–Schwarz. The circle averages of the test are exactly the center heights.

Use the column scaling of §3 of the main proof, so the first component has log modulus \(a_i\), and the other component is 1. For fixed real \(c_i\), let \(W(u)\) be the exterior product with log moduli \(a_i+u c_i\), and put
\[
       \mathcal L(u)=\mathbb E_{\rm phases}\log\|W(u)\|.
\]
Then \(\mathcal L\) is convex on the real line. Indeed the same definition before averaging uses holomorphic dependence on complex \(u\), since the first component is multiplied by \(\exp(u c_i)\). The log norm is subharmonic, and the phase average is invariant under imaginary translations. Its second derivative in the real direction is therefore nonnegative distributionally. Finiteness and continuity here also follow from compactness of the phase torus and independence of the distinct exponentials giving strictly positive Gram determinants.

At each fixed \(u\) the log volume differs from \(\mathcal L(u)\) by \(O(r_N)\) with the stipulated high probability, uniformly in the chosen coefficients. To prove this, given all other arguments the log is \(\log\|v+e^{i\theta}w\|\). Subtract \(\log\max(\|v\|,\|w\|)\). The remainder is bounded above by \(\log 2\) and has uniform exponential lower tail by projection on the larger vector as in (17). Thus after subtracting its one-coordinate mean it has conditional moment generating function at most \(e^{C t^2}\) for \(|t|\le c\). For the martingale revealing arguments in succession, each difference is the mean over unrevealed arguments of this one-coordinate centered variable. Conditional Jensen gives the identical exponential moment bound. Iteration gives the two-sided concentration. Also, \(\mathcal L\) is at least the log norm of any one monomial term by the circle mean inequality applied in succession after factoring off its unit-modulus monomial, as in (17).

Take \(c_i=-G(z,z_i)\). By (W5),(W6) the difference between the log of the largest weight at \(u\) and that of the shifted reference weight is at most
\[
 C N r_N+\sup_{E'\ge0}\big(C |u|\sqrt{E'\log N}-E'\big)
                    \le C(Nr_N+u^2\log N).
\]
The triangle inequality costs only \(N\log2\) in the log, even if exponentially many assignments compete. With the common prefactor from (14) understood, this bounds the difference of \(\mathcal L(u)\) from the affine reference log of slope \(-\sum_{S_1}G(z,z_i)\), from above, with lower bound zero. Use convexity and secants on \([-N^{3/4},0]\) and \([0,N^{3/4}]\) to get
\[
       \mathcal L(1)-\mathcal L(0)
                    =-\sum_{S_1}G(z,z_i)+O(E).                          \tag{W7}
\]

To recognize the column, project each wedge vector orthogonally to the complement of \(e_1 k_z\). In the first channel the new scalar Gram matrix is
\[
 C_{ij}-\frac{C_{iz}C_{zj}}{C_{zz}}
     =\overline{\beta_z(z_i)}\,C_{ij}\,\beta_z(z_j),\qquad
       \beta_z(w)=(w-z)/(w-\bar z).
\]
Here \(C_{iz}=i/(z-\bar z_i)\) and similarly for the other entries. This identity follows by putting the fractions over a common denominator. By (9), the ratio of projected to original wedge norms is \(\|D(z)e_1\|\). The numerator has exactly the phase law at \(u=1\) since \(\log|\beta_z(z_i)|=c_i\) and the phase changes are deterministic given the data. Applying concentration at 0 and 1 in (W7) gives (18) with error \(O(E)\). Interchanging channels gives the other estimate, also directly by shifting the second components in the same argument. All estimates include the deleted problems probed at the omitted point by a union bound.

For intensity use \(c_i=2\eta_i\) and \(u\) a real physical displacement. The identical upper estimate applies by the height version of (W6). Phase rotations induced by the displacement preserve the phase law. At \(u=0,\pm N^{3/4}\), the *actual* log volume is within \(O(N r_N)\) of the affine reference with slope \(2\sum_{S_1}\eta_i\) with high probability. Apply convexity of the actual log determinant in \(x\) from (11), twice the log volume. Secant bounds followed by concentration of the reference height sum prove the stated intensity estimate.

### One phase and the scalar entry

At a probe on a fixed compact additionally exclude the vertical strips \(|\Re z-\Re z_j|<N^{-b}\). Their total area is \(O(N^{1-b})\), and their intersection with a fixed circle has angular measure \(O(N^{1-b/2})\) by the quadratic behavior at its horizontal extrema. We choose \(b\) sufficiently large for every required polynomial error. This is a deterministic bound for each sample. For fixed probes all the probability estimates that follow bound failure *outside* these strips.

If no label has \(\eta_j|h(z_j)-Y_j-v_j T|\le C_0 r_N/L\), the dominant scalar term proof following (20) in [proof.md](proof.md) applies unchanged. Indeed expansion of (14) with its signed linear cost and the \(O(k\log N)\) self bound for \(k\) changes gives loss \(c r_N k\) for sufficiently large \(C_0\). Otherwise take the first such label and apply (10),(20), conditioning on all except its phase. Absorb its fixed radius into the second diagonal entry of \(A\) in that argument. The column estimates with error \(O(E)\) and the bracket bound above imply condition number at most \(e^{C E}\), exactly as there.

Write \(p'=D_-(z)e_a\), \(T'=p'_a I+(\beta_j-1)p'e_a^*\), and \(M'=A^*T'A\). Evaluating the quadratic form in (20) on \((1,e^{i\theta})^t\) gives the three Fourier coefficients \(\operatorname{tr}M',M'_{12},M'_{21}\). We claim their maximum modulus is at least \(c N^{-2b}s_{\min}(A)^2\|p'\|\). Indeed subtract the traceless diagonal part of \(M'\). The remainder has norm at most a constant times the maximum in question. A traceless diagonal two-by-two matrix equals a unit scalar times its adjoint, so for some \(|\omega|=1\), the norm of \(M'-\omega M'^*\) is bounded by that same multiple up to a factor 2. On the other hand for **every** such \(\omega\),
\[
 \|T'-\omega T'^*\|\ge c |\Im\beta_j(z)|\,\|p'\|.
\]
The sole original off-diagonal entry has modulus \(|\beta_j-1||p'_{3-a}|\). For the diagonal entries use \(\beta_j p'_a,p'_a\) and subtract \(\bar\beta_j\) times the difference for the second from the difference for the first to obtain \(2i\Im\beta_j\,p'_a\), ordering the channels as \(a,3-a\). Also
\[
 |\Im\beta_j(z)|=2\eta_j|\Re z-\Re z_j|/|z-\bar z_j|^2\ge c N^{-2b}.
\]
Conjugating by \(A^*,A\) proves the claim. A trigonometric polynomial of modes \(-1,0,1\) has probability \(O(\sqrt\epsilon)\) of falling below \(\epsilon\) times its maximal coefficient in modulus under a uniform angle. Multiply by \(e^{i\theta}\) and apply quadratic interpolation to three separated points on a half-circle containing at least half the small-value set, as in the one-variable estimate following (20). With \(\epsilon=e^{-E}\), division by the squared vector norm now proves (19) with error \(O(E)\). This is why varying the phase alone works for the integrated measurements, even for a line spectrum where vertically aligned probes require special care.

Equations (12),(W4) and the reference concentration give the transmission estimate at fixed probes outside the strips. Use the Fubini and disk-log argument in §6 of the main proof, with the strip estimates above, for the integrated statements. One can use any auxiliary positive-area disk where the gap is bounded below by a constant times \(B-A\). In the null-set variant use just such a disk off \(K_0\) to bound the \(L^2\) norm of the log by \(C\ell\) on the entire compact or circle, including neighborhoods of \(K_0\), using the angular variant in [fluctuations.md](fluctuations.md). The prediction has magnitude at most \(\eta\ell\) by (W3). Exhaust the complement of the exceptional set by countably many compacts and apply Cauchy–Schwarz on the shrinking neighborhoods. If needed use the same fixed disk as an auxiliary compact in each argument. Borel–Cantelli proves the almost-sure conclusion.

This completes the measurement test. It is sufficient for validating a coordinate prescription, even if the proposed positions are not invertible functions of the latent positions.

If (W4) is specified solely on a fixed compact of positive area or on one test circle, the good point for Jensen's disk estimate may be chosen on that set itself, using respectively the area or angular exceptional-measure bound. A zero-area compact requires no area estimate. This observation avoids needing a uniform neighborhood of (W4) for varying endpoints.

## 2. Smooth areal targets touching the real axis

The test gives an extension of the main prescription. Keep the bounded, spatially \(C^1\) areal hypotheses and strict subcriticality of §1 of [proof.md](proof.md), now allowing the compact spectral support in the **closed** upper half-plane. Use the continuous boundary value of \(K\) in that hypothesis. There are still almost surely no exactly real poles. Then equations (1)–(4) there, including solvability, hold on this class, and (W1)–(W4) give the measurement conclusions of §1 here. In particular the waves can contain arbitrarily broad solitons.

Here are the details at the boundary. The inequality
\[
  0\le G(z,w)/\Im z\le 2/|z-w|
\]
follows by the triangle inequality after reflecting \(z\). The right side integrates to \(O(r)\) on a disk of radius \(r\) about the probe. Off the diagonal the kernel extends continuously in \(z\) down to real probes \(u\), with value \(2\Im w/|u-w|^2\). Splitting off the small disks proves the same compact mapping property for bounded areal densities as in the main proof. Energy positivity extends by cutting off small heights and dominated convergence, and the uniqueness argument multiplies by \(\eta\) only where \(\eta>0\), a full-area set. Thus the fixed point and differentiation argument there still work. For \(u=\eta h_X\), the equation
\[
       (-\Delta+2\pi p/\eta)u=0,\qquad p=H_y(h-vT,\cdot)
\]
has a locally bounded nonnegative coefficient in the open half-plane. The boundary data are zero by continuity, with \(u/\eta\to1\) uniformly at infinity. The interior maximum principles still give \(0<u\le\eta\). For example a strictly negative minimum would be attained in the interior, where on a neighborhood of negativity \(u\) is superharmonic. Harnack then gives strict positivity for a nontrivial nonnegative solution at every interior point.

To bound \(h_X\) below also at the real boundary, choose \(A>2\pi\|p\|_\infty+1\). On \(0<\eta\le1\), \(e^{A\eta}-1\) is a subsolution since \((e^{A\eta}-1)/\eta\le A e^{A\eta}\). A sufficiently small positive multiple is below \(u\) on \(\eta=1\) and the distant vertical sides of large rectangles, using positivity on compacts and the asymptotic slope at infinity. It agrees at zero. The same minimum argument gives the comparison throughout the strip. This gives a uniform positive lower bound for \(h_X\) on the compact support, also for bounded space-time parameters by continuity. The velocity formula and PDE follow as before. In particular (W2) holds with \(I=1_{Y+vT<h}\), and (W4) holds on each interior probe compact. Bounded area density gives (W1).

## 3. A uniform control with no lower height

Consider a vertical spectrum \(z=i\eta,\ 0<\eta<1\), spatial interval \([-1/2,1/2]\), and DOS \(f(\eta)=\eta/2\) per unit height inside, zero outside. Then \(M=\kappa=1/4\), \(L=4N\), and the spectral sampling density is \(2\eta\). Put
\[
 c(\eta)=1-\frac1\eta\int_0^1
           \log\left|\frac{\eta+\mu}{\eta-\mu}\right|\,\frac{\mu}{2}\,d\mu
         =\frac12\left[1+(\eta-1/\eta)\operatorname{artanh}\eta\right].
                                                                         \tag{W8}
\]
The integral follows by parts, splitting at \(\eta\) with a symmetric exclusion before taking its width to zero. Equivalently the log integral before division by \(\eta\) is
\(\tfrac12(\eta+(1-\eta^2)\operatorname{artanh}\eta)\).
Expanding the series gives \(c(\eta)=\sum_{k\ge1}\eta^{2k}/[(2k-1)(2k+1)]>0\), tending to zero quadratically. Use
\[
      U\ \text{uniform on }[-1/2,1/2],\quad Y=c(\eta)U,\quad
      \zeta=e^{i\theta},\quad\theta\ \text{uniform}.
\]
The physical dressing interval is \([-N/(2\kappa_j),+N/(2\kappa_j)]\) with \(\kappa_j=\kappa/c(\eta_j)\), giving the explicit expression in [Congy and El, App. D, (D10)](https://arxiv.org/pdf/2605.06306v2#page=9). This is our independently derived centered interpretation of the repeated endpoints in that version. Their position convention in (D8) has the opposite sign in the log modulus if used directly for \(b_j\). The centered uniform distribution is invariant under that reversal.

Let \(F(X,dz)=m(dz)\min(1,\max(0,X+1/2))\). At a pole, \(h\) equals \(c(\eta)X\) inside, and continues with slope 1 outside. Thus \(I=1_{U<X}\) verifies (W2), at every time because \(v=0\). For a general probe \(u(z)=\Im z-Gm(z)\) is harmonic off the vertical segment, continuous throughout the closed half-plane, zero on the real axis and positive on the interior of the segment by (W8), also positive at its upper end. Continuity follows by truncation using (W1), with the reflected logarithm or its bound by \(C+\log^+(1/|z-w|)\) on compacts. At large distance \(u/\Im z\to1\). The maximum principles give strict positivity everywhere upstairs. Thus (W3),(W4) hold, using the smaller of the slopes on and off the spatial interval. This proves the intensity and spectral conclusions at all bounded macroscopic times, including mean intensity \(4\int_0^1\eta^2/2\,d\eta=2/3\) inside and zero outside. The argument allows a rectangular edge in the *target* here. This is an asymptotic verification of the uniform control, without cutting off the spectrum at a small positive height. It does not prove a one-point intensity distribution for this example.

## 4. Exact collapse of all log positions

Now take the Weyl DOS \(f_c(\eta)=\eta/(\pi\sqrt{1-\eta^2})\) on the same spatial interval and same vertical segment. This is the standard genus-zero bound-state condensate. The total \(M=1/\pi\), (W1) holds with \(\alpha=1/2\), and
\[
          Gm(i\eta)=\eta,\qquad 0<\eta\le 1.                             \tag{W9}
\]
For a proof write the integral as
\[
 -\frac1\pi\int_{-1}^1 \log|\eta-\mu|\frac{\mu\,d\mu}{\sqrt{1-\mu^2}}.
\]
Substitute \(\mu=\cos\theta,\eta=\cos\varphi\) and use
\[
 \log|\cos\theta-\cos\varphi|=
   -\log 2-2\sum_{k\ge1}\frac{\cos(k\theta)\cos(k\varphi)}{k}.
\]
The equality is in the integrated sense, by first inserting \(r^k\) and using the real part of \(\log(1-r e^{i(\theta\pm\varphi)})\), then dominated convergence as \(r\uparrow1\) by the integrable log singularities. Orthogonality leaves \(\cos\varphi\). This proves (W9). Off the segment \(\Im z-Gm(z)>0\) by the same maximum-principle argument as above, now with zero values on the segment.

Use \(Y=0,\ \zeta=e^{i\theta}\) independently per pole. The sampling density in height is \(M^{-1} f_c\). Despite the vanishing channel margins inside the spatial interval, use the same \(F\) as in §3 with the new \(m\), and attach auxiliary uniform \(U\) which never enters the field. At every pole the coordinate \(h\) is zero inside and continues with slope 1 outside. Thus \(I=1_{U<X}\) gives (W2) including all ties. Conditions (W3),(W4) hold off the vertical segment, with (W3) everywhere and the exceptional set of area zero. The measured spectral measure per length therefore converges vaguely in interior cells to \(f_c\,d\eta\) and the mean intensity to \(4\int\eta f_c\,d\eta=1\), for \(\ell\gg N^{3/4}\log N\) with \(\ell/L\to0\). Both limits vanish outside. The spatial interval in this statement is in \(X\). The intensity and spectral limits use the actual field and hold almost surely along prescribed observation sequences. The auxiliary labels witness an energy comparison and have no measurement role.

This limiting case illustrates why an entropy estimate counting only changes to a small set of interface labels would be insufficient in the general version. The torus-averaged volume argument still controls its slope when the interface comprises all labels.

## 5. Sharper scale by optimizing before taking slopes

**Proved refinement.** In §§1–4 throughout this supplement one can in fact take
\[
                             E=\sqrt N\log N.
\]
We included the first proof to give a direct one-label comparison. The sharper result uses a fractional optimum between that comparison and the torus argument. In particular on the original smooth class, the main high-probability proof can use only uniform phases and has this improved log factor.

Choose the small disjoint circles of the proof of (W5), with mutual energy matrix \(G^r\) including their diagonal self energies \(D_i\). At a fixed cut maximize over \(u\in[0,1]^N\) the concave function
\[
         J(u)= a^t u-(u-\tfrac12)^t G^r (u-\tfrac12)+C_* ,
\]
where \(a_i=\log|(v_i)_1/(v_i)_2|\) at the cut and the constant makes it agree with (14) at the vertices. Such a constant exists since the diagonal quadratic term is constant at every vertex, and
\(1_{\text{same channel}}=1/2+2(u_i-1/2)(u_j-1/2)\)
there. Denote an optimum by \(u_*\). For each \(u\) the gap to the optimum is at least \((u-u_*)^t G^r(u-u_*)\) by the first-order inequality. There exists a vertex with gap at most \(\frac14\sum D_i\le CN\log N\). Indeed independently round each \(u_{*,i}\) to a Bernoulli variable with that mean and take the expected gap. The linear term has expectation zero and only the diagonal contributes to the expected quadratic cost.

Put \(u^0=1_{S_1}\) from (W2). Then
\[
          \sup_{\mathbb H}|G^r(u_*-u^0)|\le C r_N.                      \tag{W10}
\]
Here \(G^r\) on the half-plane denotes the potential of the spread-out charges. The derivative \(a_i-2[G^r(u^0-1/2)]_i\) is within \(C r_N\) of a number with the sign selected by \(u^0_i\), by reference concentration, with a possible \(O(\log N)\) diagonal error. At a positive difference \(u_{*,i}>u^0_i=0\) the derivative at the optimum is nonnegative. Subtracting gives \(2[G^r(u_*-u^0)]_i\le C r_N\). Negative differences give the opposite lower bound. Variation across the small disks is \(O(1)\) by separation, so the maximum principle as in (S2) of [short-windows.md](short-windows.md) proves (W10) directly in potential units, without dividing by a small height. The height sum of the differences also costs \(O(r_N)\). For instance integrate the potential against \(-\Delta\varphi/(2\pi)\), with \(\varphi\) equal to \(\eta\) on the bounded region of the circles, smoothly cut off at infinity and zero on the real line. Green's formula has no boundary term there since both functions vanish. This gives exactly the height sum by the circle mean. These arguments work equally with one omission.

For the slope proof use as affine reference \(J(u_*)+\tau c^t u_*\) plus the common log prefactor, writing \(\tau\) for the real shift parameter. The upper bound for \(\mathcal L(\tau)\) differs from the reference by at most \(CN+C\tau^2\log N\), by the gap inequality, (W6) for real-valued charges \(u-u_*\), and the entropy bound. At zero the lower comparison costs at most \(CN\log N\) by the rounded vertex argument and the one-monomial lower bound. These inequalities suffice to bound the convex secants at \(\pm\sqrt N\). They give (W7) with the improved error, first for the optimal slope and then the reference slope by (W10). For the actual intensity secants we need the phase concentration bound at these three points as before. Only the upper bounds at the two nonzero displacements and a lower bound at zero are required. All scalar arguments and exceptional-set estimates of §1 work with this new \(E\). This proves the refinement.

The same proof yields an estimate conditional on deterministic separated data, using the optimizer directly as reference. In that form the column and mass slopes have error \(O(\sqrt N\log N)\) relative to the optimizer, with high probability over phases alone. The random sampling in (W1),(W2) supplies separation and identifies the continuum slope in (W10).
