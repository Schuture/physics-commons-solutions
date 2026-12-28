# A junction test without an ordering ambiguity

**Scope.** The main theorem concerns a single final count in a uniform preparation. This auxiliary experiment uses a bipartition and a count of transfer. It distinguishes three predictions **already in the variance**. A second test, with one side empty, gives a model-independent quantum obstruction to continuing either stationary-current rule to all positive transfer fields at that junction. Neither test replaces the one-time derivation in [interval.md](interval.md).

## 1. The same measurement for all three rules

Consider an open finite box split in two, each half initially in its own uniform condensate with a fixed atom number. Join and quench to \(c>0\). Use \(Q_R\) for the number in the entire right half of the box. Write \(|\Psi\rangle\) for this preparation and \(N_R\) for its initial right atom number. For every real transfer field \(\beta\),
\[
 \begin{split}
 \langle e^{\beta Q_R(T)}e^{-\beta Q_R}\rangle_\Psi
 &=\langle e^{-\beta Q_R/2}e^{\beta Q_R(T)}e^{-\beta Q_R/2}\rangle_\Psi\\
 &=e^{-\beta N_R}\langle e^{\beta Q_R(T)}\rangle_\Psi .
 \end{split}                                                          \tag{R1}
\]
**Proved, quantum.** This is immediate from \(Q_R|\Psi\rangle=N_R|\Psi\rangle\). Thus a single measurement and a subtraction test the ordered transfer formula (3) of [Travaglino et al.](https://arxiv.org/pdf/2606.20445) at zero ray. Real tilts give ordinary generating functions here. Nothing in this identity assumes a rule for hydrodynamic signs.

Take the thermodynamic limit first, at the two specified densities. The local initial spectral probabilities in [cell-law.md](cell-law.md) apply separately on each side by the same multinomial argument. An individual interface point carries no volume cost. Using those rates and the same height propagation gives (34) for the paired prediction, with \(d_L=d,\ d_R=d e^\eta\). The field \(\eta\) here simply specifies a density ratio. This preparation avoids any need to infer ordering independence in a phase-coherent state. The approximation of quantum dynamics by Euler transport is still a physical hypothesis.

## 2. A strict variance test at any unequal densities

**Proved comparison of the prescriptions.** Let \(V_{\rm pair}^{\rm tot},V_{\rm B},V_{\rm J}\) denote the predicted variance per \(T\) in (34), stationary BFT and (33), respectively, all at **fixed** reservoirs. Use the initial dressed splice \(m_0\) in (22), with field \(\eta\) determining its reservoirs, and write \(H=h_{m_0},W=w_{m_0},\chi_0=m_0(1-m_0)\). For \(\eta>0\) write \(\kappa>0\) for the zero of \(W\). Then
\[
 \boxed{\quad
 V_{\rm pair}^{\rm tot}-V_{\rm B}>V_{\rm B}-V_{\rm J}>0,\qquad
 V_{\rm B}=\langle |W|\chi_0 H^2\rangle .
 \quad}                                                               \tag{R2}
\]
Both differences have the same leading small-bias term, \({\cal C}\eta^4/6\). More precisely, put \(\chi_R=n_R(1-n_R)\). For \(k>0\) let \(H_\pm=H(\pm k)\), etc. Then
\[
 \begin{aligned}
 V_{\rm pair}^{\rm tot}-V_{\rm B}
 &=2\left\langle{\bf1}_{k<\kappa}|W_+|\chi_R H_+H_-\right\rangle_+,\\
 V_{\rm B}-V_{\rm J}
 &=2\left\langle{\bf1}_{k<\kappa}|W_+|\chi_R H_+^2\right\rangle_+ .
 \end{aligned}                                                        \tag{R3}
\]
Exchanging sides and reversing transfer gives (R2) at \(\eta<0\) too. The formulas for positive bias extend to a completely empty left reservoir and any nonempty right reservoir.

For the proof, the linear response in (36) holds at **every** fixed finite bias. The estimates following (37) use a finite first moment, a contraction and a simple velocity zero, all provided by [global-sign.md](global-sign.md). In vacuum, \(f=0\) almost everywhere on the vacuum side at finite cost, and the entropy inequality applies there with this convention. The formula for the BFT variance follows from \(d\langle v m h_m\rangle=\langle w_m h_m\,dm\rangle\) and the tilt with sign \(\operatorname{sgn}W\). In the June rule use (33) with \(\beta\) as source in place of \(\lambda\) while **keeping \(m_0\) fixed**. Its tilt has sign \(S=\operatorname{sgn} k\). The variance is therefore \(\langle S W\chi_0 H^2\rangle\). This gives the second line of (R3).

For \(k>0\), \(m_0(-k)\ge m_0(k)\), with strict inequality for \(k>\kappa\). Subtracting the two charge equations gives
\[
 H_--H_+=K^-\left[m_0(-k)(H_--H_+)+(m_0(-k)-m_0(k))H_+\right]>0 .
\]
Positivity uses inversion on the half-line with a nonnegative kernel. For \(0<k<\kappa\) the effective velocities are both negative and strictly ordered by §1 of [global-sign.md](global-sign.md). Consequently \(|W_-|>|W_+|\). Both signs see the right filling on this strip, and (36) gives the first line of (R3). This proves the strict comparison. Substitution of (5), (26) gives the common leading coefficient as in (36). At fixed small bias the two departures have opposite signs because one is a positive covariance of two segments of the same pair and the other assigns the wrong current orientation to one of those segments.

**Computer-assisted examples.** With \(d_L=c/3,\ d_R=c\), in units of \(c^2\), the three variances are \(0.5471113\) (paired), \(0.5471062\) (BFT) and \(0.5471011\) (June), each within \(6\,10^{-7}\). The differences are enclosed much more tightly by integrating the two nonnegative expressions (R3). The relative effect is small even though this test uses a second cumulant. See the [proof of the enclosures](checks/variance.md) and [certificate](checks/variance.txt).

## 3. Vacuum cannot supply a positive transfer

**Refuted for unrestricted positive fields.** Consider applying the two stationary rules to (R1) with left vacuum, right condensate of density \(d_R>0\). We mean the LL specialization of the bare tilt rule (33) at the physical zero-ray splice, and the analogous flowing BFT rule at that splice. Either prediction, continued to all real \(\beta>0\), violates an exact probability bound. This tests the functional forms with precisely specified inputs. A conjecture restricted to a neighborhood of zero or excluding this preparation would not be ruled out by this particular bound.

Now \(N_R\) is the total atom number. Since \(0\le Q_R(T)\le N_R\) in that sector,
\[
 0<\langle e^{\beta Q_R(T)}e^{-\beta Q_R}\rangle_\Psi\le1
             \qquad(\beta\ge0).                                        \tag{R4}
\]
In particular every limit superior of the log divided by \(T\) is nonpositive. This remains true for a superposition or mixture of total numbers all supported initially on the right, by number conservation. One can use a coherent right condensate, a product across spatial cells. The bound also survives smoothing the preparation near the join while keeping its support on the right. It holds without a dynamical approximation or a hypothesis on the commutation of limits. It does **not** apply this way if particles are initially present on the left.

The zero-ray filling used by both prescriptions is \(m_0(k)=n_R(k){\bf1}_{k<\kappa}\) where \(\kappa>0\) is given in (V2) of [dilute.md](dilute.md), with the fixed density there equal to \(d_R\). In (33) with transfer field \(\beta\), \(a_{\rm J}\ge\beta\) by positivity, or by integrating the tilted dressed charge. The bounded solution exists at all finite fields by the comparison with the larger homogeneous gas in [global-sign.md](global-sign.md). Consequently for any \(0<\xi\le\kappa\)
\[
 F_{\rm J}^{\rm vac}(\beta)\ge
  \frac{\xi^2}{2\pi}\left[\beta+\inf_{0<k<\xi}\log n_R(k)\right]-P_R,
 \qquad P_R=\langle v p(\ell_R)\rangle_+<\infty .                       \tag{R5}
\]
Indeed the integrand of \(b_{\rm J}\) is at least \(a_{\rm J}+\log n_R\) on that positive strip, nonnegative elsewhere and at most \(p(\ell_R)\) on negative rapidities. This contradicts (R4) at large tilt. The bare rule counts arbitrarily many incoming positive-rapidity modes drawn from the right preparation.

For one explicit example take \(d_R=c\), \(\xi=c/32\). In the variable \(x=k/c\), (2) or (1) gives \(n_R(cx)\ge4/9\) for \(0\le x\le1\). In (V2) use \(W_0^\infty(k)\le 2k\) on the negative interval \(-c<k<0\) and discard all other negative contributions. Thus
\[
 W_0^\infty(\xi)/c\le \frac1{16}-
       \frac{4}{9\pi(1+(33/32)^2)}<0 .
\]
Also \(P_R/c^2\le 2+e^2/(8\pi)<3\) by splitting at \(x=2\), using (3) for the first part and \(p(\ell_R)\le e^{4/x}/x^4\) for the rest. Hence **\(\beta=20000\)** already gives a contradiction using only these elementary, deliberately loose bounds, since \((20000-1)/(2048\pi)>3\). Using the [certified zero](checks/variance.txt) gives \(\kappa>c/4\), so **\(\beta=320\)** suffices with the same pressure estimate. Neither bound is meant as a threshold.

The flowing stationary BFT continuation also eventually gives a positive exponent. The limiting flow of §§2 and 4 of [dilute.md](dilute.md) starts from exactly this vacuum splice. Its filling as \(\beta\to\infty\) tends almost everywhere to \(I(l_*,\kappa)\), with a common envelope of finite first moment. This part of §4 precedes (V5) and uses no restriction on \(c/d_R\). Its current thus tends to \(j(l_*)>0\). Directly, transposition gives \(j(l_*)=\langle I(l_*,\kappa)w_{I(l_*,\kappa)}\rangle>0\) since \(l_*\) is the velocity zero. Averaging in the field shows \(F_{\rm B}^{\rm vac}(\beta)/\beta\to j(l_*)\). The target of this obstruction is the application of a stationary current formula to a quench. A genuinely stationary gas at filling \(m_0\) has no such initial support restriction.

In contrast, the paired theory has the following bounds for all \(\beta\ge0\):
\[
 -P_R\le{\cal G}^{\rm vac}(\beta)\le
 \langle v\Phi_R(-\beta)\rangle_+\le0 .
                                                                        \tag{R6}
\]
In (34) the vacuum forces \(f=0\) on \(u>0\). Thus \(q\le0\), \(y\le v\), and \(q_- \le-\int_{-2k}^0 f_k\,du\) for \(k>0\). Dropping the other negative terms and optimizing by (12) gives the upper bound. For the lower bound choose \(f_k=0\) also on \(-2k<u<0\), using \(n_R\) farther to the right in physical space. Then \(q=0,\ y=v\) exactly, at cost \(P_R\). Dominated convergence in (R6) gives \({\cal G}^{\rm vac}(\beta)\to-P_R\). This also equals the empty-interval slope (H5) at initial density \(d_R\). Agreement with the quantum support constraint supplies a necessary check. It does not establish microscopic validity of the paired prediction.
