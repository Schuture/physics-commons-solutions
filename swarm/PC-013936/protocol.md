# Counting protocol and the two sign choices

**Status.** The operator identities below are exact. The use of bulk Euler data for differently ordered quantum products is conditional. Neither the interval proof nor its comparison to the requested stationary BFT equations uses such a replacement.

## What must be counted

Use a finite box first, with \(Q_0=Q_X(0)\), \(Q_T=Q_X(T)\), \(Z_\eta=\langle\Omega|e^{\eta Q_0}|\Omega\rangle\) and \(|\Omega_\eta\rangle=e^{\eta Q_0/2}|\Omega\rangle/\sqrt{Z_\eta}\). Exactly
\[
 \frac{\langle\Omega|e^{\lambda Q_T}|\Omega\rangle}{Z_\lambda}
 =\langle\Omega_\lambda|
 e^{-\lambda Q_0/2}e^{\lambda Q_T}e^{-\lambda Q_0/2}
 |\Omega_\lambda\rangle.                                               \tag{31}
\]
No measurement or dephasing of \(Q_0\) takes place. In particular a product with both powers of \(Q_0\) on the right in this same biased state need not equal (31). The interval proof starts to the left of the equality, with the original initial cost. In Euler variables, subtracting \(X d(e^\eta-1)\) and adding \(\eta\) times the initial number replaces (6) inside the interval by the cost with \(n_R\) corresponding to \(d e^\eta\). This follows pointwise from (4) and (6). Thus the relevant left interface has reservoirs \(n_L\) and \(n_R\), regardless of how the optimizing profile looks. There is no splicing assumption about the trajectory of either partner in this step.

## Reading the June proposal

[Travaglino, Calabrese, Klobas & Bertini, (3)](https://arxiv.org/pdf/2606.20445) count an ordered product \(e^{\beta Q_T} e^{-\beta Q_0}\) at a half-line. To see precisely the extra input needed to use that formula, one has the exact ordered rewriting
\[
 \operatorname{Tr}\left[
   \frac{e^{\eta Q_0}|\Omega\rangle\langle\Omega|}{Z_\eta}
   e^{\beta Q_T}e^{-\beta Q_0}\right]
 =\frac{\langle\Omega|e^{\beta Q_T}e^{(\eta-\beta)Q_0}|\Omega\rangle}
        {Z_\eta}.                                                       \tag{32}
\]
The target is the diagonal \(\eta=\beta=\lambda\). The object on the left is an asymmetric dyad. It gives exactly the same expectations as the symmetric bias for any observable commuting with \(Q_0\). This includes the bulk number-conserving local data inside each reservoir. For the condensate, the symmetric bias multiplies the constant orbital by \(e^{\eta/2}\) inside the interval before renormalization. The thermodynamic densities are \(d\) outside and \(d e^\eta\) inside. This also checks the doubled shift of the drive directly. Across the interface the dyad and the pure state can differ.

Another exact way to see the ordering issue is to use the phase family \(e^{i\theta Q_0}|\Omega_\eta\rangle\) at real \(\theta\) in the ordered product. Its finite-volume continuation to \(i\theta=\beta/2\) gives the symmetric product (31) at \(\eta=\beta\). Independence of the real phase for a limiting bulk formula alone does not justify this continuation after taking a log and a scaling limit.

Here is the discriminating comparison at the level of Euler predictions. If one applies the June rule to (32) using only its two bulk states, the input filling at the interface is selected by the **dressed** velocity of the partitioning solution, as specified after (11) and in supplemental (52) of that paper. Thus it is \(m_0\) in (22). Its (6), (9), (10) use the **bare** sign in the logarithm. In our LL conventions this prescription reads
\[
 b_{\rm J}=S\log(1-m_0+m_0e^{S a_{\rm J}}),\qquad
 a_{\rm J}=\lambda+K b_{\rm J},\qquad
 f_{\rm J}=\langle v b_{\rm J}\rangle .                                  \tag{33}
\]
Here \(a_{\rm J}=-\log y\), and we use the pseudoenergy kernel of (1), i.e. a minus sign before \(Kp\) in the pseudoenergy, with the \(2\pi\) in the integration measure throughout. This fixes a kernel convention important for translating the June equations. Their (10) as displayed lacks the measure factor in (7). One can fix it unambiguously by requiring the infinitesimal tilt at **fixed** reservoirs to give the mean current \(\langle v m_0(1-Km_0)^{-1}1\rangle\). Direct differentiation gives \(f_{\rm J}=f_{\rm fixed}\) as defined in [stationary.md](stationary.md), since the derivative of \(a_{\rm J}\) at fixed \(m_0\) dresses 1 in \(N(l_0+S a_{\rm J})\).

Consequently the extrapolation (33) differs from the interval result at sixth order, by \(+360{\cal C}\) in the derivative of (33) minus that of (20). A substitution of the bare sign **also** in the reservoir selection gives (20) identically. This distinction pertains to explicit prescriptions. It does not refute a quantum result for (3) with a different state or ordering. The earlier [Bertini et al., (58)–(64), (113)–(116) and App. E](https://arxiv.org/pdf/2306.12404) use the deformed preparation and a stationary matching argument for the sign. Such matching would prejudge the comparison here.

## A quantum identity for testing whether the ordering can matter

**Proved, finite volume.** There is a sharper way to relate the two measurements. It uses neither hydrodynamics nor an interchange of limit and analytic continuation. Work at fixed total atom number \(N_{\rm atoms}\), with the same finite interval in both observables. For real \(\theta,\lambda\) let
\[
 \begin{aligned}
 P(\theta,\lambda)&=\frac{\langle\Omega|
       e^{-i\theta Q_0}e^{\lambda Q_T} e^{i\theta Q_0}|\Omega\rangle}{Z_\lambda},\\
 J(\theta,\lambda)&=\langle\Omega_\lambda|
       e^{-i\theta Q_0}e^{\lambda Q_T}e^{-\lambda Q_0}
       e^{i\theta Q_0}|\Omega_\lambda\rangle .
 \end{aligned}                                                         \tag{O1}
\]
Thus \(P(0,\lambda)\) is the requested generating function divided by its initial value. \(J\) is the two-end analogue of the ordered product, in a genuine normalized state. The twist changes the phase of the initial orbital inside the interval. All local number-conserving data strictly inside either region are independent of \(\theta\). Applying the same two-bulk-state Euler rules at every phase is a separate hypothesis, tested below.

Regard the two powers \(e^{\pm i\theta Q_0}\) as a Laurent polynomial construction in \(z=e^{i\theta}\). Both powers of \(Q_0\) are bounded at fixed atom number, and exactly
\[
 J(\theta,\lambda)=P(\theta+i\lambda/2,\lambda).
\]
Near \(\lambda=0\) use the logs vanishing there. Put \(P_j=\partial_\lambda^j\log P|_0,\ J_j=\partial_\lambda^j\log J|_0\), including the bias dependence of the state, so \(P_0=J_0=0\). The chain rule gives
\[
 J_j-P_j=\sum_{a=1}^{j-1}\binom ja(i/2)^a\,\partial_\theta^a P_{j-a},
 \qquad
 \boxed{\int_0^{2\pi} J_j\,d\theta=\int_0^{2\pi}P_j\,d\theta.}          \tag{O2}
\]
For each finite system the logs are analytic near zero uniformly in real phase by compactness. This averages cumulants of phase-twisted preparations. It is different from taking the log after averaging over phases.

**Consequences with explicit hypotheses.** Divide (O2) by \(2T\). It continues to hold in any ordered limit in which the scaled coefficients converge as distributions in the phase, since distributional differentiation is continuous. In particular if the lower \(P_j/(2T)\), \(1\le j\le5\), have phase-independent leading limits in this sense, then the sixth coefficients of the two protocols have identical distributional limits whenever either exists. Even without lower-order control, the two sixth derivatives averaged over phase agree exactly before taking any limit. Hence the two numbers \(g^{(6)}(0)\) and \(f_{\rm fixed}^{(6)}(0)\), which differ by \(360{\cal C}\), **cannot both** describe the respective phase-averaged sixth derivatives. This is an ordering check that can be tested without continuation at nonzero field. At a single specified phase one can use the first identity of (O2), but it would require control of phase derivatives of the lower coefficients. Phase independence for the exact quantum limits is not assumed in our derivation of (20).

### A zero-count test at fixed real field

For \(\lambda\ne0\) write \(L_\lambda=|\lambda|/2\). Let \(z_j\) be the nonzero zeros of the Laurent polynomial \(P\) in \(z\) at this fixed field, counted with multiplicity. Then
\[
 \boxed{\quad
 \int_0^{2\pi}\log\frac{|J(\theta,\lambda)|}{P(\theta,\lambda)}
                \frac{d\theta}{2\pi}
   =\sum_{1<|z_j|<e^{L_\lambda}}
          (L_\lambda-\log |z_j|)\ \ge0 .\quad}                        \tag{O3}
\]
Indeed \(P>0\) on the unit circle and \(P(1/\bar z)=\overline{P(z)}\), so the two radii \(e^{\pm L_\lambda}\) give identical log averages. Multiply \(P\) by \(z^m\) to remove its pole of order \(m\) at zero. The polynomial has \(m\) interior zeros by the zero winding number of \(P\) on the unit circle. Factor it and use the angular average \(\log\max(b,|z_j|)\) of \(\log|b e^{i\theta}-z_j|\), obtained by the power series of \(\log(1-z)\) and continuity at equality. Interior zeros cancel the pole term, yielding (O3). Possible zeros at the outer radius give integrable logarithms and zero contribution.

If, instead, the phase averages of the log moduli divided by \(2T\) converge to the two respective predictions at **fixed field**, the annulus must contain at least
\[
 \frac{2}{|\lambda|}(f_{\rm fixed}-g)
       ={\cal C}|\lambda|^5+O(|\lambda|^6)
\]
zeros **per \(2T\)** in limiting inferior density. More precisely (O3) bounds the finite-system zero count divided by \(2T\) below by the finite-system averaged log difference divided by \(2T L_\lambda\). Thus a continuation with subextensive zero count would be incompatible with these two distinct averages. This is conditional on the two fixed-field limits, and asserts no actual zero density of the quantum gas. It illustrates why operator ordering, uniformity in phase and the order of derivatives and limits must be distinguished.
