# What does matching the discrete data buy at finite length?

**Status. Proof.** The following excess-energy identity gives a way to certify transport from a **nonreflectionless** compact optical command. The constant in the estimates does not grow exponentially with the number of poles, time or observation length. A main use here is to transfer finite, all-pole certificates to [piecewise linear waveforms](compact.md) with exactly matched discrete data.

## 1. Identity

Take an arbitrary \(L^1\cap L^2\) focusing field at an observation time. Let \(z_j\) be any finite selection of distinct simple eigenvalues with proportionality constants fixed in convention (2) of [proof.md](proof.md). Construct the reflectionless field of just these data at this time. Write \(\mathcal D=(l,r)\) for the two normalized decaying columns of the actual wave at cut \(x\), as in [transfer.md](transfer.md), and \(D\) for the corresponding reflectionless matrix. Put
\[
    H=\mathcal D D^{-1}-I,\qquad
    \Delta=\int_{\mathbb R}|q_{\rm actual}|^2-4\sum_j\eta_j .
\]
Both quantities refer to the same selected data. The matrix \(H\) depends on \(x,t,z\). The surplus \(\Delta\ge0\) is independent of the cut and conserved by NLS. It can include energy in any omitted eigenvalues.

At every cut,
\[
 \boxed{\quad
   \int_{\mathbb R}\|H(u)\|_F^2\,du
      =\int_{\mathbb R}\|\mathcal D(u)-D(u)\|_F^2\,du=\pi\Delta,\qquad
   \|H(\xi+i\eta)\|_F\le\frac{\sqrt{\Delta}}{2\sqrt\eta}
       \quad(\eta>0).\quad}                                             \tag{G1}
\]
The norm is Frobenius. This is a nonlinear comparison with the soliton field that has the **same proportionality constants**, and does not require matching the derivatives of the transmissions. For every NLS solution launched in \(L^2\) the upper-half-plane estimate and the intensity estimates below hold for all times upon evolving both fields from the prescribed data. No preservation of small error in the instantaneous complex envelope is asserted.

**Proof.** First work with the integrable field at fixed time. At each selected zero, \(D\) has rank one and its right kernel agrees with that of \(\mathcal D\). This follows from the proportionality and the known free phases. Multiplication by the adjugate of \(D\) therefore cancels each simple pole of the inverse in \(H\). The function \(H\) is bounded analytic in the upper half-plane and continuous up to the line. Indeed each column has norm at most 1 and \(D^{-1}\) is rational and bounded off neighborhoods of its poles. On the real line \(D\) is unitary and both columns of \(\mathcal D\) have norm one, since each is separately propagated from a unit vector by a unitary matrix. Thus
\[
                    \|H\|_F^2=-2\Re\operatorname{tr}H .
\]
At \(iY\), as \(Y\to\infty\), each matrix tends to the identity. The two diagonal entries are scalar transmissions of the two half-lines, with expansions \(1-M_i/(2Y)+o(1/Y)\) using the corresponding half-line intensities \(M_i\), by (R5). The off-diagonal entries of \(\mathcal D\) are \(o(1)\) by the unpaired factor estimate in §8 of the transfer proof. The inverse of \(D\) is \(I+O(1/Y)\). Thus
\[
                 -2Y\Re\operatorname{tr}H(iY)\longrightarrow\Delta .
\]
The Poisson formula for the bounded harmonic trace, multiplication by \(Y\) and monotone convergence of \(Y^2/(u^2+Y^2)\) give the integral in (G1). This also proves the nonnegativity. For evaluation inside use the Cauchy integral of \(H\) against \(1/(2\pi i(u-z))\). For detail, first apply the residue theorem with the extra bounded analytic factor \(iR/(u+iR)\), letting the upper semicircle close at infinity for each \(R>0\), then let \(R\to\infty\) by Cauchy–Schwarz. The squared integral of \(|u-z|^{-1}\) on the line is \(\pi/\eta\). This proves (G1).

## 2. Intensity consequences

Define the soliton boundary quantity and the left integrated intensities by
\[
 J(x,t)=\frac1\pi\int_\mathbb R |D_{21}(x,t,u)|^2\,du,\qquad
 M_1^{a,s}=\int_{-\infty}^x|q_{\rm actual,soliton}(v,t)|^2\,dv .
\]
Here \(M_i^a,M_i^s\) distinguish the actual and soliton intensities, with \(i=2\) for the complementary right piece. At each cut one has
\[
  -2\sqrt{2J\Delta}\ \le\ M_1^a-M_1^s\
               \le \Delta+2\sqrt{2J\Delta},\qquad
  J\le\min(M_1^s,M_2^s).                                               \tag{G2}
\]
In fact, denoting \(\delta=\mathcal D-D\), equality of the real-axis first-column norms gives there
\[
  -2\Re H_{11}
    =\|\delta e_1\|^2
       +2\Re\big(\delta_{21}\overline{D_{21}}-
                         \delta_{12}\overline{D_{12}}\big).
\]
The two entries of \(D\) off diagonal have equal modulus on the real axis, and are square integrable by rational decay. The right side is integrable by (G1). Apply Poisson to the left side and use the expansion as above, now by dominated convergence. Its integral divided by \(\pi\) is \(M_1^a-M_1^s\). Cauchy–Schwarz gives (G2). The last inequality follows from
\(\int\|(D-I)e_i\|^2=\pi M_i^s\), again by Poisson applied to \(2-2\Re D_{ii}\). For an interval subtract the bounds on its ends. Thus subextensive \(\Delta\) with \(O(L)\) soliton energy gives \(o(L)\) intensity-integral changes, **uniformly in space and time**. At finite size the actual \(J\) can be much smaller than the total soliton energy.

## 3. Spectra of a finite cut

Let \(T_s(z),T_a(z)\) be the normalized spatial transfers of a finite cut with endpoints \(x,y\). Then exactly
\[
         T_a(I+H_x)=(I+H_y)T_s .                                      \tag{G3}
\]
This follows from the fundamental solutions \(D\exp(-izx\sigma_3)\) and \(\mathcal D\exp(-izx\sigma_3)\), first away from selected poles, then by analyticity. At \(\eta>0\), set \(d=\sqrt{\Delta/(4\eta)}\). For \(d<1\), the norm bound in (G1) gives
\[
  |a_a-a_s|\le \frac{2d}{1-d}\|T_s\|_2 .                              \tag{G4}
\]
Here the coefficient \(a\) is the ordinary 11 entry and the matrix norm is spectral. Thus on a chosen circle, if the right side is strictly less than \(|a_s|\), the two actual disk counts are identical by Rouché. For example with \(d\le.02\) throughout one may use a norm-to-entry ratio less than 24. The tests can be executed entirely on the reference soliton and the scalar \(\Delta\). In particular they bound the ordinary measurement at a later time without numerically simulating even one step.

**Passage to solutions.** For smooth rapidly decreasing data the kernel relation persists in the full frame with \(e^{-i(zx+2z^2t)\sigma_3}\) by the Lax pair, and mass and \(a_\infty\) are conserved. For \(L^2\) launch data approximate by such solutions. The convergence of the normalized columns is locally uniform in the open half-plane at every fixed observation, by §8 of [transfer.md](transfer.md), and the half-line masses converge by \(L^2\) continuity. Disks about the simple selected roots have exactly one converging simple root each by Rouché. The normings converge by taking a ratio at any nonzero component of the right column at launch. The reference matrices for these selected data converge by the finite formulas and simplicity. Their off-diagonal entries on the real axis decay uniformly as \(O(1/(1+|u|))\) for this fixed number of poles by the product representation (10), giving convergence of \(J\). These facts pass (G1)'s interior bound, (G2) and (G3)–(G4) to the solution. At removable poles use the maximum principle on small circles. This proves the claims for arbitrary finite times, with no time dependence in the constants.

## 4. A macroscopic corollary

**Proved.** With any ideal gas sequence for which the input column conditions (R2) of [transfer.md](transfer.md) hold, one can keep the discrete data of the gas and add arbitrary scattering data of excess energy \(o(L)\), provided the selected eigenvalues remain simple and the proportionality constants prescribed. The result still has the measured macroscopic spectra and transport of the gas. This allows unselected bound states as well.

Indeed \(a_\infty/B\) is contractive upstairs by dividing out the finite Blaschke product. Its negative log has the budget (R5) with \(E=\Delta\), by the same expansion and supermean argument. Thus it costs \(o(L)\) in area on any fixed compact, giving the second condition of (R2). By (G1), the actual column norms are at most \(1+\sqrt{\Delta/(4\eta)}\) times the corresponding ideal ones. The log cost on a compact is \(O(\log(2+L))\). This proves the lower-bound version of the remaining column conditions of (R2). The first condition follows by the definition of \(\Delta\). Apply the transfer theorem. This argument needs no estimate of closeness in launch waveform or rate of decay of the relative surplus.

