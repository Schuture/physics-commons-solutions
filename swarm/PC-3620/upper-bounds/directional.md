# Testing a single pair of directions

**Proved.** In the three-dimensional problems, a fixed open ball centered at even one point on the sphere of backscattering vectors, if missing from the Fourier support, improves the exponent from \(5/3\) to \(12/7\) up to logarithms. Arbitrary slow frequencies and arbitrary backscattering vectors elsewhere are allowed. The ball can also shrink with contrast. This result uses the angular transport estimate and two different scales in the counting argument. The larger scale on the other sectors prevents many exceptional states elsewhere from dominating the count in the test directions.

## 1. Bound [proved]

In the normalized variables of (1), use \(D(q),k(D)\) from (T0) in [the transport proof](transport.md) and \(\ell=\log_2(2/e)\). For any unit vector \(n\), \(0<H\le1\), define
\[
    N_n(H)=\left(1+\sum_{|q-2n|<H}|V_q|^2 k(D(q))^2\right)^{1/2}.
\]
Then
\[
    w\le 2^{1520}\ell^{48}
       \left(e^{12/7}H^{-13/7}+e^2 N_n(H)H^{-2}\right).          \tag{D1}
\]
For example, if \(w\ge e^{5/3+o(1)}\) along a sequence \(e\to0\), for every fixed \(0<\alpha<1/39\) every ball of radius \(e^\alpha\) centered at \(2n\) must eventually meet the Fourier support. More quantitatively, the sum of \(|V_q|^2\) on each such ball must be at least \(e^{4\alpha+o(1)}\), with the error in the exponent independent of \(n\). Indeed the first term becomes negligible and \(k(D)\le 2e^{-1/3}\). The 1 in \(N_n(H)^2\) is also negligible here.

Use the two scales
\[
 t=2^{1500}\ell^{48}(e^{12/7}H^{-13/7}+e^2 N_n(H) H^{-2}),
       \qquad B=(Ht)^{5/6}.
\]
We can assume \(t<2^{610}e^{5/3}\) by (R1). It follows that
\[
 e<2^{-18000},\quad H>e^{1/39},\quad
 t<e^{8/5},\quad t<B<e,\quad B^{1/5}<H .                       \tag{D2}
\]
In fact \(2^{890}\ell^{48} e^{1/21}< H^{13/7}\). In particular \(t<H^5\). The budgets we will use are
\[
 \begin{split}
     e^2 B^{-1/5} = e^2 B/(tH)
            &\le 2^{-1500}\ell^{-48} H^2 t,\\
      e^2 N_n(H)&\le 2^{-1500}\ell^{-48} H^2 t,\qquad
      e/\sqrt t \le 2^{-750}\ell^{-24}\sqrt{t/B}.
 \end{split}                                                    \tag{D3}
\]
The first line uses \(B^{-1/5}=(Ht)^{-1/6}\), by raising the lower bound on \(t\) to \(7/6\). The last inequality follows from that first line.

## 2. Choice of sectors [proved]

Use §1 of the main proof and in addition choose two **test sectors**, cutting them out first. On the sphere these are the caps
\[
                    |\omega\mp n|<b,\qquad
                 b\ \text{uniform on }[H/256,H/128],
\]
independently of the translated angular grid. Cut the rest of the sphere into the old cubes with these two caps removed. Call all the latter sectors the remainder. At most \(2^{28}\) labels are needed. The test references are \(\pm n\), the rest use the old fixed references. All pair axes are fixed as in the main proof. The test pair itself uses axis \(n\).

Here are the geometric modifications in using the earlier proofs. The spherical distance to a cap boundary is measured by chord length. A displacement of size \(s\) in a transverse chart near the sectors moves a direction by at most \(2s\). For membership in a cap to change, the random radius has to be within \(2s\) of the chord length to its center. This event has probability at most \(2^{10}s/H\) for one cap and one sign. Thus the probability estimate \(2^{18}s/h\) in the transport proof holds for the coarse target with \(h=H\), including the previous cube boundaries. This also applies to a pair of labels in the same sign. All the conclusions through (T9) hold with \(H\) in place of the coarse value of \(h\), that is, the squared and first bounds for coarse targets have the extra factor \(1/H\). Indeed §§1–4 there use only the stated probability for the target, independently of the second grid. In the coarse closure take the supremum at \(h=H\) with the factor \(H\) inside the square as for a cube target. In (T9) Cauchy–Schwarz multiplies two bounds with factor \(1/\sqrt H\).

For fixed sectors the area estimate at mismatches in (S18) is still available. Each new edge is a plane section \(\omega\cdot(\pm n)=1-b^2/2\). A mismatch due to the physical direction moving a chord distance at most \(2m'\) thus costs at most \(8\pi m'\) in area per new edge by integration of spherical slabs. Including the other six faces is still within \(2^{14}m'\). This also covers the \(O(t^2)\) free leakage count in (S21). The two test sectors use the same chart in their individual counts, up to axial reversal. The area of each cap is \(\pi b^2\), and the transverse projection is at least half that. By (P5) just these two sectors have cylindrical trial count at least \(2^{-16}H^2 t\).

## 3. Three estimates on pairs [proved]

On the physical sector \(i\) use \(\mathscr D_i(s)=|C_i|+s\), and on its cylinder use \(D_i(s)=|L_i|+s\) as in the main proof. We first prove the following bounds for
\[
             eD_i(s)^{-1/2}M_i^* V M_j D_j(s)^{-1/2}.
\]
The tail in each case has norm at most \(4e/\sqrt s\). The rest splits as in (R2), with expected squared and first costs each bounded by \(2^{500}\ell^{24}\) times the entry in the last column.
 
| Pair | \(s\) | Bound before the common factor |
| --- | --- | --- |
| Both test | \(t\) | \(e^2 N_n(H)\) |
| One test, one remainder | \(t\) | \(e^2/H\) |
| Both remainder, distinct | \(B\) | \(e^2 B^{-1/5}\) |

The same-sign cases follow immediately from (T9) with the factor \(1/H\) and (D2), since the test pair has opposite signs. In all remaining cases use (R4) on each pair of spectral windows of maximum width \(\lambda_0\ge s\) with duration \(T=1/(4\lambda_0)\). In particular \(T\le T_0\) of (T1).

**Both test.** It suffices by adjunction to consider output near \(n\). The two transverse sets have radii at most \(H/128\), so the chord vector between their graph directions is within \(H/64\) of \(2n\). For the mask \(|q-2n|\ge H\), the detuning \(|\Delta|\) is at least \(H/2\). The instantaneous second norm on this pair is at most \(4H\) by its transverse area. Thus (T12) directly gives an endpoint term of second norm at most 16 and an integrated term of first norm at most \(2^8 e T\) by (P4). By (R4) their weighted costs are at most \(2^{20}e^2\), using \(\lambda_0<2\).

On the complementary mask use §6 of the transport proof with \(N_n(H)\) for \(N\), since \(t\ge e^2 N_n(H)\). The change in coarse endpoint cost from (T1) is covered by the fine cost on every contributing band. Indeed in \(|p+p'|\) the sector-restricted signal vanishes for \(\phi>H\), by the lower edge of the cutoff \(\chi_\phi\). These bands can be omitted before the comparison. For \(\phi\le H\) the bound \(1/H\) is no larger than \(1/\phi\). This gives the first row by the sums of §7 there.

**One test.** Use the bottom scale \(\phi_0=\sqrt t\). The bottom costs at most \(2^9 e^2\) in weighted square by the area estimate of §6.2 there, with \(\nu\le1\). On any nonbottom band we have instead of (T10) the squared estimate
\[
   \mathbb E\|Q_i Y^{a'}(S)[X] Q_j\|_2^2
         \le 2^{160} S\min(1,\phi/H).                            \tag{D4}
\]
Indeed a candidate pair of squares in the proof of that estimate has centers within \(2a'\) of the two sector sets and with \(|p_*+p'_*|\le 3\phi\). The corresponding two graph directions are within \(6\phi\) of being antipodes, for opposite signs. One is within \(4a'\) of its test cap and the other is within \(4a'\) of a sector outside the opposite test cap. Thus the radius \(b\) must be within \(8\phi\) of the chord distance of the test-side center's direction to its test pole. The probability is at most \(2^{12}\phi/H\). The centers, axes, masses and candidate pairs before this further selection are independent of \(b\), and the contour estimate uses all translations of an eligible pair. Therefore we can multiply the squared bound obtained from (S12) and the area sum by this probability, proving (D4).

The cost of each endpoint error in the comparison (S15) in expected square is at most \(2^{530}\ell^{16}e^2 S/\min(\phi,H)\). With (D4), the expected first cost per split of half-length \(S\) is at most \(2^{350}\ell^8 e S/\sqrt H\). The direct bound at lengths below one is again \(2^{10}e S^2\). Sum over at most \(4\ell\) levels, use (R4) and sum over at most \((4\ell)^3\) choices of band and windows. The stated row follows, even using the triangle inequality on roots of squared costs. No restriction on the backscattering coefficients was used for this row.

**Both remainder.** Take \(\phi_0=B^{2/5}\) for opposite signs. The weighted squared bound from the bottom is at most \(2^9 e^2\phi_0^2/B=2^9 e^2 B^{-1/5}\). For every nonbottom band use (T10) and the same endpoint bound as in the preceding case. Now
\[
                 1/\sqrt{\min(\phi,H)}\le B^{-1/5}
\]
by (D2). Thus every weighted first cost is at most \(2^{362}\ell^9 e^2 B^{-1/5}\) by the argument of (T13), and every squared cost at most \(2^{140}e^2\). This proves the last row.

## 4. Passing to physical sectors [proved]

Use the estimates (S17)–(S19) and §11 of the main proof for each pair, with the scales \(s\) of the table, **on both sides of that pair**. In the diagonal chart comparison use threshold \(2^{-80}\ell^{-2}\). The integrated rank cost is at most \(2^{264}\ell^{14}e^2\) each time before summing windows, by (D3). Thus the graph maps have norm at most \(2^{10}\) each modulo rank costing \(2^{265}\ell^{15}e^2\). The trial count of §2 survives with loss at most \(2(2^{22}t^2+2^{264}\ell^{14}e^2)\), by the argument of (S21) applied only to the two test sectors. It follows that \(C_{\rm test}\), meaning the **diagonal** sum of their two compressions \(C_i\), has expected integrated count at least \(2^{-17}H^2t\) in \((-16t,16t)\). Here \(t/H^2\le e^{8/5-2/39}\) and (D3) bound the losses.

Let \(\kappa=\sqrt{t/B}\). In cross truncation use threshold \(2^{-110}\) for the first and third rows, \(2^{-110}\kappa\) for the middle row. The tails and small terms of (S18) fit within half the threshold by (D3). The squared-cost multiplier in rank truncation for the middle row is at most \(2^{226}B/t\), the first-cost multiplier at most \(2^{113}\sqrt{B/t}\). The other rows have the same bounds without the \(B/t\) dependence. Thus the weighted physical cross terms, after the graph map replacements, have norm at most \(2^{-90}\), or \(2^{-90}\kappa\) in the middle row, modulo rank costing in expectation at most
\[
         2^{740}\ell^{24}
                  \left(e^2 N_n(H)+e^2 B^{-1/5}+ e^2 B/(t H)\right)
\]
per pair. This follows by adding the costs of the three substitutions as in the proof of (R26). The numbers include the chart errors in (S18).

On the test sectors use the final weight \(\mathscr D_i(16t)\), and on the remainder use \(\mathscr D_i(16B)\). Since the initial weights on the middle row both used \(t\), these replacements are by contractions on both sides for all rows. Write \(\mathscr D\) for this diagonal operator, \(C_0=\bigoplus_i C_i\). Put
\[
    K=\mathscr D^{-1/2}(C-C_0)\mathscr D^{-1/2}=K_0+K_r .
\]
After summing the at most \(2^{56}\) ordered pairs and using (D3),
\[
 \begin{split}
    &\|K_0\|\le 2^{-30},\qquad
      \|(K_0)_{\rm test,rem}\|,\ \|(K_0)_{\rm rem,test}\|
                      \le 2^{-30}\kappa,\\
    &\mathbb E\,\mathcal T(\operatorname{rank} K_r)
                                   \le 2^{-20}H^2t .
 \end{split}                                                       \tag{D5}
\]

## 5. A count with two weights [proved]

Set \(u=16t,\ v=16B\). On each fibre,
\[
 \operatorname{rank}{\bf1}_{(-4u,4u)}(C)
       \ge \operatorname{rank}{\bf1}_{(-u,u)}(C_{\rm test})
                                      -\operatorname{rank} K_r .    \tag{D6}
\]
Otherwise choose a unit vector \(x\) in the indicated diagonal test window orthogonal to the window for \(C\), such that the inverse \(y\) of \(C\) applied to \(x\) off that window satisfies \(K_r\mathscr D^{1/2}y=0\). The codimension argument of (P17) gives this choice, and \(\|y\|\le 1/(4u)\). With indices \(a\) for test and \(b\) for remainder put
\[
   Y_a=\sqrt u\|(\mathscr D^{1/2}y)_a\|,\qquad
   Y_b=(u/\sqrt v)\|(\mathscr D^{1/2}y)_b\|.
\]
In each group the norm of \(\mathscr D^{1/2}y\) is at most that of \(\mathscr D^{-1/2}C_0 y\) plus \(\sqrt u\) or \(\sqrt v\) times the norm of \(y\) there. Use \(C_0 y=x-\mathscr D^{1/2}K_0\mathscr D^{1/2}y\), (D5) and \(\kappa=\sqrt{u/v}\) to get
\[
       Y_a\le5/4+2^{-30}(Y_a+Y_b),\qquad
       Y_b\le1/4+2^{-30}(Y_a+Y_b).
\]
Thus \(Y_a+Y_b\le2\). But then
\[
    1=|\langle x,Cy\rangle|\le1/4+2^{-30}\sqrt2(Y_a+Y_b)<1 ,
\]
using \(\|C_0 x\|<u\) and \(\|\mathscr D^{1/2}x\|\le\sqrt{2u}\). This proves (D6).

The integrated expectation in (D6) is strictly positive by (D5) and the count in §4. As previously (S3), (1) yield \(w\le2^{10}t\). This proves (D1).

## 6. Checks and scope

**Numerical.** The script check_directional.py with stored output tests the opposite cap geometry, the two-weight count and singular-value estimates, and the scale balances. The contour, transport, graph map and physical compression checks for the earlier results also apply here.

**Heuristic / limitations.** Counting with just one weight throughout would charge exceptional interactions in the remainder at the smallest scale. Here the term \(e^2 B^{-1/5}\) comes from use of a larger weight there, balanced against \(e^2B/(tH)\) to control the coupling into the remainder. The estimate leaves open what happens if the medium can generate an effective resonant interaction in every cap.

**Sources.** This uses the proofs linked in [NOTES.md](NOTES.md), with no additional published theorem.

## 7. A test on slow directions [proved]

There is also a local form of (F1). For \(e\le r\le1\) set
\[
 M_n(H,r)=H^{-1}+
   \sum_{\substack{0<|q|\le H\\|n\cdot q|\le 2H |q|}}
               |V_q|^2\min(|q|/r^2,1/|q|).
\]
Then, with \(M=M_n(H,r)\),
\[
    w\le 2^{1700}\ell^{60}\left(
        e^{12/7}H^{-13/7}+ H^{-2}(e r+e^2\sqrt M)\right).         \tag{D7}
\]
In particular a fixed missing neighborhood of the tangent plane among the slow transfer directions also suffices for \(12/7\) up to logarithms, even if there are backscattering transfers in all directions. For example this applies if for some \(n\) all sufficiently slow nonzero transfers have \(|n\cdot q|\ge c|q|\) with fixed \(c>0\), by taking \(H<c/2\) sufficiently small.

It suffices to show (D7) with exponent 1590 instead of 1700 on the constant 2 when \(r\ge2^{80}\ell^2 e\). Indeed one can increase \(r\) to this value, using monotonicity of \(M\) and paying the factor \(2^{80}\ell^2\) in the term \(er\). In this intermediate assertion use \(\ell^{54}\) instead of \(\ell^{60}\). If \(2^{80}\ell^2 e>1\), (D7) already follows from (1). Take \(t\) as in §1 with coefficient \(2^{1570}\ell^{54}\) and \(e^2 N_n(H)\) replaced by \(e r+e^2\sqrt M\). As in (D2) we can assume \(t<2^{610}e^{5/3}\), so (D2)–(D3) hold with the same replacement in (D3), and \(r<2^{-960}H^2 e^{2/3}\). Use the same two caps and the same \(B\). It is enough to replace the first row of the table in §3 by bounds with common factor \(2^{600}\ell^{32}\) times \(e r+e^2\sqrt M\). The two other rows and the counting argument work unchanged with this larger cost bound. For example, in (D5) one may replace the factor \(2^{740}\ell^{24}\) in the rank costs by \(2^{850}\ell^{32}\).

The first row concerns just the two test sectors, on which we use cylinder axis \(n\) and signs \(+,-\), transverse radius at most \(H/128\). The proof below gives the modifications of [the frequency argument](frequency.md). A useful distinction here is between a cost \(1/\phi\) at an endpoint of the time integral and a cost that grows like \(\sqrt S\). The former can be tolerated at all angular scales \(\phi\), using the area on the opposite-sign signal for small \(S\).

### 7.1. A bounded split for one sign

Use coordinates \(q=(u,v)\) with \(v=n\cdot q\). Write \(F_a(x)=(1-|x|/a)_+\), \(J_a=2F_{2a}-F_a\) and \(L_a(u)=J_a(u_1)J_a(u_2)\). The multiplier \(J_a\) is 1 for \(|x|\le a\), 0 for \(|x|\ge 2a\), and in \([0,1]\). Its operator norm on bounded media is at most 3 by the translation proof of (F4). In the **single-sign potentials only**, multiply the coefficients by \(L_{H/64}(u)\). This gives the exact potential after compression to a test cap, since both endpoints there have \(|p|\le H/128\). Its transfers have \(|u|\le\sqrt2 H/32\).

From this truncated potential take out the groups \(V_R\) with the additional masks
\[
              (L_R(u)-L_{R/2}(u)) J_{H R/2}(v),
         \qquad R=2^j r,\quad j\ge1
\]
up to the first \(R\ge H\). These masks are nonnegative and their sum is at most one. Use \(V_s\) for the residual background and write \(U^s\) for the interaction representation on the test sector with this background. Its sup norm as a potential is at most \(2^{15}\ell\) since there are at most \(2\ell\) masks. Each nonempty \(R\) group has
\[
       R/2\le |u|\le3R,\quad R<H/16,\quad |v|\le H R,
       \qquad |q|\le H,\quad |v|\le2H|q|.                       \tag{D8}
\]
The strict upper bound on \(R\) uses the support of \(L_{H/64}\) in maximum norm. For the residual, if \(|u|>3r\) and the coefficient is nonzero, then \(|v|\ge H|u|/6\), since otherwise \(L_r(u)=0\) and every contributing axial cutoff is one, since \(R\ge |u|/(2\sqrt2)\). Thus we may split this residual, **only for free integrals**, into normal entries with \(|v|\ge H|u|/6\) and the remaining, tangential entries with \(|u|\le3r\). No sup bound for the last two groups separately is used.

On the raw transverse disk \(|p|\le H/16\), all normal entries satisfy
\[
              |v-\sigma(d(p+u)-d(p))|\ge H|u|/16
                   \quad (p,p+u\text{ in the disk}).             \tag{D9}
\]
Indeed the gradient there has length at most \(H/15\). The disk includes all intermediate points needed for two-step products with external endpoints in the test sector, by the transverse support above. We also use (R9) with centers restricted to \(|\alpha|\le H/32\), \(h=2^{-32}R\) for the group \(V_R\) or \(h=2^{-24}\phi\) on an opposite band with \(r\le\phi\le H\). This retains the isometry on each test cap. The same (D9) holds everywhere on each extended plane with \(d_\alpha\) in place of \(d\). Indeed
\[
 |\nabla d_\alpha|\le |\nabla d(\alpha)|+7\cdot192h\le H/15 .
\]

### 7.2. Local commutators and comparison of the background unitaries

We claim for \(S=|I|\le r^{-2}\) that the extension with \(V_s\) satisfies
\[
    \left(\mathbb E\|\mathcal U_I^s J_i-J_i U_I^s\|_2^2\right)^{1/2}
        \le 2^{150}\ell^3 e\big(\sqrt{S M}+1/\phi'\big),        \tag{D10}
\]
where \(\phi'=R\) or \(\phi\) in the two cases of §7.1. Here \(J_i\) denotes the window map of (R9), distinct from the one-dimensional frequency mask \(J_a(x)\). We include details since the normal frequencies can be arbitrarily close to zero.

Group each part of \(V_s\) in transverse lengths starting at \(r^2\), then doubling, with smaller transfers included in the first group. Call the group width \(Q\) and let \(\nu_Q\) be the root square mass. For \(1\le S\le r^{-2}\), write \(\widetilde Q=\max(Q,1/S)\). For free integrated groups on the raw disk or in the expected trace per period on the extensions, use
\[
  \|X_Q\|_2\le 2^{16} A_Q/\widetilde Q,\qquad
   A_Q=
  \begin{cases}
      \nu_Q &\text{normal},\\
      \sqrt{S\widetilde Q}\,\nu_Q &\text{tangential}.
  \end{cases}                                                   \tag{D11}
\]
In the normal case use (D9) and the volume bound \(2^{10} H^2\) for the transverse integration, valid also for the period sums over the restricted centers. This gives (D11) for \(Q>1/S\). For \(Q\le1/S\) the length bound suffices. In the tangential case this is the usual slope estimate (S8) or (R12). For **either** type the latter slope estimate \(2^{16}\sqrt{S/\widetilde Q}\nu_Q\) is also available. We have \(A_Q\le 16\sqrt M\). For tangential \(Q>1/S\) this follows from \(|u|\le3r,\ |u|\le|q|\le 2|u|\), so \(\min(|q|/r^2,1/|q|)\ge Q/(128r^2)\) on the group. The same estimates (D11) with tangential convention apply on the actual raw disk to a signal group \(V_R\) when \(S\le R^{-2}\), including extra transfer masks. Use its actual root square mass \(\nu_R\) and \(\widetilde R=\max(R,1/S)\). In that case \(A_R\le16\sqrt M\), by (D8) and \(\nu_R^2/R\le 4M\).

For free commutators within an interval of length \(S\), the estimates of (F6) apply with the two size factors \(\sqrt{S/\widetilde Q}\nu_Q\) and \(\sqrt{S/\widetilde R}\nu_R\) there each replaced by the respective \(A_Q/\widetilde Q,\ A_R/\widetilde R\) here (using \(R\) also for a second residual group). For clarity, the analytic estimate on the actual disk uses the circle radii \(2^{-14}/(1+S Q)\) for entries with \(|u|\le3Q\). The change in detuning is at most \(1/(16S)\), so the integral bounds \(2S,3/|\Delta|\) in terms of the real detuning preserve (D11) with constant \(2^{22}\) for the coefficient of degree zero, and an additional \((2^{14}(1+S Q))^j\) at degree \(j\). The derivatives in (R12) on extensions have factors \(2^{40}(1+S Q)\) and \(2^{70}((1+S Q)^2+(1+S Q)/h)\) multiplying \(A_Q/\widetilde Q\), by the same real-integral estimate. Thus the expansion as in (R13) or the raw-disk Taylor expansion gives for a pair before the cap restriction
\[
  2^{165}\min(1,Q+R+SQR)
          \frac{A_Q A_R}{\widetilde Q\widetilde R}
     \le 2^{175} S M                                             \tag{D12}
\]
as a first-norm bound. For the Taylor case one may use direct products for \(Q+R+SQR\ge2^{-20}\). Otherwise the geometric expansion ratio is at most \(3\cdot2^{14}(1+SQ)R\le1/4\), and likewise with the groups exchanged. The frame errors still cost the factor \(Q+R\). The last inequality uses \(Q+R+SQR\le3S\widetilde Q\widetilde R\). The cap-boundary errors use the ordinary slope estimates for both groups and probability \(2^{18}\min(3Q,3R)/H\), hence cost at most \(2^{65}S/H\) as in (F6). In total the expected commutator is bounded by \(2^{185}\ell^2 S M\), on summing the at most \(8\ell\) groups per factor. This works for two residual integrals, or a residual integral and one signal group on its short time range.

The first recursion of §4 of the main proof therefore bounds the expected first-norm error of the residual unitary from its free-integral exponential by \(2^{190}\ell^3 e^2 S M\), including the analogous result per period. The direct bound for lengths at most one is \(2^{48}\ell^2 e^2 S^2\) by the sup bound for \(V_s\) and the trace mass. In (R17) we now have the squared comparison bound
\[
                   2^{125}\ell^2(S M+1/(\phi')^2).              \tag{D13}
\]
Indeed each normal group in (D11) gains the factor \(\min(1,3Q/h)\) in second norm up to \(2^5\), using the window difference for \(|u|\le h\) and direct estimates otherwise. Its cost is thus at most \(2^{23}\nu_Q/h\). For a tangential group use instead \(\sqrt{S/\widetilde Q}\nu_Q\) with this same gain. The square is bounded up to \(2^{110}\) by \(S M\), since \(h\ge2^{-32}r\) and \(Q\nu_Q^2/r^2\le128 M\). This last bound includes \(Q=r^2\) by \(M\ge1\). For the terms where a transfer crosses a cap edge use the unrestricted slope estimate and probability \(2^{18}|u|/H\), giving squared cost at most \(2^{60}S/H\) directly after summing entries. This proves (D13) by the triangle inequality. The direct short bound covers \(S<1\). The window restriction (R16) and the proof of (R18) with one interval now prove (D10). In particular the extra \(1/\phi'\) term has **no time factor**.

### 7.3. Restoring the removed groups and estimating the opposite pair

On a single test sector, conjugate the signal given by a removed group \(V_R\) with the residual dynamics as in §5 of the frequency proof. We have the following splitting for all \(S\le r^{-2}\):
\[
       Y^s(S)[V_R]=Y_2+Y_1,\qquad
       \mathbb E\|Y_2\|_2^2\le 2^{160} S M,\quad
       \mathbb E\|Y_1\|_1\le 2^{270}\ell^6 e S M .              \tag{D14}
\]
Here the notation includes both frame multipliers and the test sector restriction. At lengths \(S\le L=R^{-2}\), the second recursion of §4 of the main proof with (D12) gives a first cost at most \(2^{210}\ell^4 e S M\) for the difference from the free integral. In that recursion the residual unitary error has expected square at most \(2^{191}\ell^3 e^2 S M\), and the free signal costs at most \(2^{36} S M\) in squared norm by the slope estimate and (D8). At lengths below one the direct first bound \(2^{32}\ell e S^2\) suffices. At \(S>L\), use the averaging identity (F11) and this short estimate to work instead with the freely averaged signal \(m_L(\Delta)V_R\), with the same frames. The endpoint and replacement costs are at most \(2^{40}L M\) in expected square and \(2^{214}\ell^4 e S M\) in expected first norm, as in that identity.

Use the extended evolutions of \(V_s\) with \(h=2^{-32}R\). The contour estimate (F12) and its mass sum give for the extended integral at duration \(s'\)
\[
  \left(\mathbb E\|\mathcal Y(s')\|_2^2\right)^{1/2}
            \le 2^{76}\nu_R\min\big(\sqrt{s'/R},\,s'\sqrt R\big).
                                                                    \tag{D15}
\]
To check this, the change in \(\Delta\) on the windows is at most \(32\cdot 3R\cdot 2h\), the slope for the mass integral is at least \(R/2\), and the velocity difference on a contributing pair is at least \(R/4\) at the centers. The contour derivative of the potential part costs at most \(2^{28}\ell e\le R/64\). Thus the constants of (F12) suffice. The summed mass is at most \(2^{16}R\nu_R^2\) as in (F12), including the weight \(\min(1,R^2/|\Delta_0|)^2\). The second term in (D15) follows also by the same mass bound directly on the instantaneous averaged signal. The controls on the restrictions before translating the windows are those of (R19).

In the comparison by (S15) or (R22), multiply (D10) and (D15) on a half-length \(s'\). The first summand \(\sqrt{s'M}\) in (D10) uses \(\sqrt{s'/R}\) in (D15). The second summand \(1/R\) uses \(s'\sqrt R\). Both cost at most \(2^{230}\ell^3 e s'M\), using \(\nu_R/\sqrt R\le 2\sqrt M\). Sum the levels, with the same direct short bound as before, proving (D14).

Sum (D14) over the at most \(2\ell\) removed groups. By the relative-unitary recursion (F15) this gives on the actual sectors
\[
      \mathbb E\|U_I-U_I^s\|_2^2
               \le 2^{320}\ell^{12} e^2 S M .                  \tag{D16}
\]
In detail, the summed signal bounds have constants \(2^{162}\ell^2\) and \(2^{271}\ell^7\). The scalar iteration for the coefficient of \(e^2 S M\) in the expected first-norm remainder has increment bounded by \(2^{84}\ell\sqrt z+2^{273}\ell^7\) at value \(z\), so the increment of \(\sqrt z\) is at most \(2^{139}\ell^4\). Start from \(2^{48}\ell^2\) on lengths below one, and sum at most \(4\ell\) levels.

Finally use the opposite-sign proof of (F3), bottom \(\phi_0=r\) with \(r^2 S\le1\), then (R20) on all nonempty higher bands (necessarily \(\phi\le H\)). For the contour estimates the extended generator uses \(V_s\), whose sup bound costs at most \(2^{28}\ell e\) in the derivative, covered by \(\phi/64\). The signal still uses all of \(V\). At each split multiply (D10) plus the root of (D16) by \(2^{65}\min(\sqrt{s'},s'\phi)\). This is at most \(2^{228}\ell^6 e s'\sqrt M\), before summing the two endpoints. In particular the term \(1/\phi\) uses \(s'\phi\). Thus we get (F3) with squared and first bounds \(2^{180}\ell^6 S\) and \(2^{300}\ell^{12} e S\sqrt M\), respectively. With time \(\min(r^{-2},1/(4\lambda_0))\) in (R4), exactly as in §8 of the frequency proof this gives the required test pair bound since \(t\ge e r\). This completes (D7).

**Numerical.** See check_tangent.py and its output for the masks, the lower detuning, the normal and tangential estimates in (D11)–(D13), the two products for (D15) and the opposite-sign product. The integration identities were also tested in check_frequency.py. The references remain those in §6 above.

**Heuristic / limitation.** Both directional tests can be passed by distributing power in many directions at the relevant two radii. Neither test establishes sufficiency for gap formation.
