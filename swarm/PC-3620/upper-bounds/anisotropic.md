# A 3D directional test using a plane of slow Fourier vectors

**Proved.** Let the dimension be three, scalar or Maxwell. If all sufficiently short Fourier vectors of the medium lie in a plane through zero, the upper power improves to \(12/7\) up to logarithms. The estimate allows a quantitative deviation from the plane and leaves all the longer vectors unrestricted. A full plane of slow vectors can meet the tangent plane of *every* direction. Thus the test for a missing tangent plane in [directional.md](directional.md) would not in general detect this situation.

## 1. Statement and strategy [proved]

Use the coordinates, \(e\) and Fourier conventions of (1) in [NOTES.md](NOTES.md), and let \(\ell=\log_2(2/e)\). For any unit vector \(a\) and \(0<H\le 2^{-60}\), put
\[
       m=\sum_{0<|q|\le H} |V_q|^2\,\frac{|q\cdot a|}{|q|}.
\]
For the relative width of the gap we have
\[
       w\le 2^{2200}\ell^{80}
         \left(e^{12/7}H^{-13/7}
                    +e^{5/3} m^{1/12} H^{-2}\right).              \tag{G1}
\]
In particular for fixed \(H\), \(m=O(e^{4/7})\) suffices for the \(12/7\) estimate. Conversely, widths \(w\ge e^{5/3+o(1)}\) force \(m\ge e^{o(1)}\) uniformly in the choice of plane for each fixed \(H\).

Use the two test sectors of [directional.md](directional.md), with the axis chosen in \(a^\perp\). In a transverse chart with \(y\)-axis \(a\), slow transfers have little motion in \(y\). We prove a version of (T1) of [transport.md](transport.md) for rectangles. Near antipodes we then average in a tilted direction, keeping a longer side in \(x\) than in \(y\). The direction of the averaging is chosen to cancel the first-order variation of the velocity along the long side. All powers of 2 in this proof are loose upper estimates.

All assertions in §§2–6 are **proved**. The ingredients used below are from the three linked proofs and [uniform.md](uniform.md), whose equation numbers we retain.

## 2. Rectangular transport on one axial sign

First use the setting of (T1) with the same restriction \(e<2^{-400}\), \(0<S\le T_0=2^{-100}e^{-2}\). Denote the transverse transfer by \(u=(u_x,u_y)\). Let the target grid have widths \(h_1,h_2\) with \(0<h_2\le h_1\le1\), and independent uniform shifts in the two directions. Write \(U_\Box\) for the interaction-representation unitary of the grid-diagonal dynamics, \(U\) for that of the full sign on the disk \(D\) of (T1). Define
\[
  \nu^2=\sum_{u\ne0}|V_q|^2\,\frac{|u_y|}{|u|},
        \qquad b=\max(e^2,\nu),\qquad
  D_b=h_1^{-1}+b/h_2 .
\]
The sum ranges over the full transfers \(q=(u,v)\). We claim
\[
     \mathbb E\|U_\Box(S)-U(S)\|_2^2
                      \le 2^{720}\ell^{32} e^2 S D_b .           \tag{G2}
\]
The norms here are for the transverse trace \(\tau\). The outer disk center is independent of the target. We will use the already established (T1) on squares.

### 2.1. Short times

Write \(B\) for the sign potential with the frame on \(D\), \(o\) for off-diagonal in the target, and \(F\) for \(B^o\) in a transverse transfer group \(R\) as in §2 of the transport proof. In particular the bottom group is \(|u|\le e\), the last has \(R=1,\ R/2\le |u|\le2R\) on the disk, and there are at most \(2\ell\) groups. Use the notation \(Y,Y^0\) of (T2)–(T3). For \(S\le \min(T_0,R^{-2})\) we have
\[
 \mathbb E\|Y^0(S)[F]\|_2^2\le 2^{56} S D_b,\qquad
 \mathbb E\|Y(S)[F]-Y^0(S)[F]\|_1\le 2^{160}\ell^6 e S D_b .     \tag{G3}
\]
Separate a crossing into an \(x\) crossing and a \(y\) crossing without an \(x\) crossing. Their probabilities are at most \(|u|/h_1\) and \(|u_y|/h_2\). The squared free terms for these two masks are bounded by \(2^{54} S/h_1\) and \(2^{54} S b^2/h_2\), respectively, by the slope along \(u\) in (S8). Zero transfers in \(u\) do not contribute.

Here are details of the change in the commutator argument of (T4). At a common time scale \(1\le s\le S\), group the free integrals of \(B_I,B_K\) as there, in transverse lengths \(Q,R'\) starting at \(1/s\). Retain the original transfer mask of \(F\) on the second, with the crossing still to be imposed. Denote the two resulting matrices on \(D\) by \(X,Z\). The group \(R'\) satisfies \(R'\le4/\sqrt s\), including if it is bottom. Their second norms are at most \(2^{16}\sqrt{s/Q},2^{16}\sqrt{s/R'}\). Each of \(X^o,Z^o\) also has the two squared bounds \(2^{54}s/h_1,2^{54} s b^2/h_2\) for its two masks just proved.

For \(Q\ge R'\) put the intermediate momentum of either product of \(X,Z^o\) near the corresponding target edge, in coordinate \(j=1,2\), within \(R'\). The expected square on \(X\) gains \(2R'/h_j\) by independence. Cauchy–Schwarz on the two factors thus gives
\[
        \mathbb E\|[X,Z^o]\|_1\le 2^{52} s D_b\sqrt{R'/Q}.
\]
For \(Q<R'\) use
\[
    [X,Z^o]=[X^o,Z^o]+[X,Z]^o-[X^o,Z]^o,
\]
since the commutator with a diagonal block matrix preserves the off-diagonal part. The first term costs at most \(2^{58}sD_b\) by the two crossing estimates. The last costs at most \(2^{55}sD_b\sqrt{Q/R'}\) by the preceding intermediate restriction with the roles interchanged and norm bound 2 for taking the off-diagonal part.

For the middle term of this identity further split each group by \(|u_y|/|u|\), using zero for \(u=0\). Take dyadic upper ends \(1,1/2,\ldots\) through the first end at most \(e^4\), including everything below it. Denote the ends by \(\alpha,\beta\) for the two groups and the root Fourier square masses of these pieces by \(m_1,m_2\). Thus \(\alpha m_1\le 2b,\ \beta m_2\le 2b\) by the definition of \(b\) and \(m_i\le1\). An off-diagonal product forces the intermediate point within \(2R'\) of an \(x\) edge or \(\alpha Q+\beta R'\) of a \(y\) edge. This holds on every product in the Taylor expansion of (R6) since its transfers are unchanged. Insert this restriction before taking the off-diagonal part. Both squared norms in the product estimate of (R6) gain a probability at most
\[
             L=4R'/h_1+2(\alpha Q+\beta R')/h_2 .
\]
Therefore the expected first cost on this pair of subgroups is at most
\[
    2^{61} L \frac{s}{\sqrt{QR'}}\min(1,sQR')m_1m_2
                       \le 2^{70} s D_b .
\]
In fact \(Lm_1m_2\le 12 R'D_b\) and
\(\sqrt{R'/Q}\min(1,sQR')\le\sqrt{s}R'\le4\).
The formula uses first the full commutator on the larger disk of (R6) compressed at the endpoints. The correction for deleting intermediates outside \(D\) also requires those points within \(Q\) of its boundary, since \(Q<R'\). This gains the additional independent factor \(2^{16}Q\) by the outer-disk estimate of §1 of the transport proof. For this product use (S8) directly, with no commutator gain. It costs at most \(2^{60} L s \sqrt{Q/R'}m_1m_2\le2^{67}s D_b\). This argument for the correction is used only for \(Q<R'\).

Summing over at most \(4\ell\) length groups and \(5\ell\) direction groups on each side gives
\[
                    \mathbb E\|[B_I,F_K]\|_1
                                  \le2^{110}\ell^4 s D_b .
\]
Here \(F_K\) denotes the free integral for the crossing signal. The other commutator in (T4), that of two full increments, is unchanged. As in (T3), replacing the unitary by \(\exp(i\sigma e B_I)\) gives an expected squared error at most \(2^{96}\ell e^2 s^{3/2}\), independently of the target translation. In multiplying with \(F_K\) insert the intermediate projection within \(2R\) of an edge of the corresponding coordinate, using the original mask \(|u|\le2R\). With the two free crossing bounds this gives expected first cost at most \(2^{88}\ell e s^{5/4}\sqrt R D_b\le2^{88}\ell e s D_b\). These estimates in the second time recursion of §4 of the main proof give (G3), summing over at most \(4\ell\) levels. Lengths below one have the direct bound \(2^{10} e s^2\).

### 2.2. Long times

For \(S>R^{-2}\), the averaging identity (F11) gives the same replacement as in §3 of the transport proof, by \(F'=m_{R^{-2}}(\Delta)F\), with squared cost \(2^{60}R^{-2}D_b\) and first cost \(2^{164}\ell^6 e S D_b\) by (G3). Here \(m_L(\Delta)=L^{-1}\int_0^L\exp(i t'\Delta)\,dt'\). This replacement is for the full crossing signal before separating axes.

Use now an independent square grid of side \(a'=2^{-24}R\) exactly as in (T5). For \(Y^{a'}(s)[F']\) with that dynamics the squared estimates, separately for the \(x\) crossing and the \(y\) crossing without an \(x\) crossing, are
\[
       2^{180}\ell^2 s/h_1,\qquad 2^{180}\ell^2 s b^2/h_2
                                     \qquad (0<s\le S).          \tag{G4}
\]
The \(x\) bound is (T5) with only vertical grid lines in the target. We explain the \(y\) bound, including the moving masks. Keep the pair of squares and translation variables of §3 in the transport proof. The masses are as in (T7), with the same detuning weights \(m_0^2=\min(1,R^4/|\Delta_0|^2)\).

* For transfers with \(|u_y|>2^{-10}R\), the sum of the squared Fourier coefficients is at most \(2^{11}b^2\). Use (T8) with \(h=h_2\), valid for this mask because \(h_1\ge h_2\). The mass sum (T7) now has the extra factor \(2^{11}b^2\), by its proof per transfer. Hence (T5) has that factor.
* For the rest take the **\(x\) direction** of the square translation as the diameter coordinate in (T6), choosing the sign for each square pair. Indeed \(|u_x|\ge R/3\), and on each relevant square pair the sign is fixed. The \(x\) component of the free velocity difference has magnitude at least \(|u_x|-32|u_y|\) by integrating the Hessian along the transfer, using \(-d''\ge I\) and (S8). This bound applies also to the real offsets of the two squares on the kernel pair, with \(2a'\) allowed in each transfer component for those other offsets. The change on the complex disk is bounded by \(32\cdot10a'+2^{13}e\) as before, so the lower bound \(R/8\) in (T6) holds. We used \(R>2^{50}e\) from the long-time condition.
* The \(y\) crossing is independent of the \(x\) translation along that diameter. Its probability at fixed input and transfer is at most \(|u_y|/h_2\). The event that there is no \(x\) crossing changes over a displacement \(d'\) in \(x\) with probability at most \(2|d'|/h_1\), independently of the \(y\) grid. If \(h_1< R/3\) the noncrossing event is empty. Otherwise this last bound is at most \(6|d'|/R\). Thus both bounds of (T8) hold with \(h=h_2\) and mass \(\mu\) there replaced by the same mass with additional weight \(|u_y|/R\) on each summand, allowing a factor 16. Indeed the squared variation of the smooth factor costs at most the pointwise derivative square times \(|d'|^2\) and the crossing probability. The squared variation of the mask itself costs the product of the last two probabilities. The new mass sum (T7) is at most \(2^7 R b^2\).

Apply the same dyadic step approximation through depth \(\lceil8\ell\rceil\) to these moving sources as after (T8). The sum of the squared difference bounds per depth uses total displacement at most \(4a'\), so no inverse aperture factor is lost. This proves (G4) after adding the two parts of the \(y\) signal. These are estimates in the kernel space, where the translation of the square grid holds all its restrictions fixed. As in (T5), enlarge the independent random disk-center region to accommodate the change of variables, with a factor of two.

At each time split in (S15), compare the full dynamics with this square-grid dynamics. In the product with the first or second signal insert the projection within \(4R\) of a target grid line of the corresponding coordinate. Indeed the square dynamics preserves its individual squares, so all the rows and columns are still there. The endpoint changes have square bounds
\[
      2^{500}\ell^{16} e^2 s/a'
\]
by (T1) with no target dependence. Restricting by the projection gains \(8R/h_j\) in mean square, \(j=1,2\) respectively. Multiply the square roots with those in (G4). The first cost per split from the two terms together is at most \(2^{362}\ell^9 e s D_b\), since \(R/a'=2^{24}\). For numerical constants, the product for one endpoint and one axis uses \(2^{(500+27+180)/2}\). The two axes contribute to the two different summands in \(D_b\). The direct bound at lengths below one is unchanged.

Summing the splits and then the transfer groups, including (G3) also for groups with no long times, gives a splitting of \(Y(S)[B^o]\) with squared cost at most \(2^{202}\ell^6 S D_b\) and first cost at most \(2^{380}\ell^{12}e S D_b\).

Finally repeat the relative-unitary identity at the end of that section. Write \(A_\Box\) for the square root of the supremum over \(S\le T_0\) of the left side of (G2) divided by \(e^2 S D_b\). It is finite by the direct bound. At a split of half-length \(s\) the two terms involving the preceding splitting cost at most
\[
     \big(2^{101}\ell^3 A_\Box+2^{381}\ell^{12}\big)e^2 s D_b ,
\]
by Cauchy–Schwarz and the operator bound two for a difference of unitaries. Summing over at most \(4\ell\) levels with the direct \(2^{10} e^2 s^2\) remainder at the bottom and using twice the real trace as there gives
\[
       A_\Box^2\le 2^{106}\ell^4 A_\Box+2^{386}\ell^{13}.
\]
This implies (G2), with room. The constants were kept large to allow sums of square roots for squared costs.

## 3. Choosing the test axis and comparing one-sign evolutions

Set
\[
 \beta=\max(e^{2/5},\sqrt m),\quad r=e^{2/3},\quad
 D_* = e^{-1/3}\beta^{1/6},\qquad
 t=2^{2100}\ell^{80}\big(e^{12/7}H^{-13/7}+e^2 D_* H^{-2}\big).
\]
It suffices to prove \(w\le 2^{10}t\) in the regime \(t< 2^{610}e^{5/3}\). Here are details to handle the floor in \(\beta\) and the complementary cases. Denote by \(t_0\) the same expression without the floor, using \(\sqrt m\) in place of \(\beta\). If \(t_0\ge 2^{410}e^{5/3}\) apply (R1). Otherwise \(H> e^{1/39},\ e<2^{-30000}\) by the first term. Then \(e^{26/15}H^{-2}\le e^{12/7}H^{-13/7}\), so \(t\le2t_0<2^{610}e^{5/3}\). This gives also (D2) and the bounds (D3) with \(e^2D_*\) in place of \(e^2N_n(H)\), keeping \(B=(Ht)^{5/6}\) for the weight of the remainder. The factors on the right of the first line of (D3) can use \(2^{-2100}\ell^{-80}\).

Choose the test axis \(n\) in the unit circle of \(a^\perp\), with coordinates \(z\) along \(n\), \(y\) along \(a\), \(x\) orthogonal to both. There exists such a choice with
\[
    \sum_{0<|q|\le H,\ u\ne0}|V_q|^2\, |u_y|/|u|
                                  \le 2^8\ell\beta^2 .            \tag{G5}
\]
Indeed, for \(c=|q\cdot a|/|q|\), the angular average of the ratio is the mean of \(c/\sqrt{c^2+(1-c^2)\sin^2\theta}\), zero for \(c=0\) almost everywhere. For \(c>0\) this is at most \(4c(1+\ln(1/c))\), by integrating on \([0,\pi/2]\) using \(\sin\theta\ge2\theta/\pi\) and splitting at \(c\), with the trivial bound if \(c\ge1/2\). For \(c\le e\) take the bound at \(e\) by monotonicity, using \(e\le\beta^2\), and for \(c>e\) use \(1+\ln(1/e)\le2\ell\). This proves (G5).

Take the two test caps of §2 of the directional proof with this axis. For the **one-sign dynamics only**, select \(V_s\) by the three-coordinate filter in §2 of [frequency.md](frequency.md) with cutoff \(H\). Thus \(\|V_s\|_\infty\le27\), \(|(V_s)_q|\le |V_q|\), transfers have length at most \(H\), and \(V-V_s\) has transfers of length at least \(H/4\). On an individual test sector the associated evolution differs from that of the full potential by at most \(2^{16}e(1+e S)\) in transverse second norm at time \(S\). To verify this, the compressed signal \(X=M_i^*(V-V_s)M_i\) has second norm at most \(8H\) by area and the absolute coefficient bound. Its transfers have \(|u|\le H/64\), so \(|\Delta|\ge H/8\) by the same-sign formula (S4). Write \(X=\mathcal D_0 Z\) as in (T12), with \(\|Z\|_2\le64\). Duhamel's identity for the difference of the evolutions gives \(e\) times the integral with this signal between the full and slow evolutions, up to unitary factors and a unit scalar. Use \(\|\mathcal D-\mathcal D_0\|\le28e\) and integrate the derivative term as in (T12) to get the bound. For \(S\le1\) the direct bound \(8He S\) is available.

Compare now the actual test dynamics with the **rectangular-grid** dynamics of \(V_s\) on the full random disk. View the former as a block of the coarse-grid dynamics on that disk, using the coarse target of the test caps and their complement as in (D4). On the side restricted to the test sector, the expected squared endpoint error of the interaction representations is at most
\[
      2^{760}\ell^{36} e^2 S
                   \big(H^{-1}+h_1^{-1}+\beta/h_2\big)
       \qquad(0<S\le 1/(4t)).                                    \tag{G6}
\]
Indeed first change to the slow dynamics on that sector as just proved, using \(S\le e^{-2}\). Next remove the coarse partition on the slow dynamics by (T1) with the factor \(1/H\) of §2 of the directional proof. Finally apply (G2). Use coupling \(32e\) and medium \(V_s/32\) in these last two steps. The \(b\) in (G2) is bounded by \(2^6\ell\beta\) by (G5), and the smaller time horizon required in (T1) is allowed by the definition of \(t\). The triangle inequality gives (G6). Both left and right endpoint estimates follow either by adjoints of the restricted differences or by the corresponding unitarity and intertwining on the test sector. For example the two full-space differences used after the first step have the same second norms on taking adjoints, and projection on a test sector cannot increase those norms. Increments beginning at any time have the same comparison bounds by free conjugation.

## 4. A tilted average on rectangular cells

Consider the opposite signs on the test pair, with output sign \(+\) by adjunction. Use first the full disk signal \(M_+^* V M_-\) with the restrictions to the test sectors imposed only at the ends of time integrals. For input \(p\) and output \(p'=p+u\) write
\[
      X=x+x',\qquad Y=y+y',\qquad
      L(R)=R\max(\beta^{1/3},R^{1/5}).
\]
Use \(R=r,2r,\ldots\) through the first \(R\ge 2H^{5/6}\), so \(R\le4H^{5/6}\le 2^{-48}\). Write \(L=L(R)\). With \(\psi(v)=\max(0,\min(1,2-|v|))\), telescope the product \(\psi(X/R)\psi(Y/L)\) from bottom to top. At the top it is one on the test pair because \(|X|,|Y|\le H/64\) there and \(L(R)\ge R^{6/5}\). There are at most \(2\ell\) terms in the list.

Keep the bottom signal for §5. Above the bottom there are two pieces at each \(R\) by taking a difference in \(X\) first, with \(Y\) at the larger cutoff, then in \(Y\) with \(X\) at the smaller cutoff. Their supports are contained in
\[
 \begin{array}{lll}
 x\text{ piece} & R/2\le |X|\le2R, & |Y|\le2L,\\
 y\text{ piece} & |X|\le R,        & L/4\le |Y|\le2L .
 \end{array}                                                       \tag{G7}
\]
This uses \(2\le L(R)/L(R/2)\le4\). The masks are bounded by one and Lipschitz with respective coordinate bounds \(4/R,6/L\) in the sum variables. They give bounded operators for fixed parameters, for instance by the integrable Fourier inverses of the trapezoids, which are differences of triangles. Multiplication by a phase of \(X\) or \(Y\) only puts unitary factors on both sides.

For the \(x\) piece take square cells with \(h_1=h_2=2^{-30} R\). For the \(y\) piece use rectangles with \(h_1=2^{-30}\sqrt L,\ h_2=2^{-30} L\). For the slow grid generators of §3, let \(Y^\Box(S)\) be the indicated opposite-sign signal integral. Denote by \(Q_i,Q_j\) the unions of cells meeting the two respective test sectors. With \(Z=R\) for the first piece and \(Z=L\) for the second, the bound is
\[
     \mathbb E\|Q_i Y^\Box(S) Q_j\|_2^2
                      \le 2^{170} S\,\frac{RL}{Z^2}.             \tag{G8}
\]

We prove this by translating the momenta with the cell grid as in (S12). It matters that for the \(y\) piece the long side may exceed the signal widths. Fix a pair of rectangles that can meet both sectors and the signal for some grid translation. It is enough to consider such pairs, since the grid dynamics preserves the cells. They are entirely inside the random disk for every translation. Write their unshifted centers, output then input, as \(p_1,p_0\), and
\[
             c=(p_1-p_0)/2,\qquad f(p)=p/d(p),\quad A=f'(c).
\]
Both centers have length at most \(H/128+4 h_1\), hence less than \(2^{-20}\). For complex arguments near these points we have \(\|f'\|\le32,\ \|f''\|\le 2^{10}\) on \(|p|\le1/4\), directly by differentiating \(p/d(p)\). The free kernel generator has derivative under common shift in direction \(v\) equal to
\[
                    v^t\big(f(p')+f(p)\big).
\]
The transpose here does not conjugate. This formula is for **all** pairs of momenta in the two rectangles in the kernel space, irrespective of the transfer of a particular signal entry.

For the \(x\) piece use the \(x\) direction with a choice of sign and integrate first in that shift, keeping the \(y\) shift real and fixed. The real part of the displayed derivative on the complex disk of shift radius \(2h_1\) can be made at least \(R/4\). Indeed at any witness to the support, \(p_1+p_0\) has \(x\) component of modulus at least \(R/2-4h_1\) and norm at most \(4R\). Throughout the translated rectangles the sum changes from the center sum by at most \(10 h_1\), and \(f'\) differs from the identity there and on segments from \(-p\) to \(p'\) by at most \(2^{-12}\). Use oddness of \(f\).

For the \(y\) piece take
\[
                     v=(-A_{12}/A_{11},1).
\]
Here \(A\ge I\) is real symmetric, \(|v_x|\le1\), \(v^t A\,{\bf e}_x=0\), and \(1\le v^t A\,{\bf e}_y\le 32\). Use the shift coordinates \((\xi+v_x s',s')\) with \(|\xi|\le 2h_1\) real and \(|s'|\le 2h_2\) complex. On real shifts this contains the averaging rectangle with determinant one. We may integrate the remaining real coordinate over the larger interval because the squared integral is nonnegative. A witness to the support gives
\[
 |(p_1+p_0)_x|\le R+4h_1,\qquad
          L/4-4h_2\le |(p_1+p_0)_y|\le2L+4h_2 .
\]
For all offsets in the two rectangles and all these shifts, expand \(f(p')\) at \(c\) and \(f(p)\) at \(-c\). The linear term in the sum is \(A(p'+p)\). After applying \(v^t\), only the \(y\) component of \(p'+p\) remains. That component changes by at most \(6h_2\) from the center sum. The error after applying \(v^t\) is at most
\[
           2^{12}(3R+10h_1)^2\le L/32,
\]
by \(R^2/L\le R^{4/5}\), \(R\le2^{-48}\). Thus after sign choice the real part of the free derivative in \(s'\) is at least \(L/8\). The sign choice only reverses the variable of integration along the diameter.

For both pieces the derivative of the potential terms in the kernel generator is bounded by \(2^{20}e\), by the frame bounds (S8), \(\|V_s\|\le27\), and the fixed frame-independent projections after translation. This is at most \(Z/16\) since \(Z\ge L(r)\ge e^{4/5}\). Thus the fixed-vector contour calculation of §7.1 of the main proof applies with derivative at least \(Z/16\) and half-length \(h_2=2^{-30}Z\). The unbounded axial diagonal stays fixed.

The mass used in the moving-source estimate must be taken **at fixed remaining shift**, since a side of the integration rectangle may exceed the corresponding signal width. Denote that shift by \(\xi\), i.e. the \(y\) shift for the \(x\) piece and the shear coordinate above for the \(y\) piece. Take \(\mu(\xi)\) to be the integral of the sum of \(|V_q|^2\) over unshifted inputs and transfers on this pair of cells, subject to
\[
   \begin{cases}
      |X|\le4R,\quad |Y+2\xi|\le4L & x\text{ piece},\\
      |X+2\xi|\le4R,\quad |Y|\le4L & y\text{ piece}
   \end{cases}
\]
in the **unshifted** variables. These sets cover the signal supports on the whole real diameter used in the estimate. The changes of the sum variables along that diameter are at most \(4h_2\), with no change to \(Y\) for the \(x\) piece. By (S8) and the masks of (G7), the moving signal has norm bounded by \(2^5\sqrt{\mu(\xi)}\) and derivative in the diameter variable bounded by \(2^{14}\sqrt{\mu(\xi)}/Z\). Only real diameters are used for the source. The fundamental theorem of calculus along them applies also to the Lipschitz masks, first entrywise and then by the square-integrable derivative bound.

The contour and moving-source argument of (R21) thus bounds the integral of the square along the diameter by \(2^{50} S\mu(\xi)/Z\). For each fixed \(\xi\), \(\sum_{\rm pairs}\mu(\xi)\le 16 RL\). In fact the untranslated domains are disjoint for each transfer and the displayed restrictions use just the common shift \(\xi\), even though the shears for the diameter may differ between pairs. The sum variables are \(2p+u\), with area factor four. Integrate in \(\xi\) over length at most \(4h_1\), then divide by \(h_1h_2\). This proves (G8).

## 5. Integrated and weighted interactions on the test pair

In the notation of (R4), for each pair of spectral windows let \(\lambda_0\) be their maximum width, \(T=1/(4\lambda_0)\). Use the bottom signal directly in second norm at time \(T\). Its squared norm before time integration is at most \(2^6 r L(r)\) by the area for fixed transfer. Thus (R4) gives squared cost at most
\[
         2^{11} e^2 r L(r)/t\le 2^{11} e^2 D_* ,                 \tag{G9}
\]
since \(L(r)=r\beta^{1/3}\) and \(\sqrt{r L(r)}=e D_*\), with \(t\ge e^2 D_*\).

For other pieces use the signal integral with the slow rectangular-grid dynamics at time \(T\), compressed at the ends to the actual test sectors. The signal in this integral is the full \(V\), as in §4. By (R4) and (G8) the squared cost for an \(x\) or \(y\) piece is at most \(2^{177}e^2 RL/Z^2\). The first-norm error per split in the comparison (S15), at half-length \(s\), is bounded in expectation by
\[
       2^{470}\ell^{18} e s
            \left(H^{-1}+h_1^{-1}+\beta/h_2\right)^{1/2}
                 \frac{\sqrt{RL}}{Z}.                            \tag{G10}
\]
Indeed the grid dynamics preserves the \(Q_i,Q_j\) of (G8), so this compressed middle integral can be used with the endpoint differences of (G6). More explicitly both test inclusions map into these unions of cells, which are invariant also for the free groups. Thus before subtracting the two products of endpoint factors and the grid integral, insert these two projections at the grid integral on each side. The identity for the signal at time zero holds after the inclusions because the uncut signal is restricted to the test pair there. Apply Cauchy–Schwarz to (G6) and (G8). At lengths below 1 use the direct \(2^{16} e s^2\) estimate by the norm bound for the potentials and the finite trace. The tree argument of (S15) has at most \(4\ell\) levels.

We verify the balance. For \(R\ge r,\ L=L(R)\),
\[
 \frac{\sqrt L}{R}\le D_*,
 \qquad \frac R L\le\beta^{-1/3}\le D_*,
 \qquad \frac{\sqrt{R\beta}}{L}\le D_*,
 \qquad \frac{\sqrt R}{L^{3/4}}\le D_* .                         \tag{G11}
\]
Each of the first, third and fourth expressions is nonincreasing on the two power ranges. At \(r\) the first and third equal \(D_*\) and the fourth equals \(e^{-1/6}\beta^{-1/4}\), covered by \(\beta\ge e^{2/5}\). For the second, \(\beta^{1/2}\ge e^{1/3}\). Also \(\sqrt{R/(LH)}\le e^{-1/78}\beta^{-1/6}\le D_*\) by \(H>e^{1/39}\). It follows that \(RL/Z^2\le D_*\). For the \(x\) piece the product after \(e s\) in (G10), excluding the prefactors, is at most \(2^{17}D_*\) by \(\sqrt L/R\) and \(L/R\le1\). For the \(y\) piece the three summands under the root use \(\sqrt{R/(LH)},\sqrt R/L^{3/4},\sqrt{R\beta}/L\), respectively, so the same bound holds.

Hence (R4) gives an expected first cost per piece and window pair of at most \(2^{500}\ell^{20} e^2 D_*\), after summing the split estimates at each level and multiplying by \(8e/T\). There are at most \((4\ell)^3\) terms including the windows. With the root mean square triangle inequality the total expected squared and first costs on this test pair are each at most
\[
                     2^{530}\ell^{26} e^2 D_* .
\]
This proves the analogue of the first row in §3 of [directional.md](directional.md). The tail term \(4e/\sqrt t\) is unchanged.

## 6. Counting

Use the other two rows exactly as in §3 of the directional proof, since no condition was needed on those sectors. These three estimates are within the budget \(2^{600}\ell^{32}\) multiplying the entries of that table, replacing \(e^2 N_n(H)\) in its first row by \(e^2 D_*\). Use (S18)–(S21), the physical graph maps, and the two weights \(16t,16B\) of (D5)–(D6). In detail, the loss per pair in (D5) before summation is at most
\[
   2^{850}\ell^{32}\big(e^2 D_*+ e^2 B^{-1/5}+e^2 B/(tH)\big).
\]
This is the same bound as in the proof of (D7) with the new first row. The diagonal losses are unchanged and the test count before cross truncation is still at least \(2^{-17}H^2t\). By the budget in §3 above, after summing the at most \(2^{56}\) ordered pairs the total rank loss is at most \(2^{-20}H^2t\). Thus (D6) gives positive integrated count, and (S3), (1) give \(w\le2^{10}t\), proving (G1).

## 7. Checks and scope

**Numerical.** The tests in check_rectangle.py include the directional probabilities, crossing commutator, independent-grid restriction, the derivative for complex shifts of tilted rectangles, the orientation average, the spectral integral for a matrix model and the balances (G9)–(G11). An early check on the correction at the disk edge applied the \(Q<R'\) calculation also for \(Q>R'\) and failed. The latter range uses the direct product estimate as in §2.1. The recorded program tests the estimates in their respective ranges. See also the tests of (T1) and (D5)–(D6).

**Heuristic / limitation.** A distribution with slow vectors in many directions can have \(m\) bounded below for every plane, in which case the result gives no power improvement. The fixed-sign method alone still permits an interaction near antipodes small in both transverse coordinates. In the test pair the balance when \(m=0\) is \(e^{26/15}\), before the loss in treating the rest of the sphere. The proof gives no claim at that power for a complete gap.

**Sources.** The arguments use the operator prerequisites in NOTES.md. All additional estimates are proved here or in the linked proofs.
